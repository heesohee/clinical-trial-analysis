"""Findings(검사, 활력징후 등)의 기저치 대비 변화량 표와 Shift 표.

SDTM Findings 도메인(LB, VS, EG …)을 그대로 받는다. 열 이름은 도메인
접두어(prefix)로 만든다: 예) LB → LBTESTCD, LBSTRESN, LBBLFL, LBSTNRLO, LBSTNRHI.

규칙
- 분석 집단: ADSL의 pop_flag == "Y"
- 기저치(BASE): 대상자 × 검사별로 --BLFL == "Y" 인 기록의 평균
- 방문값(AVAL): 대상자 × 검사 × VISITNUM 별로 기저치가 아닌 기록의 평균 (VISITNUM 결측 제외)
- 변화량(CHG): AVAL - BASE. 기저치와 방문값이 모두 있는 대상자만 쓴다.
- 범주: 값 < 정상 하한이면 LOW, 값 > 정상 상한이면 HIGH, 아니면 NORMAL

결과는 tests/reference/findings 의 JMP 출력과 비교해 검증한다.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

CATEGORIES = ["LOW", "NORMAL", "HIGH"]


def _category(value: pd.Series, lo: pd.Series, hi: pd.Series) -> pd.Series:
    # 평균을 내면서 생기는 부동소수점 오차 때문에 한계값과 같은 값이 범위 밖으로
    # 분류되지 않도록, 한계값과 사실상 같은 값은 NORMAL로 둔다 (JMP와 같은 결과).
    low = (value < lo) & ~np.isclose(value, lo, rtol=1e-9, atol=0)
    high = (value > hi) & ~np.isclose(value, hi, rtol=1e-9, atol=0)
    return pd.Series(np.select([low, high], ["LOW", "HIGH"], default="NORMAL"), index=value.index)


def subject_visit_values(
    findings: pd.DataFrame,
    adsl: pd.DataFrame,
    prefix: str,
    by: str = "TRT01P",
    pop_flag: str | None = "SAFFL",
) -> pd.DataFrame:
    """대상자 × 검사 × 방문 단위 표: BASE, AVAL, CHG (정상범위가 있으면 BCAT, PCAT도)."""
    test, res, blfl = f"{prefix}TESTCD", f"{prefix}STRESN", f"{prefix}BLFL"
    lo, hi = f"{prefix}STNRLO", f"{prefix}STNRHI"
    has_range = lo in findings.columns and hi in findings.columns

    pop = adsl if pop_flag is None else adsl[adsl[pop_flag] == "Y"]
    d = findings.merge(pop[["USUBJID", by]], on="USUBJID", how="inner")
    is_base = d[blfl] == "Y"

    agg = {"BASE": (res, "mean")}
    if has_range:
        agg |= {"NRLO": (lo, "mean"), "NRHI": (hi, "mean")}
    base = d[is_base].groupby(["USUBJID", by, test], as_index=False).agg(**agg)
    post = (
        d[~is_base & d["VISITNUM"].notna()]
        .groupby(["USUBJID", test, "VISITNUM"], as_index=False)
        .agg(AVAL=(res, "mean"))
    )
    out = post.merge(base, on=["USUBJID", test], how="inner").rename(columns={test: "TESTCD"})
    out["CHG"] = out["AVAL"] - out["BASE"]
    if has_range:
        out["BCAT"] = _category(out["BASE"], out["NRLO"], out["NRHI"])
        out["PCAT"] = _category(out["AVAL"], out["NRLO"], out["NRHI"])
    return out


def change_from_baseline_table(values: pd.DataFrame, by: str = "TRT01P") -> pd.DataFrame:
    """군 × 검사 × 방문별 기저치 평균, 방문값 평균, 변화량의 요약 통계."""
    g = values.groupby([by, "TESTCD", "VISITNUM"], sort=True)
    out = g.agg(
        n=("CHG", "count"),
        base_mean=("BASE", "mean"),
        aval_mean=("AVAL", "mean"),
        chg_mean=("CHG", "mean"),
        chg_std=("CHG", "std"),
        chg_median=("CHG", "median"),
        chg_min=("CHG", "min"),
        chg_max=("CHG", "max"),
    ).reset_index()
    out.insert(out.columns.get_loc("chg_std") + 1, "chg_sem", out["chg_std"] / np.sqrt(out["n"]))
    return out


def shift_table(values: pd.DataFrame, by: str = "TRT01P") -> pd.DataFrame:
    """군 × 검사 × 방문별 기저치 범주 → 방문 범주 대상자 수. 0인 조합은 내지 않는다."""
    if "BCAT" not in values.columns:
        raise ValueError("정상범위(--STNRLO, --STNRHI)가 없어 Shift 표를 만들 수 없습니다.")
    keys = [by, "TESTCD", "VISITNUM", "BCAT", "PCAT"]
    out = values.groupby(keys, sort=True).size().rename("count").reset_index()
    total = out.groupby([by, "TESTCD", "VISITNUM"])["count"].transform("sum")
    out["percent"] = 100 * out["count"] / total
    return out


def shift_matrix(shift: pd.DataFrame, group, testcd: str, visitnum: float, by: str = "TRT01P") -> pd.DataFrame:
    """Shift 표에서 군·검사·방문 하나를 골라 3×3 표(행: 기저치, 열: 방문)로 편다."""
    d = shift[(shift[by] == group) & (shift["TESTCD"] == testcd) & (shift["VISITNUM"] == visitnum)]
    m = d.pivot(index="BCAT", columns="PCAT", values="count")
    m = m.reindex(index=CATEGORIES, columns=CATEGORIES).fillna(0).astype(int)
    m.index.name, m.columns.name = "기저치", "방문"
    return m


def findings_summary(
    findings: pd.DataFrame,
    adsl: pd.DataFrame,
    prefix: str,
    by: str = "TRT01P",
    pop_flag: str | None = "SAFFL",
) -> dict:
    """대상자 단위 값, 변화량 표, (정상범위가 있으면) Shift 표를 한 번에 계산한다."""
    values = subject_visit_values(findings, adsl, prefix, by, pop_flag)
    res = {"values": values, "change": change_from_baseline_table(values, by)}
    if "BCAT" in values.columns:
        res["shift"] = shift_table(values, by)
    return res
