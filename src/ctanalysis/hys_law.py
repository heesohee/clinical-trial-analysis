"""간독성 스크리닝.

대상자마다 투여 시작 후 간 검사 최고값을 정상 상한(ULN)의 배수로 구하고,
아미노전이효소(ALT, AST)와 총 빌리루빈 기준으로 네 사분면에 나눈다 (eDISH 그림의 구분).

규칙
- 분석 집단: ADSL의 pop_flag == "Y"
- 대상 기록: LB의 ALT, AST, BILI, ALP 중 시험일(LBDY)이 1 이상인 기록
- 정상 상한 배수: LBSTRESN / LBSTNRHI
- 최고값: 대상자 × 검사별 배수의 최댓값. AT = ALT와 AST 최고값 중 큰 값
- 사분면 (AT와 BILI가 모두 있는 대상자만):
    AT >= 3 이고 BILI >= 2 → "Hy's Law"
    AT >= 3               → "Temple's Corollary"
    BILI >= 2             → "Hyperbilirubinemia"
    그 외                 → "Normal"
- Hy's Law 후보(HYSLAW): 사분면이 Hy's Law 이고 ALP 최고값이 2 미만이거나 없음

최고값은 검사마다 따로 구하므로 ALT/AST와 빌리루빈이 같은 날 올랐는지는 보지 않는다.
결과는 tests/reference/hys_law 의 JMP 출력과 비교해 검증한다.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

TESTS = ["ALT", "AST", "BILI", "ALP"]
QUADRANTS = ["Normal", "Temple's Corollary", "Hyperbilirubinemia", "Hy's Law"]


def peak_xuln(
    lb: pd.DataFrame,
    adsl: pd.DataFrame,
    by: str = "TRT01P",
    pop_flag: str | None = "SAFFL",
    min_day: int = 1,
) -> pd.DataFrame:
    """대상자별 검사 최고값(정상 상한 배수). 열: USUBJID, by, ALT, AST, BILI, ALP, AT."""
    d = lb[lb["LBTESTCD"].isin(TESTS) & (lb["LBDY"] >= min_day)]
    xuln = (d["LBSTRESN"] / d["LBSTNRHI"]).rename("XULN")
    peak = (
        pd.concat([d[["USUBJID", "LBTESTCD"]], xuln], axis=1)
        .groupby(["USUBJID", "LBTESTCD"])["XULN"].max()
        .unstack("LBTESTCD")
        .reindex(columns=TESTS)
        .reset_index()
    )
    peak.columns.name = None
    pop = adsl if pop_flag is None else adsl[adsl[pop_flag] == "Y"]
    out = pop[["USUBJID", by]].merge(peak, on="USUBJID", how="inner")
    out["AT"] = out[["ALT", "AST"]].max(axis=1)  # 한쪽만 있으면 그 값
    return out


def classify(
    peaks: pd.DataFrame, at_cut: float = 3.0, bili_cut: float = 2.0, alp_cut: float = 2.0
) -> pd.DataFrame:
    """사분면(QUADRANT)과 Hy's Law 후보 여부(HYSLAW)를 붙인다. AT나 BILI가 없는 대상자는 뺀다."""
    out = peaks[peaks["AT"].notna() & peaks["BILI"].notna()].copy()
    at, bili = out["AT"] >= at_cut, out["BILI"] >= bili_cut
    out["QUADRANT"] = np.select(
        [at & bili, at, bili], ["Hy's Law", "Temple's Corollary", "Hyperbilirubinemia"], default="Normal"
    )
    out["HYSLAW"] = (at & bili & (out["ALP"].isna() | (out["ALP"] < alp_cut))).astype(int)
    return out.reset_index(drop=True)


def quadrant_table(subjects: pd.DataFrame, by: str = "TRT01P") -> pd.DataFrame:
    """군 × 사분면 대상자 수와 백분율, Hy's Law 후보 수."""
    out = (
        subjects.groupby([by, "QUADRANT"])
        .agg(subjects=("USUBJID", "size"), hys_law_cases=("HYSLAW", "sum"))
        .reset_index()
    )
    out["percent"] = 100 * out["subjects"] / out.groupby(by)["subjects"].transform("sum")
    return out[[by, "QUADRANT", "subjects", "percent", "hys_law_cases"]]


def hys_law_screening(
    lb: pd.DataFrame,
    adsl: pd.DataFrame,
    by: str = "TRT01P",
    pop_flag: str | None = "SAFFL",
    at_cut: float = 3.0,
    bili_cut: float = 2.0,
    alp_cut: float = 2.0,
) -> dict:
    """대상자별 표, 군 × 사분면 표, Hy's Law 후보 목록을 한 번에 계산한다."""
    subjects = classify(peak_xuln(lb, adsl, by, pop_flag), at_cut, bili_cut, alp_cut)
    return {
        "subjects": subjects,
        "quadrants": quadrant_table(subjects, by),
        "cases": subjects[subjects["HYSLAW"] == 1].sort_values("BILI", ascending=False).reset_index(drop=True),
    }
