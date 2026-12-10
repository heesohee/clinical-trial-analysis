"""종양 반응.

표적 병변 지름의 합이 기저치에 비해 얼마나 변했는지로 방문마다 반응을 판정하고,
대상자별 최고 반응과 군별 반응률을 구한다. 판정 규칙은 RECIST 1.1의 표적 병변 기준을 따른다.

방문별 판정 (위에서부터 먼저 해당하는 것)
- PD (진행)      : 새 병변이 있거나, 지름 합이 그때까지의 최솟값(nadir)보다 20% 이상이면서 5 mm 이상 증가
- CR (완전 반응) : 지름 합이 0
- PR (부분 반응) : 기저치보다 30% 이상 감소
- SD (안정)      : 그 외

대상자별 최고 반응 (BOR)
- 첫 PD 방문까지의 판정 중 가장 좋은 것 (CR > PR > SD > PD). 다음 방문에서의 확정은 요구하지 않는다
- 기저치 뒤 평가가 없으면 NE (평가 불가)

군별 요약
- 객관적 반응률 ORR = (CR + PR) / 전체, 질병 조절률 DCR = (CR + PR + SD) / 전체
- 신뢰구간은 Clopper-Pearson 정확 방법
- 두 군의 ORR 비교는 Fisher 정확검정과 위험차·상대위험·오즈비 (ae_risk.risk_2x2)

단순화한 부분: 비표적 병변, 림프절의 단축 기준, 반응 확정은 다루지 않는다.
판정 규칙은 JMP와 비교하지 않았다. 집계와 검정만 tests/reference/tumor 의 JMP 출력과 비교한다.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats

from ctanalysis.ae_risk import risk_2x2

RESPONSES = ["CR", "PR", "SD", "PD", "NE"]
_RANK = {r: i for i, r in enumerate(RESPONSES)}


def visit_responses(
    tr: pd.DataFrame,
    value: str = "TRSTRESN",
    baseline_flag: str = "TRBLFL",
    visit: str = "VISITNUM",
    new_lesion: str | None = "NEWLFL",
    pr_cut: float = 30.0,
    pd_cut: float = 20.0,
    pd_abs: float = 5.0,
) -> pd.DataFrame:
    """대상자 × 기저치 후 방문 단위 표: 기저치, 값, 변화율, nadir, 판정."""
    rows = []
    for sid, g in tr.sort_values(["USUBJID", visit]).groupby("USUBJID", sort=True):
        base_rows = g[g[baseline_flag] == "Y"]
        if base_rows.empty:
            continue
        base = float(base_rows[value].mean())
        nadir = base
        for _, r in g[g[baseline_flag] != "Y"].iterrows():
            size = float(r[value])
            new = new_lesion is not None and new_lesion in g.columns and r[new_lesion] == "Y"
            grew = nadir > 0 and size >= nadir * (1 + pd_cut / 100) and size - nadir >= pd_abs
            pchg = 100 * (size - base) / base if base > 0 else np.nan
            if new or grew:
                resp = "PD"
            elif size == 0:
                resp = "CR"
            elif pchg <= -pr_cut:
                resp = "PR"
            else:
                resp = "SD"
            rows.append({"USUBJID": sid, visit: r[visit], "BASE": base, "AVAL": size, "PCHG": pchg,
                         "NADIR": nadir, "NEW_LESION": "Y" if new else "N", "RESP": resp})
            nadir = min(nadir, size)
    return pd.DataFrame(rows, columns=["USUBJID", visit, "BASE", "AVAL", "PCHG", "NADIR", "NEW_LESION", "RESP"])


def best_response(visits: pd.DataFrame, tr: pd.DataFrame, baseline_flag: str = "TRBLFL", visit: str = "VISITNUM") -> pd.DataFrame:
    """대상자별 최고 반응, 최대 감소율, 평가 방문 수."""
    base = tr[tr[baseline_flag] == "Y"].groupby("USUBJID")["TRSTRESN"].mean().rename("BASE")
    rows = []
    for sid, b in base.items():
        g = visits[visits["USUBJID"] == sid].sort_values(visit)
        if g.empty:
            rows.append({"USUBJID": sid, "BASE": b, "n_visits": 0, "BOR": "NE", "best_pchg": np.nan})
            continue
        is_pd = (g["RESP"] == "PD").to_numpy()
        upto = g.iloc[: int(np.argmax(is_pd)) + 1] if is_pd.any() else g
        bor = min(upto["RESP"], key=_RANK.get)
        rows.append({"USUBJID": sid, "BASE": b, "n_visits": len(g), "BOR": bor, "best_pchg": float(g["PCHG"].min())})
    return pd.DataFrame(rows)


def exact_ci(k: int, n: int, alpha: float = 0.05) -> tuple[float, float]:
    """이항 비율의 Clopper-Pearson 정확 신뢰구간."""
    lo = 0.0 if k == 0 else float(stats.beta.ppf(alpha / 2, k, n - k + 1))
    hi = 1.0 if k == n else float(stats.beta.ppf(1 - alpha / 2, k + 1, n - k))
    return lo, hi


def tumor_response(
    tr: pd.DataFrame,
    adsl: pd.DataFrame,
    by: str = "TRT01P",
    control=None,
    alpha: float = 0.05,
    pr_cut: float = 30.0,
    pd_cut: float = 20.0,
    pd_abs: float = 5.0,
) -> dict:
    """방문별 판정, 대상자별 최고 반응, 군별 반응 분포와 반응률, 군 간 비교를 한 번에 계산한다."""
    visits = visit_responses(tr, pr_cut=pr_cut, pd_cut=pd_cut, pd_abs=pd_abs)
    subjects = adsl[["USUBJID", by]].merge(best_response(visits, tr), on="USUBJID", how="inner")
    visits = adsl[["USUBJID", by]].merge(visits, on="USUBJID", how="inner")

    counts = subjects.groupby([by, "BOR"]).size().rename("subjects").reset_index()
    total = subjects.groupby(by).size()
    counts["percent"] = 100 * counts["subjects"] / counts[by].map(total)
    counts["BOR"] = pd.Categorical(counts["BOR"], RESPONSES, ordered=True)
    counts = counts.sort_values([by, "BOR"]).reset_index(drop=True)
    counts["BOR"] = counts["BOR"].astype(str)

    rates = []
    for level, g in subjects.groupby(by, sort=True):
        n = len(g)
        for name, members in [("ORR", ["CR", "PR"]), ("DCR", ["CR", "PR", "SD"])]:
            k = int(g["BOR"].isin(members).sum())
            lo, hi = exact_ci(k, n, alpha)
            rates.append({by: level, "rate": name, "responders": k, "n_subjects": n,
                          "percent": 100 * k / n, "lower": 100 * lo, "upper": 100 * hi})
    res = {"visits": visits, "subjects": subjects, "counts": counts, "rates": pd.DataFrame(rates)}

    levels = sorted(subjects[by].unique().tolist())
    if len(levels) == 2:
        control = levels[-1] if control is None else control
        treatment = [x for x in levels if x != control][0]
        resp = subjects["BOR"].isin(["CR", "PR"])
        a, n1 = int(resp[subjects[by] == treatment].sum()), int((subjects[by] == treatment).sum())
        c, n0 = int(resp[subjects[by] == control].sum()), int((subjects[by] == control).sum())
        res["comparison"] = pd.DataFrame([{"group": treatment, "control": control, "n_trt": a, "n_ctl": c}
                                          | risk_2x2(a, n1, c, n0, alpha)])
    return res
