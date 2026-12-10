"""이상반응 위험 리포트.

용어(기본: 대표용어 PT)마다 분석 집단의 대상자를 "TEAE 있음/없음"으로 나눠
투여군 × 발생 여부 2×2 분할표를 만들고, 시험군과 대조군의 위험을 비교한다.

모든 비교의 방향은 시험군 대 대조군이다.
- 위험차(rd)   = p_trt - p_ctl, Wald 신뢰구간
- 상대위험(rr) = p_trt / p_ctl, 로그 변환 신뢰구간
- 오즈비(or)   = odds_trt / odds_ctl, 로그 변환 Wald 신뢰구간
- Fisher 정확검정: 양측, 시험군이 더 큼(greater), 시험군이 더 작음(less)

결과는 tests/reference/ae_risk 의 JMP 출력과 비교해 검증한다.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats

from ctanalysis.teae import denominators, prepare_teae


def risk_2x2(a: int, n1: int, c: int, n0: int, alpha: float = 0.05) -> dict:
    """2×2 분할표의 위험 추정값.

    a/n1 = 시험군의 발생 대상자 수/전체, c/n0 = 대조군의 발생 대상자 수/전체.
    칸이 0이라 정의되지 않는 값은 NaN으로 둔다.
    """
    z = stats.norm.ppf(1 - alpha / 2)
    b, d = n1 - a, n0 - c
    p1, p0 = a / n1, c / n0
    nan = float("nan")

    rd = p1 - p0
    se = np.sqrt(p1 * (1 - p1) / n1 + p0 * (1 - p0) / n0)
    out = {"rd": rd, "rd_lo": rd - z * se, "rd_hi": rd + z * se}

    if a > 0 and c > 0:
        rr = p1 / p0
        se = np.sqrt(1 / a - 1 / n1 + 1 / c - 1 / n0)
        out |= {"rr": rr, "rr_lo": rr * np.exp(-z * se), "rr_hi": rr * np.exp(z * se)}
    else:
        out |= {"rr": np.inf if c == 0 and a > 0 else (0.0 if a == 0 and c > 0 else nan),
                "rr_lo": nan, "rr_hi": nan}

    if min(a, b, c, d) > 0:
        orr = (a * d) / (b * c)
        se = np.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
        out |= {"or": orr, "or_lo": orr * np.exp(-z * se), "or_hi": orr * np.exp(z * se)}
    else:
        num, den = a * d, b * c
        out |= {"or": np.inf if den == 0 and num > 0 else (0.0 if num == 0 and den > 0 else nan),
                "or_lo": nan, "or_hi": nan}

    table = [[a, b], [c, d]]
    out["fisher_p"] = float(stats.fisher_exact(table, alternative="two-sided")[1])
    out["fisher_greater_p"] = float(stats.fisher_exact(table, alternative="greater")[1])
    out["fisher_less_p"] = float(stats.fisher_exact(table, alternative="less")[1])
    return out


def _fdr_bh(p: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg 보정 p값."""
    n = len(p)
    order = np.argsort(p)
    adj = p[order] * n / np.arange(1, n + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1].clip(max=1)
    out = np.empty(n)
    out[order] = adj
    return out


def ae_risk_report(
    adae: pd.DataFrame,
    adsl: pd.DataFrame,
    treatment: str,
    control: str,
    by: str = "TRT01P",
    term: str = "AEDECOD",
    pop_flag: str | None = "SAFFL",
    start_day: str = "AESTDY",
    alpha: float = 0.05,
) -> pd.DataFrame:
    """용어별 위험 리포트. 한 행이 한 용어다."""
    denom = denominators(adsl, by, pop_flag)
    n1, n0 = int(denom[treatment]), int(denom[control])
    teae = prepare_teae(adae, adsl, by, pop_flag, start_day)
    counts = (
        teae.groupby([term, by])["USUBJID"].nunique().unstack(by, fill_value=0)
        .reindex(columns=[treatment, control], fill_value=0)
    )
    rows = []
    for name, (a, c) in counts.iterrows():
        a, c = int(a), int(c)
        if a + c == 0:
            continue
        rows.append(
            {term: name, "n_trt": a, "pct_trt": 100 * a / n1, "n_ctl": c, "pct_ctl": 100 * c / n0}
            | risk_2x2(a, n1, c, n0, alpha)
        )
    out = pd.DataFrame(rows)
    out["fisher_fdr_p"] = _fdr_bh(out["fisher_p"].to_numpy())
    return out
