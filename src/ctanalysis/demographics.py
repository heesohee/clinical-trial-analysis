"""인구통계 분포.

투여군별로 연속형 변수의 요약 통계와 일원분산분석, 범주형 변수의 빈도와
카이제곱 검정을 계산한다. 계산식은 표준 통계 방법이며, 결과는
tests/reference/demographics 의 JMP 출력과 비교해 검증한다.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats


def _quantile(x: np.ndarray, p: float) -> float:
    # JMP/SAS 기본 분위수 정의: (n+1)p 위치를 선형 보간한다.
    return float(np.quantile(x, p, method="weibull"))


def continuous_summary(df: pd.DataFrame, var: str, by: str) -> pd.DataFrame:
    """군별 N, 평균, 표준편차, 표준오차, 최소, Q1, 중앙값, Q3, 최대."""
    rows = []
    for level, g in df.groupby(by, sort=True):
        x = g[var].dropna().to_numpy(dtype=float)
        n = len(x)
        sd = float(np.std(x, ddof=1)) if n > 1 else np.nan
        rows.append(
            {
                by: level,
                "n_rows": len(g),
                "n": n,
                "mean": float(np.mean(x)) if n else np.nan,
                "std": sd,
                "sem": sd / np.sqrt(n) if n > 1 else np.nan,
                "min": float(np.min(x)) if n else np.nan,
                "q25": _quantile(x, 0.25) if n else np.nan,
                "median": _quantile(x, 0.50) if n else np.nan,
                "q75": _quantile(x, 0.75) if n else np.nan,
                "max": float(np.max(x)) if n else np.nan,
            }
        )
    return pd.DataFrame(rows)


def oneway_anova(df: pd.DataFrame, var: str, by: str) -> pd.DataFrame:
    """일원분산분석 표 (모형, 오차, 수정 합계)."""
    d = df[[var, by]].dropna()
    groups = [g[var].to_numpy(dtype=float) for _, g in d.groupby(by, sort=True)]
    grand = d[var].mean()
    ss_model = sum(len(g) * (g.mean() - grand) ** 2 for g in groups)
    ss_error = sum(((g - g.mean()) ** 2).sum() for g in groups)
    df_model = len(groups) - 1
    df_error = len(d) - len(groups)
    ms_model = ss_model / df_model
    ms_error = ss_error / df_error
    f = ms_model / ms_error
    p = float(stats.f.sf(f, df_model, df_error))
    return pd.DataFrame(
        {
            "source": [by, "error", "c_total"],
            "df": [df_model, df_error, df_model + df_error],
            "sum_sq": [ss_model, ss_error, ss_model + ss_error],
            "mean_sq": [ms_model, ms_error, np.nan],
            "f_ratio": [f, np.nan, np.nan],
            "p_value": [p, np.nan, np.nan],
        }
    )


def categorical_counts(df: pd.DataFrame, var: str, by: str) -> pd.DataFrame:
    """군 × 범주 빈도와 군 내 백분율. 빈도 0인 조합은 내지 않는다."""
    d = df[[by, var]].dropna()
    out = d.groupby([by, var], sort=True).size().rename("count").reset_index()
    out["percent"] = 100 * out["count"] / out.groupby(by)["count"].transform("sum")
    return out


def chi_square_tests(df: pd.DataFrame, var: str, by: str) -> dict:
    """분할표의 Pearson, 가능도비 카이제곱 검정과 R²(U)."""
    table = pd.crosstab(df[by], df[var]).to_numpy(dtype=float)
    n = table.sum()
    dof = (table.shape[0] - 1) * (table.shape[1] - 1)
    expected = np.outer(table.sum(axis=1), table.sum(axis=0)) / n
    pearson = float(((table - expected) ** 2 / expected).sum())
    nz = table > 0
    lr = float(2 * (table[nz] * np.log(table[nz] / expected[nz])).sum())
    # R²(U): 모형의 -로그가능도 감소분 / 반응변수 주변분포의 -로그가능도
    col = table.sum(axis=0)
    null_nll = float(-(col * np.log(col / n)).sum())
    return {
        "n": int(n),
        "df": dof,
        "neg_loglik": lr / 2,
        "r2_u": (lr / 2) / null_nll,
        "lr_chi2": lr,
        "lr_p": float(stats.chi2.sf(lr, dof)),
        "pearson_chi2": pearson,
        "pearson_p": float(stats.chi2.sf(pearson, dof)),
    }


def demographics_distribution(
    df: pd.DataFrame, by: str, continuous: list[str], categorical: list[str]
) -> dict:
    """변수별 결과를 한 번에 계산해 dict로 돌려준다."""
    result: dict = {"continuous": {}, "categorical": {}}
    for v in continuous:
        result["continuous"][v] = {
            "summary": continuous_summary(df, v, by),
            "anova": oneway_anova(df, v, by),
        }
    for v in categorical:
        result["categorical"][v] = {
            "counts": categorical_counts(df, v, by),
            "tests": chi_square_tests(df, v, by),
        }
    return result
