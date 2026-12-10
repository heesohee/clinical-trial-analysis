"""생존분석.

사건(사망, 질병 진행 등)이 생기기까지의 시간을 군별로 추정하고 비교한다.

- Kaplan-Meier 추정: 생존율, Greenwood 표준오차, logit 변환 신뢰구간
- 중앙값의 신뢰구간: log(-log) 변환 한계가 0.5를 지나는 시점
- 군별 요약: 사건 수, 중도절단 수, 제한 평균 생존시간, 중앙값과 신뢰구간, 25%·75% 분위 시간
- 군 간 검정: Log-rank, Wilcoxon (Gehan-Breslow)
- Cox 비례위험 모형: 대조군 대비 위험비(HR)와 신뢰구간, 가능도비·Wald 검정

입력은 ADTTE 형식이다: 시간(AVAL), 중도절단 표시(CNSR, 0 = 사건 발생, 그 외 = 중도절단), 투여군.
결과는 tests/reference/survival 의 JMP 출력과 비교해 검증한다.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats


def km_table(time: np.ndarray, event: np.ndarray, alpha: float = 0.05) -> pd.DataFrame:
    """Kaplan-Meier 추정표. 한 행이 관찰된 시점 하나다."""
    time, event = np.asarray(time, dtype=float), np.asarray(event, dtype=bool)
    z = stats.norm.ppf(1 - alpha / 2)
    rows, surv, var = [], 1.0, 0.0
    for t in np.unique(time):
        at_risk = int((time >= t).sum())
        d = int(((time == t) & event).sum())
        c = int(((time == t) & ~event).sum())
        if d:
            surv *= 1 - d / at_risk
            var += d / (at_risk * (at_risk - d)) if at_risk > d else np.nan
        rows.append((t, at_risk, d, c, surv, surv * np.sqrt(var)))
    out = pd.DataFrame(rows, columns=["time", "at_risk", "events", "censored", "survival", "std_err"])
    # logit 변환 신뢰구간: 생존 오즈에 exp(±z·se / (S(1−S)))를 곱한다
    s, se = out["survival"], out["std_err"]
    with np.errstate(divide="ignore", invalid="ignore"):
        factor = np.exp(z * se / (s * (1 - s)))
        odds = s / (1 - s)
        out["lower"] = (odds / factor) / (1 + odds / factor)
        out["upper"] = (odds * factor) / (1 + odds * factor)
        # 분위 시간의 신뢰구간에는 log(-log) 변환 한계를 쓴다 (JMP의 분위수 표와 같은 결과)
        w = z * se / (s * np.log(s))
        a, b = s ** np.exp(-w), s ** np.exp(w)
        out["loglog_lower"], out["loglog_upper"] = np.fmin(a, b), np.fmax(a, b)
    return out


def _first_time(km: pd.DataFrame, column: str, level: float) -> float:
    hit = km.loc[km[column] <= level, "time"]
    return float(hit.iloc[0]) if len(hit) else np.nan


def _quantile_time(km: pd.DataFrame, level: float) -> float:
    """생존율이 처음 level 이하가 되는 시점.

    생존율이 정확히 level 과 같으면, 그 시점과 다음 사건 시점의 평균을 쓴다 (JMP와 같은 규칙).
    """
    below = km[km["survival"] <= level + 1e-12]
    if below.empty:
        return np.nan
    first = below.iloc[0]
    if abs(first["survival"] - level) <= 1e-12:
        later = km[(km["time"] > first["time"]) & (km["events"] > 0)]
        if len(later):
            return float((first["time"] + later["time"].iloc[0]) / 2)
    return float(first["time"])


def km_summary(km: pd.DataFrame) -> dict:
    """사건 수, 중도절단 수, 제한 평균 생존시간, 분위 시간."""
    ev = km[km["events"] > 0]
    out = {"n": int(km["events"].sum() + km["censored"].sum()),
           "events": int(km["events"].sum()), "censored": int(km["censored"].sum())}
    # 제한 평균: 마지막 사건 시점까지의 생존곡선 아래 넓이
    if len(ev):
        t_max = ev["time"].iloc[-1]
        t = np.concatenate([[0.0], km["time"].to_numpy()])
        s = np.concatenate([[1.0], km["survival"].to_numpy()])
        keep = t[1:] <= t_max
        out["mean"] = float(np.sum(s[:-1][keep] * np.diff(t)[keep]))
        total = 0.0
        for _, r in ev.iterrows():
            seg = (t >= r["time"]) & (t <= t_max)
            area = np.sum(s[seg][:-1] * np.diff(t[seg]))
            if r["at_risk"] > r["events"]:
                total += area**2 * r["events"] / (r["at_risk"] * (r["at_risk"] - r["events"]))
        d = out["events"]
        out["mean_se"] = float(np.sqrt(total * d / (d - 1))) if d > 1 else np.nan
    else:
        out["mean"], out["mean_se"] = np.nan, np.nan
    out["median"] = _quantile_time(km, 0.5)
    out["median_lower"] = _first_time(km, "loglog_lower", 0.5)
    out["median_upper"] = _first_time(km, "loglog_upper", 0.5)
    out["q25"] = _quantile_time(km, 0.75)  # 25%가 사건을 겪은 시점
    out["q75"] = _quantile_time(km, 0.25)
    return out


def group_tests(time: np.ndarray, event: np.ndarray, group: np.ndarray) -> pd.DataFrame:
    """군 간 생존곡선 비교: Log-rank 검정과 Wilcoxon(Gehan-Breslow) 검정."""
    time, event, group = np.asarray(time, dtype=float), np.asarray(event, dtype=bool), np.asarray(group)
    levels = np.unique(group)
    k = len(levels)
    rows = []
    for name, weighted in [("logrank", False), ("wilcoxon", True)]:
        u, v = np.zeros(k), np.zeros((k, k))
        for t in np.unique(time[event]):
            risk = time >= t
            n = risk.sum()
            d = ((time == t) & event).sum()
            nj = np.array([(risk & (group == g)).sum() for g in levels], dtype=float)
            dj = np.array([((time == t) & event & (group == g)).sum() for g in levels], dtype=float)
            w = n if weighted else 1.0
            u += w * (dj - d * nj / n)
            if n > 1:
                p = nj / n
                v += w**2 * d * (n - d) / (n - 1) * (np.diag(p) - np.outer(p, p))
        chi2 = float(u[:-1] @ np.linalg.solve(v[:-1, :-1], u[:-1]))
        rows.append({"test": name, "chi2": chi2, "df": k - 1, "p_value": float(stats.chi2.sf(chi2, k - 1))})
    return pd.DataFrame(rows)


def _cox_loglik(beta: np.ndarray, x: np.ndarray, time: np.ndarray, event: np.ndarray):
    """Breslow 동점 처리의 부분 로그가능도, 기울기, 정보 행렬."""
    eta = x @ beta
    w = np.exp(eta)
    ll, grad, info = 0.0, np.zeros(len(beta)), np.zeros((len(beta), len(beta)))
    for t in np.unique(time[event]):
        risk = time >= t
        dead = (time == t) & event
        d = dead.sum()
        s0 = w[risk].sum()
        s1 = (w[risk, None] * x[risk]).sum(axis=0)
        s2 = (w[risk, None, None] * x[risk, :, None] * x[risk, None, :]).sum(axis=0)
        ll += eta[dead].sum() - d * np.log(s0)
        grad += x[dead].sum(axis=0) - d * s1 / s0
        info += d * (s2 / s0 - np.outer(s1, s1) / s0**2)
    return ll, grad, info


def cox_model(
    time: np.ndarray, event: np.ndarray, group: np.ndarray, control, alpha: float = 0.05
) -> dict:
    """군을 설명변수로 한 Cox 비례위험 모형. 대조군 대비 위험비를 낸다 (동점은 Breslow 방법)."""
    time, event, group = np.asarray(time, dtype=float), np.asarray(event, dtype=bool), np.asarray(group)
    others = [g for g in np.unique(group) if g != control]
    x = np.column_stack([(group == g).astype(float) for g in others])
    beta = np.zeros(len(others))
    null_ll = _cox_loglik(beta, x, time, event)[0]
    for _ in range(50):
        ll, grad, info = _cox_loglik(beta, x, time, event)
        step = np.linalg.solve(info, grad)
        beta = beta + step
        if np.max(np.abs(step)) < 1e-12:
            break
    ll, grad, info = _cox_loglik(beta, x, time, event)
    cov = np.linalg.inv(info)
    se = np.sqrt(np.diag(cov))
    z = stats.norm.ppf(1 - alpha / 2)
    k = len(others)
    lr = 2 * (ll - null_ll)
    wald = float(beta @ info @ beta)
    hr = pd.DataFrame({
        "group": others, "control": control, "log_hr": beta, "std_err": se,
        "hr": np.exp(beta), "hr_lower": np.exp(beta - z * se), "hr_upper": np.exp(beta + z * se),
        "p_value": 2 * stats.norm.sf(np.abs(beta / se)),
    })
    return {
        "hazard_ratios": hr, "neg_loglik": -ll, "neg_loglik_null": -null_ll,
        "lr_chi2": lr, "lr_p": float(stats.chi2.sf(lr, k)),
        "wald_chi2": wald, "wald_p": float(stats.chi2.sf(wald, k)), "df": k,
    }


def survival_analysis(
    adtte: pd.DataFrame,
    by: str = "TRTP",
    time: str = "AVAL",
    censor: str = "CNSR",
    control=None,
    alpha: float = 0.05,
) -> dict:
    """군별 Kaplan-Meier 곡선과 요약, 군 간 검정, Cox 모형을 한 번에 계산한다.

    censor 열은 0이면 사건 발생, 그 외 값이면 중도절단이다 (ADTTE의 CNSR 규칙).
    control 을 주지 않으면 군 이름 순서로 마지막 군을 대조군으로 쓴다.
    """
    d = adtte[[by, time, censor]].dropna()
    t, e, g = d[time].to_numpy(dtype=float), (d[censor] == 0).to_numpy(), d[by].to_numpy()
    levels = sorted(pd.unique(g).tolist())
    control = levels[-1] if control is None else control

    curves, rows = [], []
    for level in levels + ["전체"]:
        m = np.ones(len(d), dtype=bool) if level == "전체" else g == level
        km = km_table(t[m], e[m], alpha)
        rows.append({by: level} | km_summary(km))
        if level != "전체":
            km.insert(0, by, level)
            curves.append(km.drop(columns=["loglog_lower", "loglog_upper"]))
    res = {"summary": pd.DataFrame(rows), "curves": pd.concat(curves, ignore_index=True)}
    if len(levels) > 1:
        res["tests"] = group_tests(t, e, g)
        res["cox"] = cox_model(t, e, g, control, alpha)
    return res
