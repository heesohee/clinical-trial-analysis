"""약동학 비구획 분석.

대상자별 혈중 농도-시간 기록에서 약동학 지표를 구하고 군별로 요약한다.

대상자별 지표
- cmax, tmax      : 최고 농도와 그 시점 (같은 값이 여러 번이면 첫 시점)
- tlast, clast    : 농도가 0보다 큰 마지막 시점과 그 농도
- auc_last        : 0 ~ tlast 의 농도-시간 곡선 아래 넓이 (선형 사다리꼴)
- lambda_z        : 소실 속도 상수. 마지막 n_terminal 개 시점의 log(농도) 대 시간 직선의 기울기에 −1을 곱한 값
- r2              : 그 직선 적합의 결정계수
- half_life       : 반감기 = ln 2 / lambda_z
- auc_inf         : auc_last + clast / lambda_z
- auc_extrap_pct  : auc_inf 중 외삽한 부분의 비율 (%)
- cl_f, vz_f      : 겉보기 청소율 = 용량 / auc_inf, 겉보기 분포용적 = 용량 / (lambda_z × auc_inf). 용량이 있을 때만

기울기가 0 이상이면(농도가 줄지 않으면) lambda_z 와 거기서 나오는 지표는 구하지 않는다.
결과는 tests/reference/pk 의 JMP 출력과 비교해 검증한다.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

PARAMETERS = ["cmax", "tmax", "auc_last", "auc_inf", "half_life", "cl_f", "vz_f"]


def nca(time: np.ndarray, conc: np.ndarray, dose: float | None = None, n_terminal: int = 3) -> dict:
    """대상자 한 명의 비구획 분석."""
    order = np.argsort(time)
    t, c = np.asarray(time, dtype=float)[order], np.asarray(conc, dtype=float)[order]
    nan = float("nan")
    out = {"n_points": len(t), "cmax": float(c.max()), "tmax": float(t[c.argmax()])}

    positive = np.flatnonzero(c > 0)
    last = positive[-1] if len(positive) else 0
    out["tlast"], out["clast"] = float(t[last]), float(c[last])
    out["auc_last"] = float(np.sum(np.diff(t[: last + 1]) * (c[:last] + c[1 : last + 1]) / 2))

    out |= {"lambda_z": nan, "r2": nan, "half_life": nan, "auc_inf": nan, "auc_extrap_pct": nan,
            "cl_f": nan, "vz_f": nan}
    tail = positive[-n_terminal:]
    if len(tail) == n_terminal and n_terminal >= 2:
        x, y = t[tail], np.log(c[tail])
        slope, _ = np.polyfit(x, y, 1)
        sst = np.sum((y - y.mean()) ** 2)
        resid = y - np.polyval(np.polyfit(x, y, 1), x)
        out["r2"] = float(1 - np.sum(resid**2) / sst) if sst > 0 else nan
        if slope < 0:
            lam = -float(slope)
            auc_inf = out["auc_last"] + out["clast"] / lam
            out |= {"lambda_z": lam, "half_life": float(np.log(2) / lam), "auc_inf": auc_inf,
                    "auc_extrap_pct": 100 * (auc_inf - out["auc_last"]) / auc_inf}
            if dose is not None and not np.isnan(dose) and dose > 0:
                out |= {"cl_f": dose / auc_inf, "vz_f": dose / (lam * auc_inf)}
    return out


def _stats(x: pd.Series) -> dict:
    x = x.dropna()
    if x.empty:
        return {"n": 0}
    pos = x[x > 0]
    return {
        "n": len(x), "mean": x.mean(), "std": x.std(), "cv_pct": 100 * x.std() / x.mean() if x.mean() else np.nan,
        "geo_mean": float(np.exp(np.log(pos).mean())) if len(pos) == len(x) else np.nan,
        "median": x.median(), "min": x.min(), "max": x.max(),
    }


def pk_analysis(
    pc: pd.DataFrame,
    adsl: pd.DataFrame | None = None,
    by: str | None = None,
    dose: float | str | None = None,
    time: str = "PCTPTNUM",
    conc: str = "PCSTRESN",
    n_terminal: int = 3,
) -> dict:
    """대상자별 지표, 군별 요약, 시점별 평균 농도를 한 번에 계산한다.

    by   : ADSL의 군 열. 주지 않으면 전체를 한 군으로 본다.
    dose : 용량. 숫자면 모든 대상자에게 같은 값, 문자열이면 ADSL의 그 열을 쓴다.
    """
    d = pc[["USUBJID", time, conc]].dropna()
    info = pd.DataFrame({"USUBJID": d["USUBJID"].unique()})
    group = by if by is not None else "group"
    if adsl is not None and by is not None:
        info = info.merge(adsl[["USUBJID", by]], on="USUBJID", how="inner")
    else:
        info[group] = "전체"
    if isinstance(dose, str):
        info = info.merge(adsl[["USUBJID", dose]].rename(columns={dose: "dose"}), on="USUBJID", how="left")
    else:
        info["dose"] = np.nan if dose is None else float(dose)

    rows = []
    for (sid, grp, ds), g in d.merge(info, on="USUBJID").groupby(["USUBJID", group, "dose"], dropna=False, sort=True):
        rows.append({"USUBJID": sid, group: grp, "dose": ds}
                    | nca(g[time].to_numpy(), g[conc].to_numpy(), ds, n_terminal))
    params = pd.DataFrame(rows)

    summary = []
    for grp, g in params.groupby(group, sort=True):
        for p in PARAMETERS:
            summary.append({group: grp, "parameter": p} | _stats(g[p]))
    summary = pd.DataFrame(summary)

    profile = (
        d.merge(info[["USUBJID", group]], on="USUBJID")
        .groupby([group, time])[conc].agg(n="count", mean="mean", std="std").reset_index()
    )
    return {"parameters": params, "summary": summary[summary["n"] > 0].reset_index(drop=True), "profile": profile}
