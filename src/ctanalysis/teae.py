"""치료 후 발생 이상반응(TEAE) 요약.

투여군별로 TEAE를 겪은 대상자 수(%)와 건수를 개요, 기관계 분류(SOC),
SOC × 대표용어(PT) 수준에서 센다. 결과는 tests/reference/teae 의 JMP
출력과 비교해 검증한다.

TEAE 정의(기본값): 안전성 분석 집단(SAFFL == "Y")에서 시작일의 시험일
(AESTDY)이 1 이상인 이상반응.
"""

from __future__ import annotations

from typing import Callable

import pandas as pd

# 개요 표의 행. 이름 → TEAE 행을 고르는 조건.
OVERVIEW_FILTERS: dict[str, Callable[[pd.DataFrame], pd.Series]] = {
    "any": lambda d: pd.Series(True, index=d.index),
    "serious": lambda d: d["AESER"] == "Y",
    "severe": lambda d: d["AESEV"] == "SEVERE",
    "related": lambda d: d["AEREL"].isin(["RELATED", "POSSIBLY RELATED"]),
    "withdrawn": lambda d: d["AEACN"] == "DRUG WITHDRAWN",
    "fatal": lambda d: d["AEOUT"] == "FATAL",
}


def denominators(
    adsl: pd.DataFrame, by: str = "TRT01P", pop_flag: str | None = "SAFFL"
) -> pd.Series:
    """분석 집단의 군별 대상자 수 (백분율의 분모)."""
    pop = adsl if pop_flag is None else adsl[adsl[pop_flag] == "Y"]
    return pop.groupby(by)["USUBJID"].nunique().rename("n_subjects")


def prepare_teae(
    adae: pd.DataFrame,
    adsl: pd.DataFrame,
    by: str = "TRT01P",
    pop_flag: str | None = "SAFFL",
    start_day: str = "AESTDY",
) -> pd.DataFrame:
    """ADAE에 투여군을 붙이고 분석 집단의 TEAE 행만 남긴다."""
    pop = adsl if pop_flag is None else adsl[adsl[pop_flag] == "Y"]
    merged = adae.merge(pop[["USUBJID", by]], on="USUBJID", how="inner")
    return merged[merged[start_day] >= 1].reset_index(drop=True)


def _count(teae: pd.DataFrame, keys: list[str], denom: pd.Series, by: str) -> pd.DataFrame:
    out = (
        teae.groupby(keys, sort=True)
        .agg(subjects=("USUBJID", "nunique"), events=("USUBJID", "size"))
        .reset_index()
    )
    out["percent"] = 100 * out["subjects"] / out[by].map(denom)
    return out[keys + ["subjects", "percent", "events"]]


def teae_overview(teae: pd.DataFrame, denom: pd.Series, by: str = "TRT01P") -> pd.DataFrame:
    """조건(전체, 중대한, 중증, 약물 관련, 투여 중단, 사망)별 대상자 수와 건수."""
    parts = []
    for name, cond in OVERVIEW_FILTERS.items():
        part = _count(teae[cond(teae)], [by], denom, by)
        part.insert(0, "category", name)
        parts.append(part)
    return pd.concat(parts, ignore_index=True)


def teae_by_term(
    teae: pd.DataFrame,
    denom: pd.Series,
    by: str = "TRT01P",
    levels: tuple[str, ...] = ("AEBODSYS", "AEDECOD"),
) -> pd.DataFrame:
    """용어 수준별 대상자 수와 건수. 한 대상자는 같은 용어에서 한 번만 센다."""
    return _count(teae, [by, *levels], denom, by)


def teae_summary(
    adae: pd.DataFrame,
    adsl: pd.DataFrame,
    by: str = "TRT01P",
    pop_flag: str | None = "SAFFL",
    start_day: str = "AESTDY",
) -> dict:
    """분모, 개요, SOC별, SOC × PT별 표를 한 번에 계산한다."""
    denom = denominators(adsl, by, pop_flag)
    teae = prepare_teae(adae, adsl, by, pop_flag, start_day)
    return {
        "denominators": denom,
        "overview": teae_overview(teae, denom, by),
        "by_soc": teae_by_term(teae, denom, by, ("AEBODSYS",)),
        "by_soc_pt": teae_by_term(teae, denom, by, ("AEBODSYS", "AEDECOD")),
    }
