"""사망·중대한 이상반응.

임상시험 결과보고서(ICH E3 12.3)의 사망, 중대한 이상반응 항목에 해당한다.
중대한(또는 사망으로 이어진) TEAE의 목록, 이상반응명별 대상자 수, 첫 발생일을 낸다.

규칙
- 분석 집단과 TEAE 정의는 TEAE 요약과 같다 (SAFFL == "Y", AESTDY >= 1)
- kind="serious": AESER == "Y" 인 TEAE
- kind="fatal":   AEOUT == "FATAL" 인 TEAE
- 이상반응명별: 군 × SOC × PT 의 대상자 수(한 대상자는 한 번만)와 건수
- 첫 발생일: 대상자별 AESTDY 의 최솟값

결과는 tests/reference/serious_ae 의 JMP 출력과 비교해 검증한다.
"""

from __future__ import annotations

import pandas as pd

from ctanalysis.teae import denominators, prepare_teae

FILTERS = {
    "serious": lambda d: d["AESER"] == "Y",
    "fatal": lambda d: d["AEOUT"] == "FATAL",
}
LISTING_COLUMNS = ["USUBJID", "AEBODSYS", "AEDECOD", "AESTDY", "AESEV", "AESER", "AEREL", "AEACN", "AEOUT"]


def serious_ae_report(
    adae: pd.DataFrame,
    adsl: pd.DataFrame,
    kind: str = "serious",
    by: str = "TRT01P",
    pop_flag: str | None = "SAFFL",
    start_day: str = "AESTDY",
) -> dict:
    """목록, 이상반응명별 표, 대상자별 첫 발생일, 군별 요약을 한 번에 계산한다."""
    denom = denominators(adsl, by, pop_flag)
    teae = prepare_teae(adae, adsl, by, pop_flag, start_day)
    sub = teae[FILTERS[kind](teae)]

    listing = sub[[by] + [c for c in LISTING_COLUMNS if c in sub.columns]]
    listing = listing.sort_values([by, "USUBJID", start_day]).reset_index(drop=True)

    by_pt = (
        sub.groupby([by, "AEBODSYS", "AEDECOD"])
        .agg(subjects=("USUBJID", "nunique"), events=("USUBJID", "size"))
        .reset_index()
    )
    by_pt["percent"] = 100 * by_pt["subjects"] / by_pt[by].map(denom)
    by_pt = by_pt[[by, "AEBODSYS", "AEDECOD", "subjects", "percent", "events"]]

    subjects = (
        sub.groupby([by, "USUBJID"])
        .agg(events=("USUBJID", "size"), first_day=(start_day, "min"))
        .reset_index()
    )
    onset = (
        subjects.groupby(by)
        .agg(subjects=("USUBJID", "size"), events=("events", "sum"), first_day_mean=("first_day", "mean"),
             first_day_median=("first_day", "median"), first_day_min=("first_day", "min"),
             first_day_max=("first_day", "max"))
        .reindex(denom.index)
        .reset_index()
    )
    onset[["subjects", "events"]] = onset[["subjects", "events"]].fillna(0).astype(int)
    onset.insert(1, "n_subjects", onset[by].map(denom).to_numpy())
    onset.insert(3, "percent", 100 * onset["subjects"] / onset["n_subjects"])
    return {"listing": listing, "by_pt": by_pt, "subjects": subjects, "summary": onset}
