"""노출 요약.

대상자가 시험약을 얼마나 오래, 어느 정도 용량으로 투여받았는지 군별로 요약한다.

규칙
- 분석 집단: ADSL의 pop_flag == "Y"
- 대상자별:
    n_records  = 투여 기록 수
    first_day  = 첫 투여 시험일 (EXSTDY의 최솟값)
    last_day   = 마지막 투여 시험일 (EXENDY의 최댓값)
    duration   = 투여 기간(일) = last_day - first_day + 1. 중간에 쉰 날도 포함한다
    avg_dose   = 투여 기록의 EXDOSE 평균 (기록 길이로 가중하지 않는다)
    max_dose   = EXDOSE 최댓값
- 군별: 투여 기간의 요약 통계, 평균 용량의 평균, 기록 수의 평균
- 기간 구간: 투여 기간이 기준 일수 이상인 대상자 수

결과는 tests/reference/exposure 의 JMP 출력과 비교해 검증한다.
"""

from __future__ import annotations

import pandas as pd


def subject_exposure(
    ex: pd.DataFrame, adsl: pd.DataFrame, by: str = "TRT01P", pop_flag: str | None = "SAFFL"
) -> pd.DataFrame:
    """대상자별 투여 기간과 용량."""
    per = ex.groupby("USUBJID", as_index=False).agg(
        n_records=("EXDOSE", "size"),
        first_day=("EXSTDY", "min"),
        last_day=("EXENDY", "max"),
        avg_dose=("EXDOSE", "mean"),
        max_dose=("EXDOSE", "max"),
    )
    per.insert(4, "duration", per["last_day"] - per["first_day"] + 1)
    pop = adsl if pop_flag is None else adsl[adsl[pop_flag] == "Y"]
    return pop[["USUBJID", by]].merge(per, on="USUBJID", how="inner")


def exposure_by_arm(subjects: pd.DataFrame, by: str = "TRT01P") -> pd.DataFrame:
    """군별 투여 기간 요약 통계와 평균 용량."""
    return subjects.groupby(by, as_index=False).agg(
        n=("duration", "count"),
        duration_mean=("duration", "mean"),
        duration_std=("duration", "std"),
        duration_median=("duration", "median"),
        duration_min=("duration", "min"),
        duration_max=("duration", "max"),
        avg_dose_mean=("avg_dose", "mean"),
        n_records_mean=("n_records", "mean"),
    )


def duration_categories(
    subjects: pd.DataFrame, by: str = "TRT01P", cutoffs: tuple[int, ...] = (1, 7, 14)
) -> pd.DataFrame:
    """투여 기간이 기준 일수 이상인 대상자 수와 백분율."""
    total = subjects.groupby(by)["USUBJID"].size()
    rows = []
    for days in cutoffs:
        n = subjects[subjects["duration"] >= days].groupby(by)["USUBJID"].size().reindex(total.index, fill_value=0)
        for level in total.index:
            rows.append({"min_days": days, by: level, "subjects": int(n[level]),
                         "percent": 100 * n[level] / total[level]})
    return pd.DataFrame(rows)


def exposure_summary(
    ex: pd.DataFrame,
    adsl: pd.DataFrame,
    by: str = "TRT01P",
    pop_flag: str | None = "SAFFL",
    cutoffs: tuple[int, ...] = (1, 7, 14),
) -> dict:
    """대상자별 표, 군별 표, 기간 구간 표를 한 번에 계산한다."""
    subjects = subject_exposure(ex, adsl, by, pop_flag)
    return {
        "subjects": subjects,
        "by_arm": exposure_by_arm(subjects, by),
        "categories": duration_categories(subjects, by, cutoffs),
    }
