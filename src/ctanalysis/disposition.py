"""대상자 흐름.

시험을 마친 대상자와 중단한 대상자를 사유별로 투여군마다 센다.

규칙
- 대상: ADSL의 모든 대상자 (pop_flag 를 주면 그 열이 "Y" 인 대상자만)
- DS에서 DSCAT == category (기본 "DISPOSITION EVENT") 인 기록만 쓴다
- 투여군 × DSDECOD 로 대상자 수를 센다. 한 대상자는 같은 사유에서 한 번만 센다
- 백분율의 분모는 그 군의 전체 대상자 수

결과는 tests/reference/disposition 의 JMP 출력과 비교해 검증한다.
"""

from __future__ import annotations

import pandas as pd


def disposition_summary(
    ds: pd.DataFrame,
    adsl: pd.DataFrame,
    by: str = "TRT01P",
    pop_flag: str | None = None,
    category: str | None = "DISPOSITION EVENT",
    completed: str = "COMPLETED",
) -> dict:
    """분모, 사유별 표, 완료·중단 요약을 계산한다."""
    pop = adsl if pop_flag is None else adsl[adsl[pop_flag] == "Y"]
    denom = pop.groupby(by)["USUBJID"].nunique().rename("n_subjects")

    d = ds if category is None or "DSCAT" not in ds.columns else ds[ds["DSCAT"] == category]
    d = d.merge(pop[["USUBJID", by]], on="USUBJID", how="inner")
    by_term = d.groupby([by, "DSDECOD"])["USUBJID"].nunique().rename("subjects").reset_index()
    by_term["percent"] = 100 * by_term["subjects"] / by_term[by].map(denom)

    status = by_term.assign(status=by_term["DSDECOD"].eq(completed).map({True: "완료", False: "중단"}))
    overall = status.groupby([by, "status"], as_index=False)["subjects"].sum()
    overall["percent"] = 100 * overall["subjects"] / overall[by].map(denom)
    return {"denominators": denom, "by_term": by_term, "overall": overall}
