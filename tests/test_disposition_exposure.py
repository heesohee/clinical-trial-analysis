"""대상자 흐름과 노출 요약을 JMP Clinical 19.2.1 출력과 비교한다.

기준 CSV는 jsl/ref_disposition_exposure.jsl 로 만든다. 열 이름이 한국어라 위치로 읽는다.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from ctanalysis.disposition import disposition_summary
from ctanalysis.exposure import exposure_summary

ROOT = Path(__file__).resolve().parents[1]
REF = ROOT / "tests" / "reference"
DATA = ROOT / "tests" / "data"
BY = "TRT01P"


@pytest.fixture(scope="module")
def adsl() -> pd.DataFrame:
    return pd.read_csv(DATA / "adsl.csv")


def ref(path: str) -> pd.DataFrame:
    return pd.read_csv(REF / path, encoding="utf-8-sig")


def test_disposition(adsl):
    res = disposition_summary(pd.read_csv(DATA / "ds.csv"), adsl, by=BY)
    exp = ref("disposition/denominators.csv")
    assert res["denominators"].to_dict() == dict(zip(exp.iloc[:, 0], exp.iloc[:, 1]))

    keys = [BY, "DSDECOD"]
    exp = ref("disposition/by_term.csv")
    exp.columns = keys + ["subjects"]
    got = res["by_term"][keys + ["subjects"]].sort_values(keys).reset_index(drop=True)
    pd.testing.assert_frame_equal(got, exp.sort_values(keys).reset_index(drop=True), check_dtype=False)

    # 완료 + 중단 = 군의 전체 대상자 수 (이 샘플은 대상자마다 종료 기록이 하나씩 있다)
    assert res["overall"].groupby(BY)["subjects"].sum().to_dict() == res["denominators"].to_dict()


def test_exposure_subjects(adsl):
    res = exposure_summary(pd.read_csv(DATA / "ex.csv"), adsl, by=BY)
    exp = ref("exposure/subjects.csv").sort_values("USUBJID").reset_index(drop=True)
    got = res["subjects"].sort_values("USUBJID").reset_index(drop=True)
    assert len(got) == len(exp) == 585
    assert got["USUBJID"].tolist() == exp["USUBJID"].tolist()
    assert got[BY].tolist() == exp[BY].tolist()
    pairs = {"n_records": "NREC", "first_day": "FIRSTDY", "last_day": "LASTDY", "duration": "DUR",
             "avg_dose": "AVGDOSE", "max_dose": "MAXDOSE"}
    for mine, jmp in pairs.items():
        np.testing.assert_allclose(got[mine], exp[jmp], rtol=1e-9, err_msg=mine)


def test_exposure_by_arm(adsl):
    res = exposure_summary(pd.read_csv(DATA / "ex.csv"), adsl, by=BY)
    exp = ref("exposure/by_arm.csv")
    got = res["by_arm"]
    assert got[BY].tolist() == exp.iloc[:, 0].tolist()
    # 기준 열 순서: 군, 행 수, N, 평균, 표준편차, 중앙값, 최소, 최대, 평균(평균 용량), 평균(기록 수)
    cols = ["n", "duration_mean", "duration_std", "duration_median", "duration_min", "duration_max", "avg_dose_mean"]
    np.testing.assert_allclose(got[cols].to_numpy(dtype=float), exp.iloc[:, 2:9].to_numpy(dtype=float), rtol=1e-9)
    # 기록 수의 평균은 JMP가 소수 첫째 자리까지만 CSV에 쓴다
    np.testing.assert_allclose(got["n_records_mean"], exp.iloc[:, 9], atol=0.05)
