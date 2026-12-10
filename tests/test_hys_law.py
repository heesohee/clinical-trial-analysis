"""Python 간독성 스크리닝을 JMP Clinical 19.2.1 출력(tests/reference/hys_law)과 비교한다.

기준 CSV는 jsl/ref_hys_law.jsl 로 만든다. JMP가 CSV에 쓰는 값은 유효숫자 약 10자리다.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from ctanalysis.hys_law import hys_law_screening

ROOT = Path(__file__).resolve().parents[1]
REF = ROOT / "tests" / "reference" / "hys_law"
DATA = ROOT / "tests" / "data"
BY = "TRT01P"


@pytest.fixture(scope="module")
def res() -> dict:
    return hys_law_screening(pd.read_csv(DATA / "lb.csv", low_memory=False), pd.read_csv(DATA / "adsl.csv"), by=BY)


def test_subjects(res):
    exp = pd.read_csv(REF / "subjects.csv", encoding="utf-8-sig").sort_values("USUBJID").reset_index(drop=True)
    got = res["subjects"].sort_values("USUBJID").reset_index(drop=True)
    assert len(got) == len(exp) == 585
    assert got["USUBJID"].tolist() == exp["USUBJID"].tolist()
    assert got[BY].tolist() == exp[BY].tolist()
    for col in ["ALT", "AST", "BILI", "ALP", "AT"]:
        np.testing.assert_allclose(got[col], exp[col], rtol=1e-7, equal_nan=True, err_msg=col)
    assert got["QUADRANT"].tolist() == exp["QUADRANT"].tolist()
    assert got["HYSLAW"].tolist() == exp["HYSLAW"].tolist()


def test_quadrants(res):
    exp = pd.read_csv(REF / "quadrants.csv", encoding="utf-8-sig")
    exp.columns = [BY, "QUADRANT", "subjects", "hys_law_cases"]
    keys = [BY, "QUADRANT"]
    got = res["quadrants"][exp.columns].sort_values(keys).reset_index(drop=True)
    pd.testing.assert_frame_equal(got, exp.sort_values(keys).reset_index(drop=True), check_dtype=False)


def test_cases(res):
    assert len(res["cases"]) == 3
    assert (res["cases"]["QUADRANT"] == "Hy's Law").all()
