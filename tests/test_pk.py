"""Python 약동학 분석을 JMP Clinical 19.2.1 출력(tests/reference/pk)과 비교한다.

기준 파일은 jsl/ref_pk.jsl 로 만든다 (가상 자료, 대상자 120명).
- cmax_auc.csv: 최고 농도(Summary), AUClast(수식 열의 사다리꼴 넓이 합)
- lambda_z.tsv: 마지막 3개 시점의 log(농도) 직선 적합 (Bivariate Fit Line). 대상자 번호 순서
반감기, AUCinf, 청소율 등은 위 값에서 산술로 나오는 값이라 JMP와 따로 비교하지 않는다.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from ctanalysis.pk import pk_analysis

ROOT = Path(__file__).resolve().parents[1]
REF = ROOT / "tests" / "reference" / "pk"
DATA = ROOT / "tests" / "data"


@pytest.fixture(scope="module")
def res() -> dict:
    return pk_analysis(pd.read_csv(DATA / "pc.csv"), pd.read_csv(DATA / "adsl.csv"), by="TRT01P", dose=100)


def test_cmax_auc(res):
    exp = pd.read_csv(REF / "cmax_auc.csv", encoding="utf-8-sig")
    exp.columns = ["USUBJID", "n_points", "cmax", "auc_last"]
    got = res["parameters"].sort_values("USUBJID").reset_index(drop=True)
    exp = exp.sort_values("USUBJID").reset_index(drop=True)
    assert len(got) == len(exp) == 120
    assert got["USUBJID"].tolist() == exp["USUBJID"].tolist()
    np.testing.assert_array_equal(got["n_points"], exp["n_points"])
    np.testing.assert_allclose(got["cmax"], exp["cmax"], rtol=1e-9)
    np.testing.assert_allclose(got["auc_last"], exp["auc_last"], rtol=1e-9)


def test_terminal_slope(res):
    exp = pd.read_csv(REF / "lambda_z.tsv", sep="\t", encoding="utf-8-sig")
    got = res["parameters"].sort_values("USUBJID").reset_index(drop=True)
    assert len(exp) == 120
    np.testing.assert_allclose(got["r2"], exp["rsquare"], rtol=1e-8)
    falling = exp["slope"] < 0
    np.testing.assert_allclose(got.loc[falling, "lambda_z"], -exp.loc[falling, "slope"], rtol=1e-9)
    # 기울기가 0 이상인 대상자는 lambda_z 를 구하지 않는다
    assert got.loc[~falling, "lambda_z"].isna().all()


def test_derived(res):
    p = res["parameters"].dropna(subset=["lambda_z"])
    np.testing.assert_allclose(p["half_life"], np.log(2) / p["lambda_z"])
    np.testing.assert_allclose(p["auc_inf"], p["auc_last"] + p["clast"] / p["lambda_z"])
    np.testing.assert_allclose(p["cl_f"], p["dose"] / p["auc_inf"])
    assert set(res["summary"]["TRT01P"]) == {"Drug A"}
