"""Python 결과를 JMP Clinical 19.2.1 출력(tests/reference/demographics)과 비교한다.

기준 CSV는 jsl/ref_demographics.jsl 로 만든다. JMP가 한국어로 설치되어 있어
열 이름이 한국어이므로 열은 위치로 읽는다. 리포트 표에서 뽑은 값은 JMP가
표시 자릿수로 반올림한 것이라, 그 자릿수만큼만 비교한다.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from ctanalysis.demographics import (
    categorical_counts,
    chi_square_tests,
    continuous_summary,
    oneway_anova,
)

ROOT = Path(__file__).resolve().parents[1]
REF = ROOT / "tests" / "reference" / "demographics"
DATA = ROOT / "tests" / "data" / "adsl.csv"
BY = "TRT01P"


def ref(name: str) -> pd.DataFrame:
    return pd.read_csv(REF / name, encoding="utf-8-sig")


@pytest.fixture(scope="module")
def adsl() -> pd.DataFrame:
    return pd.read_csv(DATA)


def test_age_summary(adsl):
    got = continuous_summary(adsl, "AGE", BY)
    exp = ref("age_summary.csv")
    assert list(got[BY]) == list(exp.iloc[:, 0])
    # 기준 열 순서: 행 수, N, 평균, 표준편차, 표준오차, 최소, 최대, 중앙값, Q25, Q75
    cols = ["n_rows", "n", "mean", "std", "sem", "min", "max", "median", "q25", "q75"]
    np.testing.assert_allclose(
        got[cols].to_numpy(dtype=float), exp.iloc[:, 1:].to_numpy(dtype=float), rtol=1e-9
    )


def test_age_anova(adsl):
    got = oneway_anova(adsl, "AGE", BY)
    exp = ref("age_anova.csv")
    np.testing.assert_array_equal(got["df"], exp.iloc[:, 1])
    np.testing.assert_allclose(got["sum_sq"], exp.iloc[:, 2], atol=0.005)
    np.testing.assert_allclose(got["mean_sq"][:2], exp.iloc[:2, 3], atol=0.0005)
    assert got["f_ratio"][0] == pytest.approx(exp.iloc[0, 4], abs=5e-5)
    assert got["p_value"][0] == pytest.approx(exp.iloc[0, 5], abs=5e-5)


@pytest.mark.parametrize("var", ["SEX", "RACE", "AGEGR1"])
def test_categorical(adsl, var):
    got = categorical_counts(adsl, var, BY)
    exp = ref(f"{var}_counts.csv")
    assert got[[BY, var]].astype(str).values.tolist() == exp.iloc[:, :2].astype(str).values.tolist()
    np.testing.assert_array_equal(got["count"], exp.iloc[:, 2])

    t = chi_square_tests(adsl, var, BY)
    s = ref(f"{var}_tests_summary.csv").iloc[0]
    assert t["n"] == s.iloc[0]
    assert t["df"] == s.iloc[1]
    assert t["neg_loglik"] == pytest.approx(s.iloc[2], rel=1e-7)
    assert t["r2_u"] == pytest.approx(s.iloc[3], abs=5e-5)

    tests = ref(f"{var}_tests.csv")  # 1행 가능도비, 2행 Pearson
    assert t["lr_chi2"] == pytest.approx(tests.iloc[0, 1], abs=5e-4)
    assert t["lr_p"] == pytest.approx(tests.iloc[0, 2], abs=5e-5)
    assert t["pearson_chi2"] == pytest.approx(tests.iloc[1, 1], abs=5e-4)
    assert t["pearson_p"] == pytest.approx(tests.iloc[1, 2], abs=5e-5)
