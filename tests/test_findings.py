"""Python Findings 표를 JMP Clinical 19.2.1 출력(tests/reference/findings)과 비교한다.

기준 CSV는 jsl/ref_findings.jsl 로 만든다. 열 이름이 한국어라 위치로 읽는다.
JMP가 CSV에 쓰는 값은 유효숫자 약 11자리다.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from ctanalysis.findings import findings_summary

ROOT = Path(__file__).resolve().parents[1]
REF = ROOT / "tests" / "reference" / "findings"
DATA = ROOT / "tests" / "data"
BY = "TRT01P"
KEYS = [BY, "TESTCD", "VISITNUM"]
# 기준 CSV 열 순서: 키 3개, 행 수, N, 평균(BASE), 평균(AVAL), 평균(CHG), 표준편차, 표준오차, 중앙값, 최소, 최대
STATS = ["n", "base_mean", "aval_mean", "chg_mean", "chg_std", "chg_sem", "chg_median", "chg_min", "chg_max"]


@pytest.fixture(scope="module")
def adsl() -> pd.DataFrame:
    return pd.read_csv(DATA / "adsl.csv")


@pytest.fixture(scope="module", params=["lb", "vs"])
def domain(request, adsl):
    name = request.param
    findings = pd.read_csv(DATA / f"{name}.csv", low_memory=False)
    return name, findings_summary(findings, adsl, prefix=name.upper(), by=BY)


def test_change_from_baseline(domain):
    name, res = domain
    exp = pd.read_csv(REF / f"{name}_change.csv", encoding="utf-8-sig")
    exp.columns = KEYS + ["n_rows"] + STATS
    got = res["change"].sort_values(KEYS).reset_index(drop=True)
    exp = exp.sort_values(KEYS).reset_index(drop=True)
    assert len(got) == len(exp) > 0
    pd.testing.assert_frame_equal(got[KEYS], exp[KEYS], check_dtype=False)
    np.testing.assert_allclose(
        got[STATS].to_numpy(dtype=float), exp[STATS].to_numpy(dtype=float),
        rtol=1e-8, atol=1e-8, equal_nan=True,
    )


def test_shift(domain):
    name, res = domain
    if name != "lb":
        assert "shift" not in res  # VS에는 정상범위가 없다
        return
    keys = KEYS + ["BCAT", "PCAT"]
    exp = pd.read_csv(REF / "lb_shift.csv", encoding="utf-8-sig")
    exp.columns = keys + ["count"]
    got = res["shift"][keys + ["count"]].sort_values(keys).reset_index(drop=True)
    exp = exp.sort_values(keys).reset_index(drop=True)
    pd.testing.assert_frame_equal(got, exp, check_dtype=False)
