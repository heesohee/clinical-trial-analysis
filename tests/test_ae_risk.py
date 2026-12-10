"""Python AE 위험 리포트를 JMP Clinical 19.2.1 출력(tests/reference/ae_risk)과 비교한다.

기준 파일 risk_by_pt.tsv 는 jsl/ref_ae_risk.jsl 로 만든다 (가상 자료의 대표용어 9개, 전체 자릿수).
JMP의 방향은 이 모듈과 반대이므로 비교할 때 바꾼다.
- JMP 위험도 차이 = P(Y|Placebo) - P(Y|Drug A)  → 부호를 바꾸고 상·하한을 맞바꾼다
- JMP 승산비 = odds(Y|Placebo) / odds(Y|Drug A) → 역수를 취하고 상·하한을 맞바꾼다
- JMP Fisher "왼쪽" = 시험군이 더 큼, "오른쪽" = 시험군이 더 작음

상대 위험도는 JMP 옵션이 대화상자를 띄워 스크립트로 뽑지 못했다. 그래서 JMP와 비교하지 않는다.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from ctanalysis.ae_risk import ae_risk_report

ROOT = Path(__file__).resolve().parents[1]
REF = ROOT / "tests" / "reference" / "ae_risk" / "risk_by_pt.tsv"
DATA = ROOT / "tests" / "data"


@pytest.fixture(scope="module")
def both() -> pd.DataFrame:
    got = ae_risk_report(
        pd.read_csv(DATA / "adae.csv"), pd.read_csv(DATA / "adsl.csv"),
        treatment="Drug A", control="Placebo",
    )
    exp = pd.read_csv(REF, sep="\t", encoding="utf-8-sig")
    assert len(got) == len(exp) == 9
    return got.merge(exp, left_on="AEDECOD", right_on="term", suffixes=("", "_jmp"), validate="1:1")


def test_counts(both):
    assert len(both) == 9
    np.testing.assert_array_equal(both["n_trt"], both["n_trt_jmp"])
    np.testing.assert_array_equal(both["n_ctl"], both["n_ctl_jmp"])


def test_risk_difference(both):
    np.testing.assert_allclose(both["rd"], -both["rd_jmp"], atol=1e-12)
    np.testing.assert_allclose(both["rd_lo"], -both["rd_hi_jmp"], atol=1e-12)
    np.testing.assert_allclose(both["rd_hi"], -both["rd_lo_jmp"], atol=1e-12)


def test_odds_ratio(both):
    d = both[both["or_lo_jmp"].notna()]
    assert len(d) == len(both)
    np.testing.assert_allclose(d["or"], 1 / d["or_jmp"], rtol=1e-10)
    np.testing.assert_allclose(d["or_lo"], 1 / d["or_hi_jmp"], rtol=1e-10)
    np.testing.assert_allclose(d["or_hi"], 1 / d["or_lo_jmp"], rtol=1e-10)
    # 칸이 0인 용어는 JMP도 신뢰구간을 내지 않는다
    assert both.loc[both["or_lo_jmp"].isna(), "or_lo"].isna().all()


def test_fisher(both):
    np.testing.assert_allclose(both["fisher_p"], both["fisher_two"], rtol=1e-8)
    np.testing.assert_allclose(both["fisher_greater_p"], both["fisher_left"], rtol=1e-8)
    np.testing.assert_allclose(both["fisher_less_p"], both["fisher_right"], rtol=1e-8)
