"""종양 반응 테스트.

1) 판정 규칙: JMP와 비교할 수 없어서, 손으로 계산한 작은 예로 확인한다.
2) 집계와 검정: 가상 자료(tests/data/tr.csv)로 JMP Clinical 19.2.1 출력(tests/reference/tumor)과 비교한다.
   기준 파일은 jsl/ref_tumor.jsl 로 만든다. JMP의 방향은 이 모듈과 반대다
   (위험도 차이 = 대조군 − 시험군, 승산비 = 대조군 ÷ 시험군, Fisher "왼쪽" = 시험군이 더 큼).
"""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from ctanalysis.tumor import exact_ci, tumor_response, visit_responses

ROOT = Path(__file__).resolve().parents[1]
REF = ROOT / "tests" / "reference" / "tumor"
BY = "TRT01P"


def make(sizes: list[float], new: list[str] | None = None) -> pd.DataFrame:
    """기저치 1회 + 방문들로 된 대상자 한 명의 자료."""
    n = len(sizes)
    return pd.DataFrame({
        "USUBJID": "S1", "TRSTRESN": sizes, "TRBLFL": ["Y"] + [""] * (n - 1),
        "VISITNUM": range(1, n + 1), "NEWLFL": ["N"] + (new or ["N"] * (n - 1)),
    })


@pytest.mark.parametrize("sizes,new,expected", [
    ([100, 80, 70, 60], None, ["SD", "PR", "PR"]),        # −20%, −30%, −40%
    ([100, 69, 0], None, ["PR", "CR"]),                   # 소실은 CR
    ([100, 110, 119, 120], None, ["SD", "SD", "PD"]),     # nadir 100 대비 +20%에서 PD
    ([100, 50, 59, 60], None, ["PR", "PR", "PD"]),        # nadir 50 대비 +20%(=60)이고 10 mm 증가 → PD
    ([20, 10, 14], None, ["PR", "PR"]),                   # +40%지만 4 mm 증가라 PD 아님
    ([100, 60], ["Y"], ["PD"]),                           # 새 병변은 크기와 상관없이 PD
])
def test_visit_rules(sizes, new, expected):
    assert visit_responses(make(sizes, new))["RESP"].tolist() == expected


def test_best_response_stops_at_first_pd():
    tr = make([100, 95, 125, 60])  # SD, PD, 그 뒤의 PR은 세지 않는다
    adsl = pd.DataFrame({"USUBJID": ["S1"], BY: ["A"]})
    assert tumor_response(tr, adsl, by=BY)["subjects"]["BOR"].tolist() == ["SD"]


def test_exact_ci():
    lo, hi = exact_ci(21, 40)
    assert (lo, hi) == pytest.approx((0.36130, 0.68490), abs=5e-5)  # Clopper-Pearson 표의 값
    assert exact_ci(0, 10)[0] == 0 and exact_ci(10, 10)[1] == 1


@pytest.fixture(scope="module")
def res() -> dict:
    return tumor_response(pd.read_csv(ROOT / "tests" / "data" / "tr.csv"), pd.read_csv(ROOT / "tests" / "data" / "adsl.csv"),
                          by=BY, control="Placebo")


def matrix(name: str) -> np.ndarray:
    lines = (REF / "orr_tests.txt").read_text(encoding="utf-8-sig").splitlines()
    body = lines[lines.index(name) + 1]
    return np.array([float(v) for v in body.strip("[]").replace(",", " ").split()])


def test_best_change_matches_jmp(res):
    exp = pd.read_csv(REF / "best_change.csv", encoding="utf-8-sig").sort_values("USUBJID").reset_index(drop=True)
    got = res["subjects"][res["subjects"]["n_visits"] > 0].sort_values("USUBJID").reset_index(drop=True)
    assert got["USUBJID"].tolist() == exp["USUBJID"].tolist()
    np.testing.assert_array_equal(got["n_visits"], exp["NVISITS"])
    np.testing.assert_allclose(got["BASE"], exp["BASE"])
    np.testing.assert_allclose(got["best_pchg"], exp["BESTPCHG"], rtol=1e-9)


def test_counts_match_jmp(res):
    exp = pd.read_csv(REF / "counts.csv", encoding="utf-8-sig")
    exp.columns = [BY, "BOR", "subjects"]
    keys = [BY, "BOR"]
    got = res["counts"][exp.columns].sort_values(keys).reset_index(drop=True)
    pd.testing.assert_frame_equal(got, exp.sort_values(keys).reset_index(drop=True), check_dtype=False)


def test_orr_comparison_matches_jmp(res):
    c = res["comparison"].iloc[0]
    left, right, two = matrix("fisher")
    assert c["fisher_greater_p"] == pytest.approx(left, rel=1e-8)
    assert c["fisher_less_p"] == pytest.approx(right, rel=1e-8)
    assert c["fisher_p"] == pytest.approx(two, rel=1e-8)
    rd, lo, hi = matrix("risk_difference")
    assert (c["rd"], c["rd_lo"], c["rd_hi"]) == pytest.approx((-rd, -hi, -lo), rel=1e-10)
    odds, lo, hi = matrix("odds_ratio")
    assert (c["or"], c["or_lo"], c["or_hi"]) == pytest.approx((1 / odds, 1 / hi, 1 / lo), rel=1e-10)
