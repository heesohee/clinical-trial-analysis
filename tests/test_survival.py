"""Python 생존분석을 JMP Clinical 19.2.1 출력(tests/reference/survival)과 비교한다.

기준 파일은 jsl/ref_survival.jsl 로 만든다.
- survival_tables.txt: Survival 플랫폼 리포트의 표 (#1 요약, #2 분위수, #3 군 간 검정, #4·#5 군별 추정표)
- km_estimates.csv: Save Estimates 로 저장한 생존율과 신뢰구간
- ph_tables.txt: Proportional Hazard 리포트의 표 (#5 전체 모형, #6 모수 추정값, #9 Wald 검정)

JMP의 Cox 모형은 군을 효과 코딩(+1/−1)하므로, 추정값과 표준오차에 2를 곱한 것이 로그 위험비다.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from ctanalysis.survival import survival_analysis

ROOT = Path(__file__).resolve().parents[1]
REF = ROOT / "tests" / "reference" / "survival"
DATA = ROOT / "tests" / "data" / "adtte.csv"
BY = "TRTP"


def tables(name: str) -> dict[int, np.ndarray]:
    """'#번호' 다음에 오는 JSL 행렬 문자열을 읽는다. 결측은 '.' 이다."""
    out = {}
    for block in (REF / name).read_text(encoding="utf-8-sig").split("#")[1:]:
        number, body = block.split("\n", 1)
        rows = [r.split() for r in body.replace("[", "").replace("]", "").replace("\n", " ").split(",")]
        out[int(number)] = np.array([[np.nan if v == "." else float(v) for v in r] for r in rows if r])
    return out


@pytest.fixture(scope="module")
def res() -> dict:
    return survival_analysis(pd.read_csv(DATA), by=BY, control="Placebo")


@pytest.fixture(scope="module")
def jmp() -> dict:
    return tables("survival_tables.txt")


def test_summary(res, jmp):
    got = res["summary"]
    assert got[BY].tolist() == ["Drug A", "Placebo", "전체"]
    np.testing.assert_allclose(got[["events", "censored", "mean", "mean_se"]].to_numpy(dtype=float), jmp[1], rtol=1e-10)
    np.testing.assert_array_equal(
        got[["median", "median_lower", "median_upper", "q25", "q75"]].to_numpy(dtype=float), jmp[2]
    )


def test_group_tests(res, jmp):
    got = res["tests"]
    assert got["test"].tolist() == ["logrank", "wilcoxon"]
    np.testing.assert_allclose(got[["chi2", "df", "p_value"]].to_numpy(dtype=float), jmp[3], rtol=1e-9)


@pytest.mark.parametrize("group,table", [("Drug A", 4), ("Placebo", 5)])
def test_km_table(res, jmp, group, table):
    got = res["curves"][res["curves"][BY] == group].reset_index(drop=True)
    exp = jmp[table][1:]  # 첫 행은 시작점 (시간 0, 생존율 1)
    # 기준 열 순서: 시간, 생존율, 고장률, 표준오차, 사건 수, 중도절단 수, 위험 대상자 수
    assert len(got) == len(exp)
    np.testing.assert_array_equal(got[["time", "events", "censored", "at_risk"]].to_numpy(dtype=float), exp[:, [0, 4, 5, 6]])
    np.testing.assert_allclose(got["survival"], exp[:, 1], rtol=1e-10)
    np.testing.assert_allclose(got["std_err"], exp[:, 3], rtol=1e-9)


def test_confidence_limits(res):
    exp = pd.read_csv(REF / "km_estimates.csv", encoding="utf-8-sig").iloc[:, :6]
    exp.columns = [BY, "time", "survival", "std_err", "lower", "upper"]
    exp = exp[exp[BY].isin(["Drug A", "Placebo"])]  # 기준 파일에는 두 군을 합친 행도 있다
    exp = exp.dropna(subset=["lower", "upper"]).drop_duplicates([BY, "time"], keep="last")
    m = res["curves"].merge(exp, on=[BY, "time"], suffixes=("", "_jmp"), validate="1:1")
    assert len(m) == len(exp) > 150
    np.testing.assert_allclose(m["lower"], m["lower_jmp"], rtol=1e-8)
    np.testing.assert_allclose(m["upper"], m["upper_jmp"], rtol=1e-8)


def test_cox(res):
    jmp = tables("ph_tables.txt")
    cox = res["cox"]
    hr = cox["hazard_ratios"].iloc[0]
    assert (hr["group"], hr["control"]) == ("Drug A", "Placebo")
    assert hr["log_hr"] == pytest.approx(2 * jmp[6][0, 0], rel=1e-7)
    assert hr["std_err"] == pytest.approx(2 * jmp[6][0, 1], rel=1e-7)
    assert cox["neg_loglik"] == pytest.approx(jmp[5][1, 0], rel=1e-12)
    assert cox["neg_loglik_null"] == pytest.approx(jmp[5][2, 0], rel=1e-12)
    assert cox["lr_chi2"] == pytest.approx(jmp[5][0, 1], rel=1e-6)
    assert cox["lr_p"] == pytest.approx(jmp[5][0, 3], rel=1e-7)
    assert cox["wald_chi2"] == pytest.approx(jmp[9][0, 2], rel=1e-7)
    assert cox["wald_p"] == pytest.approx(jmp[9][0, 3], rel=1e-7)
