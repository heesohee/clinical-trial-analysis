"""Python TEAE 요약을 JMP Clinical 19.2.1 출력(tests/reference/teae)과 비교한다.

기준 CSV는 jsl/ref_teae.jsl 로 만든다. 열 이름이 한국어라 위치로 읽는다.
기준 CSV의 마지막 두 열은 대상자 수, 건수다.
"""

from pathlib import Path

import pandas as pd
import pytest

from ctanalysis.teae import OVERVIEW_FILTERS, teae_summary

ROOT = Path(__file__).resolve().parents[1]
REF = ROOT / "tests" / "reference" / "teae"
DATA = ROOT / "tests" / "data"
BY = "TRT01P"


def ref(name: str, keys: list[str]) -> pd.DataFrame:
    d = pd.read_csv(REF / name, encoding="utf-8-sig")
    d.columns = keys + ["subjects", "events"]
    return d


@pytest.fixture(scope="module")
def res() -> dict:
    return teae_summary(pd.read_csv(DATA / "adae.csv"), pd.read_csv(DATA / "adsl.csv"), by=BY)


def assert_same(got: pd.DataFrame, exp: pd.DataFrame, keys: list[str]) -> None:
    g = got[keys + ["subjects", "events"]].sort_values(keys).reset_index(drop=True)
    e = exp.sort_values(keys).reset_index(drop=True)
    pd.testing.assert_frame_equal(g, e, check_dtype=False)


def test_denominators(res):
    exp = pd.read_csv(REF / "denominators.csv", encoding="utf-8-sig")
    assert res["denominators"].to_dict() == dict(zip(exp.iloc[:, 0], exp.iloc[:, 1]))


@pytest.mark.parametrize("category", list(OVERVIEW_FILTERS))
def test_overview(res, category):
    got = res["overview"]
    assert_same(got[got["category"] == category], ref(f"overview_{category}.csv", [BY]), [BY])


def test_by_soc(res):
    keys = [BY, "AEBODSYS"]
    assert_same(res["by_soc"], ref("by_soc.csv", keys), keys)


def test_by_soc_pt(res):
    keys = [BY, "AEBODSYS", "AEDECOD"]
    assert_same(res["by_soc_pt"], ref("by_soc_pt.csv", keys), keys)
