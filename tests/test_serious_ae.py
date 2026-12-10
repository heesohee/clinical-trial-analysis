"""사망·중대한 이상반응을 JMP Clinical 19.2.1 출력(tests/reference/serious_ae)과 비교한다.

기준 CSV는 jsl/ref_serious_ae.jsl 로 만든다. 열 이름이 한국어라 위치로 읽는다.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from ctanalysis.serious_ae import serious_ae_report

ROOT = Path(__file__).resolve().parents[1]
REF = ROOT / "tests" / "reference" / "serious_ae"
DATA = ROOT / "tests" / "data"
BY = "TRT01P"


def ref(name: str, columns: list[str]) -> pd.DataFrame:
    d = pd.read_csv(REF / name, encoding="utf-8-sig")
    d.columns = columns
    return d


@pytest.fixture(scope="module", params=["serious", "fatal"])
def case(request):
    kind = request.param
    res = serious_ae_report(pd.read_csv(DATA / "adae.csv"), pd.read_csv(DATA / "adsl.csv"), kind=kind, by=BY)
    return kind, res


def same(got: pd.DataFrame, exp: pd.DataFrame, keys: list[str]) -> None:
    g = got[exp.columns].sort_values(keys).reset_index(drop=True)
    pd.testing.assert_frame_equal(g, exp.sort_values(keys).reset_index(drop=True), check_dtype=False)


def test_by_pt(case):
    kind, res = case
    keys = [BY, "AEBODSYS", "AEDECOD"]
    same(res["by_pt"], ref(f"{kind}_by_pt.csv", keys + ["subjects", "events"]), keys)


def test_subjects(case):
    kind, res = case
    keys = [BY, "USUBJID"]
    same(res["subjects"], ref(f"{kind}_subjects.csv", keys + ["events", "first_day"]), keys)


def test_summary(case):
    kind, res = case
    cols = ["subjects", "events", "first_day_mean", "first_day_median", "first_day_min", "first_day_max"]
    exp = ref(f"{kind}_onset.csv", [BY] + cols)
    got = res["summary"]
    assert got[BY].tolist() == exp[BY].tolist()
    np.testing.assert_allclose(got[cols].to_numpy(dtype=float), exp[cols].to_numpy(dtype=float), rtol=1e-9)
    # 목록의 행 수는 건수 합계와 같다
    assert len(res["listing"]) == got["events"].sum()
