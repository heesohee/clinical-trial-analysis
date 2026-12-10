"""ctanalysis 웹 앱.

탭은 임상시험 결과보고서(ICH E3)의 보고 순서를 따른 분석 영역이다. 탭 안에서 도구를 고르면
안내 → 1 입력 → 2 설정 → 3 결과 순서로 나온다.

실행: python3 -m streamlit run web/app.py

도구를 추가하려면 화면을 그리는 함수를 만들고 맨 아래 AREAS 에 등록한다.
계산은 모두 src/ctanalysis 의 함수를 부른다. 공통 화면 요소는 web/ui.py 에 있다.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd
import plotly.express as px
import streamlit as st

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "web"))

import ui  # noqa: E402
from ctanalysis.ae_risk import ae_risk_report  # noqa: E402
from ctanalysis.demographics import demographics_distribution  # noqa: E402
from ctanalysis.disposition import disposition_summary  # noqa: E402
from ctanalysis.exposure import exposure_summary  # noqa: E402
from ctanalysis.findings import findings_summary, shift_matrix  # noqa: E402
from ctanalysis.hys_law import QUADRANTS, hys_law_screening  # noqa: E402
from ctanalysis.pk import pk_analysis  # noqa: E402
from ctanalysis.serious_ae import serious_ae_report  # noqa: E402
from ctanalysis.survival import survival_analysis  # noqa: E402
from ctanalysis.teae import teae_summary  # noqa: E402
from ctanalysis.tumor import RESPONSES, tumor_response  # noqa: E402

PLOT = dict(template="plotly_white", color_discrete_sequence=ui.COLORS)


# ---------- 도구 화면 ----------

def tool_demographics() -> None:
    ui.step(1, "입력", "분석할 파일을 올립니다")
    adsl = ui.input_file("dm", "adsl", ["USUBJID", "TRT01P", "AGE", "SEX"])
    if adsl is None:
        return

    ui.step(2, "설정", "비교할 군과 변수를 고릅니다")
    c1, c2 = st.columns(2)
    by = ui.by_selector(adsl, c1, "dm_by")
    levels = sorted(adsl[by].dropna().unique().tolist())
    keep = c2.multiselect("포함할 군", levels, default=[x for x in levels if x != "Screen Failure"], key="dm_keep",
                          help="투여받지 않은 군(Screen Failure)은 보통 뺍니다.")
    numeric = [c for c in adsl.select_dtypes("number").columns if adsl[c].nunique() > 10]
    categorical = [c for c in ui.group_columns(adsl) if c != by]
    c3, c4 = st.columns(2)
    cont = c3.multiselect("연속형 변수 (숫자)", numeric, default=[c for c in ["AGE"] if c in numeric], key="dm_cont",
                          help="나이, 체중처럼 숫자로 잰 값")
    cat = c4.multiselect("범주형 변수 (분류)", categorical, key="dm_cat",
                         default=[c for c in ["SEX", "RACE", "AGEGR1"] if c in categorical],
                         help="성별, 인종처럼 몇 가지 값 중 하나인 것")

    ui.step(3, "결과", "설정을 바꾸면 바로 다시 계산됩니다")
    if len(keep) < 2:
        st.warning("군을 2개 이상 고르세요.")
        return
    if not cont and not cat:
        st.warning("변수를 1개 이상 고르세요.")
        return
    res = demographics_distribution(adsl[adsl[by].isin(keep)], by=by, continuous=cont, categorical=cat)
    for v, r in res["continuous"].items():
        ui.out_title(f"{v} — 군별 요약 통계")
        ui.show(r["summary"], f"demographics_{v}_summary.csv")
        ui.out_title(f"{v} — 군 사이 평균 차이 검정 (분산분석)")
        ui.show(r["anova"], f"demographics_{v}_anova.csv")
        p = r["anova"]["p_value"].iloc[0]
        ui.reading([
            "요약 통계에서 군별 평균과 중앙값이 비슷한지 먼저 봅니다.",
            f"분산분석 첫 행의 p값이 {p:.3f}입니다. "
            + ("0.05보다 작아서 군 사이 평균이 다르다고 볼 수 있습니다." if p < 0.05
               else "0.05보다 커서 군 사이 평균 차이가 뚜렷하지 않습니다 (군이 고르게 나뉜 것)."),
        ])
    for v, r in res["categorical"].items():
        ui.out_title(f"{v} — 군별 빈도")
        ui.show(r["counts"], f"demographics_{v}_counts.csv")
        t = r["tests"]
        ui.out_title(f"{v} — 군 사이 분포 차이 검정 (카이제곱)")
        ui.show(
            pd.DataFrame({"검정": ["가능도비", "Pearson"], "카이제곱": [t["lr_chi2"], t["pearson_chi2"]],
                          "자유도": [t["df"], t["df"]], "p값": [t["lr_p"], t["pearson_p"]]}),
            f"demographics_{v}_tests.csv",
        )
        p = t["pearson_p"]
        ui.reading([
            "빈도 표의 비율(%)이 군끼리 비슷한지 봅니다.",
            f"Pearson 검정의 p값이 {p:.3f}입니다. "
            + ("0.05보다 작아서 군 사이 분포가 다르다고 볼 수 있습니다." if p < 0.05
               else "0.05보다 커서 군 사이 분포 차이가 뚜렷하지 않습니다."),
            "대상자 수가 5명 미만인 칸이 많으면 카이제곱 검정은 부정확할 수 있습니다.",
        ])
    ui.doc("demographics")


def tool_disposition() -> None:
    ui.step(1, "입력", "분석할 파일을 올립니다")
    adsl = ui.input_file("dsp", "adsl", ["USUBJID", "TRT01P"])
    ds = ui.input_file("dsp", "ds", ["USUBJID", "DSCAT", "DSDECOD"])
    if adsl is None or ds is None:
        return

    ui.step(2, "설정", "비교할 군과 '완료'로 볼 값을 고릅니다")
    c1, c2, c3 = st.columns(3)
    by = ui.by_selector(adsl, c1, "dsp_by")
    levels = sorted(adsl[by].dropna().unique().tolist())
    keep = c2.multiselect("포함할 군", levels, default=[x for x in levels if x != "Screen Failure"], key="dsp_keep",
                          help="투여받지 않은 군(Screen Failure)은 보통 뺍니다.")
    terms = sorted(ds.loc[ds["DSCAT"] == "DISPOSITION EVENT", "DSDECOD"].dropna().unique().tolist())
    if not terms or not keep:
        st.warning("DSCAT이 DISPOSITION EVENT인 기록과, 포함할 군이 1개 이상 있어야 합니다.")
        return
    completed = c3.selectbox("'완료'를 뜻하는 값", terms, index=ui.pick(terms, "COMPLETED"), key="dsp_done",
                             help="이 값은 완료로, 나머지는 모두 중단으로 셉니다.")

    ui.step(3, "결과", "설정을 바꾸면 바로 다시 계산됩니다")
    res = disposition_summary(ds, adsl[adsl[by].isin(keep)], by=by, completed=completed)
    ui.out_title("완료와 중단")
    fig = px.bar(res["overall"], x="percent", y=by, color="status", orientation="h", text="subjects",
                 labels={"percent": "비율 (%)", by: "", "status": ""},
                 color_discrete_map={"완료": "#29b09d", "중단": "#ff4b4b"}, template="plotly_white")
    fig.update_layout(height=110 + 60 * len(keep), margin=dict(t=10, b=10))
    st.plotly_chart(fig, width="stretch")
    ui.show(res["overall"], "disposition_overall.csv")
    ui.out_title("종료 상태·중단 사유별 대상자 수")
    ui.show(res["by_term"], "disposition_by_term.csv")
    ui.reading([
        "비율(%)은 그 군의 전체 대상자 수로 나눈 값입니다. 막대 안의 숫자는 대상자 수입니다.",
        "중단 비율이 한 군에서 뚜렷이 높으면, 사유별 표에서 어떤 사유가 많은지 봅니다.",
        "이상반응(ADVERSE EVENT)으로 인한 중단이 시험군에 많으면 내약성 문제를 의심합니다.",
    ])
    ui.doc("disposition")


def tool_exposure() -> None:
    ui.step(1, "입력", "분석할 파일을 올립니다")
    adsl = ui.input_file("exp", "adsl", ["USUBJID", "TRT01P", "SAFFL"])
    ex = ui.input_file("exp", "ex", ["USUBJID", "EXDOSE", "EXSTDY", "EXENDY"])
    if adsl is None or ex is None:
        return

    ui.step(2, "설정", "비교할 군과 기간 기준을 고릅니다")
    c1, c2 = st.columns(2)
    by = ui.by_selector(adsl, c1, "exp_by")
    cutoffs = c2.multiselect("투여 기간 기준 (일 이상)", [1, 3, 7, 14, 21, 28, 56, 84], default=[1, 7, 14], key="exp_cut",
                             help="각 기준 일수 이상 투여받은 대상자가 몇 명인지 셉니다.")
    st.caption("투여 기간 = 마지막 투여일 − 첫 투여일 + 1 (중간에 쉰 날 포함) · 평균 용량 = 투여 기록의 용량 평균")

    ui.step(3, "결과", "설정을 바꾸면 바로 다시 계산됩니다")
    res = exposure_summary(ex, adsl, by=by, cutoffs=tuple(sorted(cutoffs)))
    ui.out_title("군별 투여 기간과 용량")
    ui.show(res["by_arm"], "exposure_by_arm.csv")
    fig = px.box(res["subjects"], x="duration", y=by, color=by, points="all",
                 labels={"duration": "투여 기간 (일)", by: ""}, **PLOT)
    fig.update_layout(height=130 + 80 * res["subjects"][by].nunique(), margin=dict(t=10, b=10), showlegend=False)
    st.plotly_chart(fig, width="stretch")
    ui.reading([
        "점 하나가 대상자 1명입니다. 상자는 가운데 50%의 범위, 상자 안의 선은 중앙값입니다.",
        "두 군의 투여 기간이 비슷해야 이상반응 발생률을 그대로 비교할 수 있습니다. "
        "한 군이 훨씬 짧으면 이상반응이 적게 관찰된 것일 수 있습니다.",
    ])
    if cutoffs:
        ui.out_title("기준 일수 이상 투여받은 대상자")
        ui.show(res["categories"], "exposure_categories.csv")
    with st.expander("대상자별 투여 기간과 용량 보기"):
        ui.show(res["subjects"], "exposure_subjects.csv")
    ui.doc("exposure")


AE_COLUMNS = ["USUBJID", "AEDECOD", "AEBODSYS", "AESEV", "AESER", "AEREL", "AEACN", "AEOUT", "AESTDY"]
OVERVIEW_NAMES = {
    "any": "TEAE 1건 이상", "serious": "중대한 TEAE", "severe": "중증 TEAE",
    "related": "약물 관련 TEAE", "withdrawn": "투여 중단으로 이어진 TEAE", "fatal": "사망으로 이어진 TEAE",
}


def tool_teae() -> None:
    ui.step(1, "입력", "분석할 파일을 올립니다")
    adsl = ui.input_file("teae", "adsl", ["USUBJID", "TRT01P", "SAFFL"])
    adae = ui.input_file("teae", "adae", AE_COLUMNS)
    if adsl is None or adae is None:
        return

    ui.step(2, "설정", "비교할 군과 볼 표를 고릅니다")
    c1, c2 = st.columns(2)
    by = ui.by_selector(adsl, c1, "teae_by")
    names = ["개요", "기관계 분류(SOC)별", "SOC × 이상반응명(PT)별"]
    tables = c2.multiselect("출력할 표", names, default=names, key="teae_tables")
    st.caption("TEAE로 세는 기준: 안전성 분석 집단(SAFFL = Y)에서, 첫 투여일 이후(AESTDY ≥ 1)에 시작한 이상반응")

    ui.step(3, "결과", "설정을 바꾸면 바로 다시 계산됩니다")
    res = teae_summary(adae, adsl, by=by)
    ui.out_title("분석 집단 대상자 수")
    ui.show(res["denominators"].reset_index(), "teae_denominators.csv")
    ui.reading(["아래 표의 비율(%)은 모두 이 대상자 수로 나눈 값입니다."])
    if "개요" in tables:
        ui.out_title("개요 — 어떤 종류의 TEAE를 몇 명이 겪었나")
        ui.show(res["overview"].assign(category=lambda d: d["category"].map(OVERVIEW_NAMES)), "teae_overview.csv")
        ui.reading([
            "대상자 수는 사람 수, 건수는 발생 횟수입니다. 한 사람이 여러 번 겪으면 건수만 늘어납니다.",
            "같은 구분에서 두 군의 비율(%)을 비교합니다. 차이가 우연인지는 'AE 위험 리포트'에서 검정합니다.",
        ])
    if names[1] in tables:
        ui.out_title("기관계 분류(SOC)별 — 어느 신체 기관에서 많이 생겼나")
        ui.show(res["by_soc"], "teae_by_soc.csv")
    if names[2] in tables:
        ui.out_title("SOC × 이상반응명(PT)별 — 구체적으로 어떤 이상반응인가")
        ui.show(res["by_soc_pt"], "teae_by_soc_pt.csv")
        ui.reading(["열 제목을 누르면 정렬됩니다. 비율(%)로 정렬하면 흔한 이상반응이 위로 옵니다."])
    ui.doc("teae")


def tool_ae_risk() -> None:
    ui.step(1, "입력", "분석할 파일을 올립니다")
    adsl = ui.input_file("risk", "adsl", ["USUBJID", "TRT01P", "SAFFL"])
    adae = ui.input_file("risk", "adae", ["USUBJID", "AEDECOD", "AEBODSYS", "AESTDY"])
    if adsl is None or adae is None:
        return

    ui.step(2, "설정", "시험군과 대조군, 비교 방법을 고릅니다")
    c1, c2, c3 = st.columns(3)
    by = ui.by_selector(adsl, c1, "risk_by")
    levels = sorted(adsl.loc[adsl["SAFFL"] == "Y", by].dropna().unique().tolist())
    if len(levels) < 2:
        st.warning("안전성 분석 집단에 군이 2개 이상 있어야 합니다.")
        return
    control = c3.selectbox("대조군", levels, index=ui.pick(levels, "Placebo"), key="risk_ctl",
                           help="비교의 기준이 되는 군 (위약, 표준 치료 등)")
    treatment = c2.selectbox("시험군", [x for x in levels if x != control], key="risk_trt")
    c4, c5, c6 = st.columns(3)
    term = c4.selectbox("이상반응을 묶는 단위", ["AEDECOD", "AEBODSYS"], key="risk_term",
                        format_func={"AEDECOD": "이상반응명 (PT)", "AEBODSYS": "기관계 분류 (SOC)"}.get)
    level = c5.selectbox("신뢰수준", [0.90, 0.95, 0.99], index=1, format_func=lambda x: f"{x:.0%}", key="risk_conf",
                         help="신뢰구간의 폭을 정합니다. 보통 95%를 씁니다.")
    min_n = c6.number_input("최소 발생 대상자 수 (두 군 합계)", min_value=1, value=1, key="risk_min",
                            help="아주 드문 이상반응을 표에서 빼려면 값을 올립니다.")

    ui.step(3, "결과", "설정을 바꾸면 바로 다시 계산됩니다")
    res = ae_risk_report(adae, adsl, treatment=treatment, control=control, by=by, term=term, alpha=1 - level)
    res = res[res["n_trt"] + res["n_ctl"] >= min_n].sort_values("fisher_p")
    m1, m2, m3 = st.columns(3)
    m1.metric("비교한 이상반응 수", len(res))
    m2.metric("p값 < 0.05", int((res["fisher_p"] < 0.05).sum()))
    m3.metric("보정 p값 < 0.05", int((res["fisher_fdr_p"] < 0.05).sum()))

    ui.out_title(f"위험 비교 — {treatment} 대 {control}")
    plot = res[res["rr_lo"].notna()].head(15).iloc[::-1]
    if not plot.empty:
        fig = px.scatter(plot, x="rr", y=term, log_x=True, error_x=plot["rr_hi"] - plot["rr"],
                         error_x_minus=plot["rr"] - plot["rr_lo"],
                         labels={"rr": f"상대위험 (1보다 크면 {treatment}에서 더 많이 발생)", term: ""}, **PLOT)
        fig.add_vline(x=1, line_dash="dash", line_color="#64748b")
        fig.update_layout(height=120 + 28 * len(plot), margin=dict(t=10, b=10))
        st.plotly_chart(fig, width="stretch")
        st.caption("p값이 작은 순으로 15개. 점은 상대위험, 가로선은 신뢰구간입니다. 가로선이 점선(1)에 걸치지 않으면 차이가 유의합니다.")
    ui.show(res, "ae_risk_report.csv")
    ui.reading([
        f"<b>상대위험</b>이 2면 {treatment}에서 2배 많이 생긴 것이고, 0.5면 절반입니다.",
        "<b>위험차</b>는 두 군 비율의 차이입니다. 0.10이면 100명당 10명 더 생긴 것입니다.",
        "<b>p값</b>이 0.05보다 작으면 차이가 우연이 아닐 가능성이 높습니다. 이상반응을 여러 개 한꺼번에 검정하므로 "
        "<b>보정 p값</b>을 함께 봅니다.",
        "한쪽 군에서 0명이면 상대위험과 오즈비의 신뢰구간은 비어 있습니다.",
    ])
    ui.doc("ae_risk")


def tool_findings() -> None:
    ui.step(1, "입력", "분석할 파일을 올립니다")
    prefix = st.radio("어떤 측정값인가요", ["LB", "VS"], horizontal=True, key="fd_domain",
                      format_func={"LB": "검사 (LB) — 혈액·소변 검사 수치", "VS": "활력징후 (VS) — 혈압, 맥박 등"}.get)
    adsl = ui.input_file("fd", "adsl", ["USUBJID", "TRT01P", "SAFFL"])
    required = ["USUBJID", "TESTCD", "STRESN", "BLFL", "VISITNUM"] + (["STNRLO", "STNRHI"] if prefix == "LB" else [])
    data = ui.input_file(f"fd_{prefix}", prefix.lower(), required, prefix=prefix)
    if adsl is None or data is None:
        return

    ui.step(2, "설정", "볼 검사와 방문을 고릅니다")
    c1, c2, c3 = st.columns(3)
    by = ui.by_selector(adsl, c1, "fd_by")
    res = findings_summary(data, adsl, prefix=prefix, by=by)
    tests = sorted(res["change"]["TESTCD"].unique().tolist())
    test = c2.selectbox("검사", tests, key=f"fd_test_{prefix}")
    shift_all = res.get("shift")
    visit = None
    if shift_all is not None:
        visits = sorted(shift_all.loc[shift_all["TESTCD"] == test, "VISITNUM"].unique().tolist())
        visit = c3.selectbox("Shift 표에서 볼 방문", visits, key=f"fd_visit_{prefix}_{test}")
    st.caption("기저치 = 기저치 표시(BLFL = Y)가 된 기록의 평균 · 방문값 = 같은 방문 기록의 평균 · 변화량 = 방문값 − 기저치")

    ui.step(3, "결과", "설정을 바꾸면 바로 다시 계산됩니다")
    ui.out_title(f"{test} — 기저치 대비 변화량")
    chg = res["change"][res["change"]["TESTCD"] == test]
    fig = px.line(chg, x="VISITNUM", y="chg_mean", color=by, error_y="chg_sem", markers=True,
                  labels={"VISITNUM": "방문", "chg_mean": "변화량 평균 (± 표준오차)", by: "투여군"}, **PLOT)
    fig.add_hline(y=0, line_dash="dash", line_color="#64748b")
    fig.update_layout(height=340, margin=dict(t=10, b=10))
    st.plotly_chart(fig, width="stretch")
    ui.show(chg, f"findings_{prefix}_{test}_change.csv")
    ui.reading([
        "<b>변화량 평균</b>이 0보다 크면 투여 전보다 올라간 것, 작으면 내려간 것입니다. 그림의 점선이 0입니다.",
        "두 군의 선이 벌어지면 시험약의 영향일 수 있습니다. 세로 막대(표준오차)가 겹치면 차이가 뚜렷하지 않은 것입니다.",
        "방문이 뒤로 갈수록 '값이 있는 수'가 줄어듭니다. 남은 대상자만의 평균이라는 점에 주의합니다.",
    ])

    ui.out_title(f"{test} — Shift 표 (정상범위 기준 이동)")
    if shift_all is None:
        st.info("활력징후 파일에는 정상범위 열(STNRLO, STNRHI)이 없어 Shift 표를 만들 수 없습니다.")
    else:
        shift = shift_all[shift_all["TESTCD"] == test]
        levels = sorted(shift[by].unique().tolist())
        for col, level in zip(st.columns(len(levels)), levels):
            col.markdown(f"**{level}**")
            col.dataframe(shift_matrix(shift, level, test, visit, by=by))
        ui.reading([
            "행은 투여 전(기저치), 열은 선택한 방문 때의 범주입니다. 값은 대상자 수입니다.",
            "LOW = 정상범위 아래, NORMAL = 정상, HIGH = 정상범위 위.",
            "대각선(LOW→LOW, NORMAL→NORMAL, HIGH→HIGH)은 그대로인 사람입니다. "
            "NORMAL 행의 LOW나 HIGH 칸이 정상이었다가 비정상이 된 사람입니다.",
        ])
        with st.expander("모든 방문을 긴 표로 보기"):
            ui.show(shift, f"findings_{prefix}_{test}_shift.csv")
    ui.doc("findings")


def tool_serious_ae() -> None:
    ui.step(1, "입력", "분석할 파일을 올립니다")
    adsl = ui.input_file("sae", "adsl", ["USUBJID", "TRT01P", "SAFFL"])
    adae = ui.input_file("sae", "adae", AE_COLUMNS)
    if adsl is None or adae is None:
        return

    ui.step(2, "설정", "볼 이상반응의 종류를 고릅니다")
    c1, c2 = st.columns(2)
    by = ui.by_selector(adsl, c1, "sae_by")
    kinds = {"serious": "중대한 이상반응 (AESER = Y)", "fatal": "사망으로 이어진 이상반응 (AEOUT = FATAL)"}
    kind = c2.radio("종류", list(kinds), format_func=kinds.get, key="sae_kind")
    st.caption("투여 시작 후(AESTDY ≥ 1) 안전성 분석 집단에서 발생한 것만 셉니다.")

    ui.step(3, "결과", "설정을 바꾸면 바로 다시 계산됩니다")
    res = serious_ae_report(adae, adsl, kind=kind, by=by)
    ui.out_title("군별 요약")
    ui.show(res["summary"], f"{kind}_ae_summary.csv")
    if res["listing"].empty:
        st.success("해당하는 이상반응이 없습니다.")
        ui.doc("serious_ae")
        return
    ui.reading([
        "<b>대상자 수</b>(둘째 열)는 그 군의 전체 인원, 그다음 대상자 수와 비율은 해당 이상반응을 겪은 사람입니다.",
        "<b>첫 발생일</b>은 대상자마다 가장 먼저 생긴 날(첫 투여일 = 1)을 군별로 요약한 것입니다. "
        "투여 초기에 몰려 있는지 봅니다.",
    ])

    ui.out_title("대상자별 첫 발생일")
    fig = px.strip(res["subjects"], x="first_day", y=by, color=by, hover_data=["USUBJID", "events"],
                   labels={"first_day": "첫 발생일 (시험일)", by: "", "events": "건수"}, **PLOT)
    fig.update_layout(height=130 + 70 * res["subjects"][by].nunique(), margin=dict(t=10, b=10), showlegend=False)
    st.plotly_chart(fig, width="stretch")

    ui.out_title("이상반응명별 대상자 수")
    ui.show(res["by_pt"].sort_values("subjects", ascending=False), f"{kind}_ae_by_pt.csv")

    ui.out_title("목록 — 한 행이 이상반응 1건")
    ui.show(res["listing"], f"{kind}_ae_listing.csv")
    ui.reading([
        "보고서에는 중대한 이상반응과 사망을 한 건씩 나열해야 합니다. 이 목록이 그 바탕입니다.",
        "같은 대상자가 여러 행에 나올 수 있습니다. 약물 관련성과 시험약 조치를 함께 봅니다.",
    ])
    ui.doc("serious_ae")


def tool_survival() -> None:
    ui.step(1, "입력", "분석할 파일을 올립니다")
    adtte = ui.input_file("surv", "adtte", ["USUBJID", "TRTP", "AVAL", "CNSR"])
    if adtte is None:
        return

    ui.step(2, "설정", "비교할 군과 대조군을 고릅니다")
    data = adtte
    if "PARAMCD" in adtte.columns and adtte["PARAMCD"].nunique() > 1:
        params = sorted(adtte["PARAMCD"].dropna().unique().tolist())
        param = st.selectbox("평가변수", params, key="surv_param", help="한 파일에 평가변수가 여러 개면 하나를 고릅니다.")
        data = adtte[adtte["PARAMCD"] == param]
    c1, c2, c3 = st.columns(3)
    groups = [c for c in ui.group_columns(data) if c not in ("CNSR", "PARAMCD", "PARAM")]
    if not groups:
        st.warning("군을 나타내는 열(값이 2~10종인 열)이 없습니다.")
        return
    by = c1.selectbox("투여군 열", groups, index=ui.pick(groups, "TRTP"), key="surv_by")
    levels = sorted(data[by].dropna().unique().tolist())
    control = c2.selectbox("대조군", levels, index=ui.pick(levels, "Placebo"), key="surv_ctl",
                           help="위험비(HR)를 계산할 때 기준이 되는 군")
    level = c3.selectbox("신뢰수준", [0.90, 0.95, 0.99], index=1, format_func=lambda x: f"{x:.0%}", key="surv_conf")
    st.caption("CNSR = 0 인 행을 사건 발생으로, 그 외는 중도절단(사건 없이 관찰 종료)으로 봅니다.")

    ui.step(3, "결과", "설정을 바꾸면 바로 다시 계산됩니다")
    res = survival_analysis(data, by=by, control=control, alpha=1 - level)
    curves = res["curves"]
    start = pd.DataFrame({by: levels, "time": 0.0, "survival": 1.0})
    ui.out_title("Kaplan-Meier 생존곡선")
    fig = px.line(pd.concat([start, curves[[by, "time", "survival"]]]).sort_values([by, "time"]),
                  x="time", y="survival", color=by, line_shape="hv",
                  labels={"time": "시간", "survival": "사건을 겪지 않은 비율", by: "투여군"}, **PLOT)
    fig.add_hline(y=0.5, line_dash="dot", line_color="#7a7d8c")
    fig.update_layout(height=420, margin=dict(t=10, b=10), yaxis_range=[0, 1.02])
    st.plotly_chart(fig, width="stretch")
    ui.reading([
        "곡선은 시간이 지나면서 사건(사망, 진행 등)을 겪지 않고 남아 있는 대상자의 비율입니다. "
        "사건이 생길 때마다 계단처럼 내려갑니다.",
        "곡선이 위에 있는 군이 더 좋은 것입니다. 점선(0.5)과 만나는 시점이 중앙 생존시간입니다.",
    ])

    ui.out_title("군별 요약")
    ui.show(res["summary"].drop(columns=["q25", "q75"]).rename(columns={"events": "event_count"}), "survival_summary.csv")
    ui.reading([
        "<b>중앙값</b>은 대상자의 절반이 사건을 겪은 시점입니다. 사건이 절반에 못 미치면 비어 있습니다.",
        "<b>평균</b>은 마지막 사건 시점까지만 계산한 값이라 실제보다 작게 나올 수 있습니다. 보통 중앙값을 봅니다.",
    ])

    if "tests" in res:
        ui.out_title("군 사이 비교")
        ui.show(res["tests"], "survival_tests.csv")
        hr = res["cox"]["hazard_ratios"]
        ui.show(hr, "survival_hazard_ratios.csv")
        first = hr.iloc[0]
        change = (1 - first["hr"]) * 100
        ui.reading([
            f"<b>위험비(HR)</b>는 {first['group']}의 사건 위험이 {control}의 몇 배인지입니다. "
            f"{first['hr']:.2f}이므로 위험이 {abs(change):.0f}% {'낮습니다' if change > 0 else '높습니다'}.",
            "위험비의 신뢰구간이 1을 포함하지 않으면 차이가 유의합니다.",
            "검정의 p값이 0.05보다 작으면 두 군의 생존곡선이 다르다고 봅니다.",
            "위험비는 두 군의 위험 비율이 시간에 따라 일정하다고 가정합니다. 곡선이 교차하면 해석에 주의합니다.",
        ])
    with st.expander("시점별 생존율 표 보기"):
        ui.show(curves.rename(columns={"events": "event_count"}), "survival_curves.csv")
    ui.doc("survival")


PK_NAMES = {"cmax": "Cmax (최고 농도)", "tmax": "Tmax (최고 농도 도달 시간)", "auc_last": "AUClast (노출량)",
            "auc_inf": "AUCinf (외삽 노출량)", "half_life": "반감기", "cl_f": "CL/F (청소율)", "vz_f": "Vz/F (분포용적)"}


def tool_pk() -> None:
    ui.step(1, "입력", "분석할 파일을 올립니다")
    pc = ui.input_file("pk", "pc", ["USUBJID", "PCTPTNUM", "PCSTRESN"])
    adsl = ui.input_file("pk", "adsl", ["USUBJID", "TRT01P"])
    if pc is None or adsl is None:
        return
    st.caption("대상자 표는 군을 나누고 용량을 가져오는 데 씁니다. 혈중 농도 표에 있는 대상자만 분석합니다.")

    ui.step(2, "설정", "군, 용량, 반감기 계산 방법을 정합니다")
    data = pc
    if "PCTESTCD" in pc.columns and pc["PCTESTCD"].nunique() > 1:
        tests = sorted(pc["PCTESTCD"].dropna().unique().tolist())
        data = pc[pc["PCTESTCD"] == st.selectbox("측정 물질", tests, key="pk_test")]
    c1, c2, c3 = st.columns(3)
    measured = adsl[adsl["USUBJID"].isin(data["USUBJID"])]
    if measured.empty:
        st.error("혈중 농도 표의 대상자 번호(USUBJID)가 대상자 표에 없습니다.")
        return
    groups = [c for c in measured.columns if 1 <= measured[c].nunique() <= 10 and c != "USUBJID"]
    by = c1.selectbox("군을 나누는 열", groups, index=ui.pick(groups, "TRT01P"), key="pk_by",
                      help="용량군이나 투여군. 군이 하나뿐이어도 됩니다.")
    numeric = [c for c in measured.select_dtypes("number").columns if "DOSE" in c.upper()]
    source = c2.selectbox("용량", ["직접 입력"] + numeric, key="pk_dose_src",
                          help="청소율(CL/F)과 분포용적(Vz/F)을 계산할 때 씁니다. 대상자 표에 용량 열이 있으면 고를 수 있습니다.")
    dose = source if source != "직접 입력" else c2.number_input("용량 값 (0이면 계산 안 함)", min_value=0.0, value=100.0, key="pk_dose")
    n_terminal = c3.number_input("반감기 계산에 쓸 마지막 시점 수", min_value=2, max_value=8, value=3, key="pk_tail",
                                 help="농도가 직선으로 줄어드는 마지막 구간의 시점 수. 보통 3~4개를 씁니다.")

    ui.step(3, "결과", "설정을 바꾸면 바로 다시 계산됩니다")
    res = pk_analysis(data, adsl, by=by, dose=dose if dose else None, n_terminal=int(n_terminal))
    params = res["parameters"]

    ui.out_title("시간에 따른 평균 농도")
    log_y = st.toggle("세로축을 로그 눈금으로", key="pk_log", help="로그 눈금에서 마지막 구간이 직선이면 반감기 추정이 타당합니다.")
    profile = res["profile"][res["profile"]["mean"] > 0] if log_y else res["profile"]
    fig = px.line(profile, x="PCTPTNUM", y="mean", color=by, error_y=None if log_y else "std", markers=True,
                  log_y=log_y, labels={"PCTPTNUM": "투여 후 시간", "mean": "평균 농도" + ("" if log_y else " (± 표준편차)"), by: "군"}, **PLOT)
    fig.update_layout(height=400, margin=dict(t=10, b=10))
    st.plotly_chart(fig, width="stretch")
    ui.reading([
        "농도가 올라가는 구간은 약이 흡수되는 시기, 내려가는 구간은 몸에서 없어지는 시기입니다.",
        "가장 높은 점이 Cmax(최고 농도), 그때의 시간이 Tmax입니다. 곡선 아래 넓이가 AUC(노출량)입니다.",
    ])

    ui.out_title("군별 약동학 지표 요약")
    ui.show(res["summary"].assign(parameter=lambda d: d["parameter"].map(PK_NAMES)), "pk_summary.csv")
    ui.reading([
        "<b>Cmax</b>와 <b>AUC</b>는 몸이 약에 얼마나 노출됐는지를 나타냅니다. 용량을 올렸을 때 비례해서 커지는지 봅니다.",
        "<b>반감기</b>는 농도가 절반으로 줄어드는 시간입니다. 투여 간격을 정하는 근거가 됩니다.",
        "<b>변동계수</b>가 크면 대상자마다 차이가 큰 것입니다. 약동학 지표는 보통 기하평균으로 요약합니다.",
    ])

    ui.out_title("대상자별 지표")
    ui.show(params, "pk_parameters.csv")
    poor = int((params["r2"] < 0.8).sum())
    far = int((params["auc_extrap_pct"] > 20).sum())
    none = int(params["lambda_z"].isna().sum())
    ui.reading([
        f"R²가 0.8 미만인 대상자가 {poor}명입니다. 이 대상자들은 마지막 구간이 직선에서 벗어나 반감기 추정이 불안정합니다.",
        f"외삽 비율이 20%를 넘는 대상자가 {far}명입니다. 이 경우 AUCinf보다 AUClast를 보는 편이 안전합니다.",
        f"마지막 구간에서 농도가 줄지 않아 반감기를 구하지 못한 대상자가 {none}명입니다.",
    ])
    ui.doc("pk")


RESPONSE_COLORS = {"CR": "#0f9d58", "PR": "#29b09d", "SD": "#f4b400", "PD": "#ff4b4b", "NE": "#9aa0ab"}


def tool_tumor() -> None:
    ui.step(1, "입력", "분석할 파일을 올립니다")
    adsl = ui.input_file("tum", "adsl", ["USUBJID", "TRT01P"])
    tr = ui.input_file("tum", "tr", ["USUBJID", "TRSTRESN", "TRBLFL", "VISITNUM"])
    if adsl is None or tr is None:
        return
    st.caption("종양 크기 표에 새 병변 열(NEWLFL)이 있으면 진행 판정에 함께 씁니다. 종양 크기 표에 있는 대상자만 분석합니다.")

    ui.step(2, "설정", "군과 판정 기준을 정합니다 (기본값이 RECIST 1.1 기준입니다)")
    c1, c2, c3, c4, c5 = st.columns(5)
    measured = adsl[adsl["USUBJID"].isin(tr["USUBJID"])]
    if measured.empty:
        st.error("종양 크기 표의 대상자 번호(USUBJID)가 대상자 표에 없습니다.")
        return
    by = ui.by_selector(measured, c1, "tum_by")
    levels = sorted(measured[by].dropna().unique().tolist())
    control = c2.selectbox("대조군", levels, index=ui.pick(levels, "Placebo"), key="tum_ctl")
    pr_cut = c3.number_input("부분 반응 기준 (% 감소)", min_value=1.0, value=30.0, step=5.0, key="tum_pr",
                             help="기저치보다 이 비율 이상 줄면 부분 반응(PR)")
    pd_cut = c4.number_input("진행 기준 (% 증가)", min_value=1.0, value=20.0, step=5.0, key="tum_pd",
                             help="이전 최솟값보다 이 비율 이상 늘면 진행(PD)")
    pd_abs = c5.number_input("진행의 최소 증가 (mm)", min_value=0.0, value=5.0, step=1.0, key="tum_abs",
                             help="비율 기준과 함께, 절대 크기로도 이만큼 늘어야 진행으로 봅니다")

    ui.step(3, "결과", "설정을 바꾸면 바로 다시 계산됩니다")
    res = tumor_response(tr, measured, by=by, control=control, pr_cut=pr_cut, pd_cut=pd_cut, pd_abs=pd_abs)
    subjects = res["subjects"]

    ui.out_title("대상자별 최대 감소율 (Waterfall 그림)")
    wf = subjects.dropna(subset=["best_pchg"]).sort_values("best_pchg", ascending=False).reset_index(drop=True)
    wf["순서"] = range(1, len(wf) + 1)
    fig = px.bar(wf, x="순서", y="best_pchg", color="BOR", facet_col=by, hover_data=["USUBJID", "BASE"],
                 category_orders={"BOR": RESPONSES, by: levels}, color_discrete_map=RESPONSE_COLORS,
                 labels={"best_pchg": "기저치 대비 최대 변화율 (%)", "순서": "대상자 (변화율 순)", "BOR": "최고 반응"},
                 template="plotly_white")
    fig.add_hline(y=-pr_cut, line_dash="dash", line_color="#7a7d8c")
    fig.add_hline(y=pd_cut, line_dash="dash", line_color="#7a7d8c")
    fig.update_xaxes(matches=None)
    fig.update_layout(height=420, margin=dict(t=30, b=10), bargap=0.1)
    st.plotly_chart(fig, width="stretch")
    ui.reading([
        "막대 하나가 대상자 1명입니다. 아래로 내려간 막대는 종양이 줄어든 것, 위로 올라간 막대는 커진 것입니다.",
        f"아래 점선(−{pr_cut:.0f}%)보다 내려가면 부분 반응 기준을 넘은 것입니다. 색은 그 대상자의 최고 반응입니다.",
        "아래로 내려간 막대가 많은 군이 치료 효과가 좋은 것입니다.",
    ])

    ui.out_title("군별 반응률")
    ui.show(res["rates"], "tumor_rates.csv")
    if "comparison" in res:
        ui.show(res["comparison"], "tumor_orr_comparison.csv")
        c = res["comparison"].iloc[0]
        ui.reading([
            "<b>ORR(객관적 반응률)</b>은 종양이 뚜렷이 줄어든(CR + PR) 대상자의 비율입니다. "
            "<b>DCR(질병 조절률)</b>은 진행하지 않은(CR + PR + SD) 비율입니다.",
            f"{c['group']}의 ORR이 {control}보다 {abs(c['rd']) * 100:.1f}%p {'높습니다' if c['rd'] > 0 else '낮습니다'} "
            f"(p = {c['fisher_p']:.4f}). p값이 0.05보다 작으면 차이가 유의합니다.",
            "하한과 상한은 반응률의 신뢰구간입니다. 대상자 수가 적으면 구간이 넓어집니다.",
        ])

    ui.out_title("최고 반응 분포")
    ui.show(res["counts"], "tumor_best_response.csv")
    ui.reading([
        "CR 완전 반응(병변 소실) · PR 부분 반응 · SD 안정 · PD 진행 · NE 평가 불가(기저치 뒤 평가 없음).",
        "최고 반응은 첫 진행 전까지의 판정 중 가장 좋은 것입니다. 다음 방문에서의 확정은 요구하지 않습니다.",
    ])
    with st.expander("대상자별 최고 반응 보기"):
        ui.show(subjects, "tumor_subjects.csv")
    with st.expander("방문별 판정 보기"):
        ui.show(res["visits"], "tumor_visits.csv")
    ui.doc("tumor")


def tool_hys_law() -> None:
    ui.step(1, "입력", "분석할 파일을 올립니다")
    adsl = ui.input_file("hy", "adsl", ["USUBJID", "TRT01P", "SAFFL"])
    lb = ui.input_file("hy", "lb", ["USUBJID", "TESTCD", "STRESN", "STNRHI", "DY"], prefix="LB")
    if adsl is None or lb is None:
        return
    st.caption("검사 표의 검사 코드(LBTESTCD)에 ALT, AST, BILI가 있어야 합니다. ALP는 있으면 함께 씁니다.")

    ui.step(2, "설정", "판정 기준을 정합니다 (기본값이 널리 쓰는 기준입니다)")
    c1, c2, c3, c4 = st.columns(4)
    by = ui.by_selector(adsl, c1, "hy_by")
    at_cut = c2.number_input("ALT·AST 기준", min_value=1.0, value=3.0, step=0.5, key="hy_at",
                             help="정상 상한의 몇 배 이상이면 상승으로 볼지")
    bili_cut = c3.number_input("빌리루빈 기준", min_value=1.0, value=2.0, step=0.5, key="hy_bili",
                               help="정상 상한의 몇 배 이상이면 상승으로 볼지")
    alp_cut = c4.number_input("ALP 기준", min_value=1.0, value=2.0, step=0.5, key="hy_alp",
                              help="ALP가 이 배수 미만이어야 후보로 봅니다. ALP가 높으면 담즙 정체가 원인일 수 있습니다.")

    ui.step(3, "결과", "설정을 바꾸면 바로 다시 계산됩니다")
    res = hys_law_screening(lb, adsl, by=by, at_cut=at_cut, bili_cut=bili_cut, alp_cut=alp_cut)
    subjects = res["subjects"]
    if subjects.empty:
        st.warning("ALT 또는 AST와 BILI의 투여 후 기록이 모두 있는 대상자가 없습니다.")
        return
    m1, m2 = st.columns(2)
    m1.metric("분류한 대상자 수", len(subjects))
    m2.metric("Hy's Law 후보", f"{len(res['cases'])}명")

    ui.out_title("대상자별 최고값 (eDISH 그림)")
    fig = px.scatter(
        subjects, x="AT", y="BILI", color=by, symbol="QUADRANT", hover_data=["USUBJID", "ALT", "AST", "ALP"],
        log_x=True, log_y=True, category_orders={"QUADRANT": QUADRANTS},
        labels={"AT": "ALT·AST 최고값 (정상 상한의 배수)", "BILI": "빌리루빈 최고값 (정상 상한의 배수)",
                by: "투여군", "QUADRANT": "사분면"}, **PLOT)
    fig.add_vline(x=at_cut, line_dash="dash", line_color="#64748b")
    fig.add_hline(y=bili_cut, line_dash="dash", line_color="#64748b")
    fig.update_layout(height=440, margin=dict(t=10, b=10))
    st.plotly_chart(fig, width="stretch")
    ui.reading([
        "점 하나가 대상자 1명입니다. 오른쪽으로 갈수록 간 효소가, 위로 갈수록 빌리루빈이 많이 오른 것입니다.",
        "점선이 판정 기준입니다. <b>오른쪽 위</b> 칸이 Hy's Law 사분면으로, 약물성 간손상이 의심됩니다.",
        "오른쪽 아래(Temple's Corollary)는 간 효소만, 왼쪽 위(Hyperbilirubinemia)는 빌리루빈만 오른 경우입니다.",
    ])

    ui.out_title("군 × 사분면 대상자 수")
    ui.show(res["quadrants"], "hys_law_quadrants.csv")

    ui.out_title("Hy's Law 후보 목록")
    if res["cases"].empty:
        st.success("후보가 없습니다.")
    else:
        ui.show(res["cases"], "hys_law_cases.csv")
        ui.reading([
            "값은 투여 후 최고값이 정상 상한의 몇 배인지입니다.",
            "최고값은 검사마다 따로 구합니다. ALT·AST와 빌리루빈이 같은 시기에 올랐는지는 원자료에서 확인해야 합니다.",
        ])
    with st.expander("전체 대상자 보기"):
        ui.show(subjects, "hys_law_subjects.csv")
    ui.doc("hys_law")


# ---------- 분석 영역과 도구 목록 ----------
# 도구: name, run(화면 함수. 없으면 준비 중), purpose, questions, files

AREAS = [
    {
        "tab": "1 시험 대상자", "e3": "10.1, 11.2",
        "about": "누가 시험에 참여했고, 비교할 군들이 처음부터 비슷했는지 확인합니다.",
        "tools": [
            {"name": "대상자 흐름", "run": tool_disposition,
             "purpose": "등록한 대상자 중 몇 명이 시험을 마쳤고, 몇 명이 어떤 이유로 중단했는지 군별로 셉니다.",
             "questions": ["시험을 끝까지 마친 사람은 몇 %인가?", "중단 사유는 무엇이 많은가?"],
             "files": ["대상자 표 (ADSL)", "시험 종료 기록 (DS)"]},
            {"name": "인구통계 분포", "run": tool_demographics,
             "purpose": "나이, 성별 같은 기본 특성을 군별로 요약하고, 군 사이에 차이가 있는지 검정합니다. "
                        "보고서의 첫 번째 표(Table 1)에 해당합니다.",
             "questions": ["치료군과 대조군의 평균 나이가 비슷한가?", "성별이나 인종 비율이 한쪽으로 쏠리지 않았나?"],
             "files": ["대상자 표 (ADSL)"]},
        ],
    },
    {
        "tab": "2 노출", "e3": "12.1",
        "about": "대상자들이 시험약을 얼마나 오래, 얼마나 많이 투여받았는지 확인합니다.",
        "tools": [
            {"name": "투여 기간·용량 요약", "run": tool_exposure,
             "purpose": "군별 투여 기간과 누적 용량을 요약합니다. 이상반응 발생률을 해석할 때 바탕이 됩니다.",
             "questions": ["평균 투여 기간은 며칠인가?", "계획한 기간을 채운 사람은 몇 명인가?"],
             "files": ["대상자 표 (ADSL)", "투여 기록 (EX)"]},
        ],
    },
    {
        "tab": "3 이상반응", "e3": "12.2, 12.3",
        "about": "투여 후에 생긴 좋지 않은 증상(이상반응)이 얼마나 흔한지, 시험약 때문에 늘었는지 확인합니다.",
        "tools": [
            {"name": "TEAE 요약", "run": tool_teae,
             "purpose": "투여 시작 후 발생한 이상반응(TEAE)을 겪은 사람 수와 건수를 군별로 셉니다. "
                        "전체 개요와 신체 기관별, 이상반응별 표를 만듭니다.",
             "questions": ["이상반응을 1건 이상 겪은 사람은 몇 %인가?", "중대한 이상반응은 몇 명인가?",
                           "어느 신체 기관의 이상반응이 많은가?"],
             "files": ["대상자 표 (ADSL)", "이상반응 표 (ADAE)"]},
            {"name": "AE 위험 리포트", "run": tool_ae_risk,
             "purpose": "이상반응마다 시험군과 대조군의 발생률을 비교합니다. 몇 배 더 생기는지(상대위험)와 "
                        "그 차이가 우연인지(p값)를 계산합니다.",
             "questions": ["어떤 이상반응이 시험약에서 더 많이 생기나?", "그 차이가 통계적으로 유의한가?"],
             "files": ["대상자 표 (ADSL)", "이상반응 표 (ADAE)"]},
            {"name": "사망·중대한 이상반응", "run": tool_serious_ae,
             "purpose": "중대한 이상반응과 사망으로 이어진 이상반응의 목록을 만들고, 이상반응별 대상자 수와 첫 발생일을 군별로 요약합니다.",
             "questions": ["사망한 대상자는 누구이고 원인은 무엇인가?", "중대한 이상반응은 투여 며칠째에 생겼나?"],
             "files": ["대상자 표 (ADSL)", "이상반응 표 (ADAE)"]},
        ],
    },
    {
        "tab": "4 검사·활력징후", "e3": "12.4, 12.5",
        "about": "혈액 검사 수치나 혈압 같은 측정값이 투여 전에 비해 어떻게 변했는지 확인합니다.",
        "tools": [
            {"name": "변화량·Shift 표", "run": tool_findings,
             "purpose": "검사나 활력징후 값이 투여 전(기저치)보다 얼마나 변했는지 방문별로 요약합니다. "
                        "정상범위를 벗어난 사람 수(Shift 표)도 셉니다.",
             "questions": ["투여 2주 후 혈압이 평균 얼마나 내려갔나?", "정상이던 수치가 비정상이 된 사람은 몇 명인가?"],
             "files": ["대상자 표 (ADSL)", "검사 표 (LB) 또는 활력징후 표 (VS)"]},
            {"name": "간독성 스크리닝", "run": tool_hys_law,
             "purpose": "간 검사 수치(ALT, AST, 빌리루빈)가 함께 크게 오른 대상자를 찾습니다. "
                        "약물성 간손상을 조기에 발견하는 표준 방법(Hy's Law)입니다.",
             "questions": ["약물성 간손상이 의심되는 사람이 있나?", "누구이고 수치가 얼마나 올랐나?"],
             "files": ["대상자 표 (ADSL)", "검사 표 (LB)"]},
        ],
    },
    {
        "tab": "5 유효성", "e3": "11.4",
        "about": "시험약이 효과가 있었는지 확인합니다. 평가 방법은 질환에 따라 다릅니다.",
        "tools": [
            {"name": "생존분석", "run": tool_survival,
             "purpose": "사망이나 질병 진행 같은 사건이 생기기까지의 시간을 군별로 비교합니다 "
                        "(Kaplan-Meier 곡선, Log-rank 검정, Cox 모형).",
             "questions": ["시험군이 더 오래 생존하는가?", "위험이 몇 % 줄었나?"],
             "files": ["사건 발생 시간 표 (ADTTE)"]},
            {"name": "종양 반응", "run": tool_tumor,
             "purpose": "종양 크기가 투여 전보다 얼마나 줄었는지로 반응(완전 반응, 부분 반응, 안정, 진행)을 판정하고, 군별 반응률을 비교합니다.",
             "questions": ["종양이 줄어든 대상자는 몇 %인가?", "시험군의 반응률이 대조군보다 높은가?"],
             "files": ["대상자 표 (ADSL)", "종양 크기 표 (TR)"]},
        ],
    },
    {
        "tab": "6 약동학", "e3": "별도 보고",
        "about": "약이 몸 안에서 얼마나 흡수되고 얼마나 빨리 없어지는지 확인합니다.",
        "tools": [
            {"name": "농도-시간 분석", "run": tool_pk,
             "purpose": "혈중 약물 농도 기록에서 최고 농도(Cmax), 노출량(AUC), 반감기를 구합니다.",
             "questions": ["약의 혈중 농도는 언제 가장 높은가?", "몸에서 절반이 없어지는 데 얼마나 걸리나?"],
             "files": ["혈중 농도 표 (PC)", "대상자 표 (ADSL)"]},
        ],
    },
]

GLOSSARY = [
    ("투여군", "대상자를 나눈 집단. 시험약을 받은 군(시험군)과 비교 대상인 군(대조군, 위약군)이 있습니다."),
    ("안전성 분석 집단", "시험약을 1회 이상 투여받은 대상자. 안전성 분석은 이 사람들만 대상으로 합니다."),
    ("이상반응 (AE)", "시험 중에 생긴 좋지 않은 증상이나 징후. 시험약 때문인지와 상관없이 모두 기록합니다."),
    ("TEAE", "투여 시작 후에 생긴 이상반응 (Treatment-Emergent Adverse Event)."),
    ("SOC / PT", "이상반응 분류 체계. SOC는 신체 기관별 대분류, PT는 구체적인 이상반응명입니다."),
    ("기저치", "투여 전에 잰 값. 투여 후 값과 비교하는 기준입니다."),
    ("정상 상한 (ULN)", "검사 정상범위의 위쪽 끝. '3배'는 정상 상한의 3배라는 뜻입니다."),
    ("p값", "관찰한 차이가 우연히 생겼을 가능성. 보통 0.05보다 작으면 '유의하다'고 합니다."),
    ("신뢰구간", "추정값이 있을 것으로 보는 범위. 좁을수록 추정이 정밀합니다."),
]


SLUGS = {
    "대상자 흐름": "disposition", "인구통계 분포": "demographics", "투여 기간·용량 요약": "exposure",
    "TEAE 요약": "teae", "AE 위험 리포트": "ae-risk", "사망·중대한 이상반응": "serious-ae",
    "변화량·Shift 표": "findings", "간독성 스크리닝": "liver-screening", "생존분석": "survival",
    "종양 반응": "tumor-response", "농도-시간 분석": "pharmacokinetics",
}
ICONS = [":material/groups:", ":material/medication:", ":material/report:", ":material/science:",
         ":material/trending_up:", ":material/timeline:"]


HOW_TO = (
    '<div class="j-cards">'
    '<div class="j-card"><div class="k">1 · 입력</div>분석할 CSV 파일을 올립니다. '
    "파일이 없어도 예시 입력 파일로 바로 실행됩니다.</div>"
    '<div class="j-card"><div class="k">2 · 설정</div>비교할 군, 볼 변수, 판정 기준을 고릅니다. '
    "기본값 그대로 두어도 됩니다.</div>"
    '<div class="j-card"><div class="k">3 · 결과</div>표와 그림이 나옵니다. 각 결과 아래에 '
    "읽는 법이 있고, 표는 CSV로 내려받을 수 있습니다.</div></div>"
)


def area_name(area: dict) -> str:
    return area["tab"].split(" ", 1)[1]


def topbar(current: str, page=None) -> None:
    """모든 페이지 맨 위의 탭: 분석 영역 6개와 안내. current 는 지금 보고 있는 탭 이름이다."""
    with st.container(key="topbar"):
        cols = st.columns([1.25, 0.75, 1.0, 1.5, 0.9, 0.9, 0.75])

        def link(col, name: str, target) -> None:
            holder = col.container(key="tab_current") if name == current else col
            holder.page_link(target, label=name, icon=None)

        for col, area in zip(cols, AREAS):
            name = area_name(area)
            ready = [t for t in area["tools"] if t["run"]] or area["tools"]
            # 지금 보는 영역의 탭은 지금 페이지를, 다른 영역의 탭은 그 영역의 첫 도구를 가리킨다
            link(col, name, page if name == current and page is not None else PAGES[ready[0]["name"]])
        link(cols[-1], "안내", PAGES["안내"])


def make_tool_page(area: dict, tool: dict):
    """도구 하나의 페이지: 위치 표시 → 제목 → 안내 카드 → 입력·설정·결과."""
    def page() -> None:
        slot = ui.toc_start()
        topbar(area_name(area), PAGES[tool["name"]])
        ui.html(f'<div class="j-crumb">홈 &nbsp;›&nbsp; {area_name(area)} &nbsp;›&nbsp; <b>{tool["name"]}</b>'
                f'<span class="j-e3">ICH E3 {area["e3"]}</span></div>')
        st.title(tool["name"])
        ui.intro(tool["purpose"], tool["questions"], tool["files"])
        if tool["run"] is None:
            ui.html('<div class="j-soon"><b>준비 중인 도구입니다.</b> 위 내용은 만들 예정인 기능의 설명입니다.</div>')
        else:
            tool["run"]()
        ui.toc_render(slot)
        ui.footer()
    return page


def home() -> None:
    slot = ui.toc_start()
    topbar("")
    ready = sum(t["run"] is not None for a in AREAS for t in a["tools"])
    ui.html(
        '<div class="j-hero">'
        '<div class="j-tag">Clinical Trial Analysis</div>'
        "<h1>임상시험 자료를 올리면<br>표와 그림으로 바로 분석합니다</h1>"
        "<p>대상자 구성부터 이상반응, 검사 수치, 생존분석, 약동학까지. 결과보고서에 들어가는 분석을 "
        "웹에서 실행합니다. 설치할 통계 프로그램이 따로 필요 없습니다.</p>"
        '<div class="j-stats">'
        f'<div><b>{ready}</b><span>분석 도구</span></div>'
        "<div><b>6</b><span>분석 영역</span></div>"
        "<div><b>JMP</b><span>계산 결과 검증</span></div>"
        "</div></div>"
    )

    ui.section_title("분석 영역", "임상시험 결과보고서의 국제 기준(ICH E3)이 정한 순서입니다. 도구를 누르면 바로 시작합니다. 위쪽 탭과 왼쪽 메뉴에서도 고를 수 있습니다.")
    for row in range(0, len(AREAS), 3):
        for col, (i, area) in zip(st.columns(3), list(enumerate(AREAS))[row:row + 3]):
            with col.container(border=True, height=300):
                ui.html(f'<div class="j-area-no">{i + 1:02d}</div><div class="j-area-name">{area_name(area)}</div>'
                        f'<div class="j-area-about">{area["about"]}</div>')
                for tool in area["tools"]:
                    label = tool["name"] + ("" if tool["run"] else " (준비 중)")
                    st.page_link(PAGES[tool["name"]], label=label, icon=ICONS[i], disabled=tool["run"] is None)

    ui.section_title("사용 방법", "모든 도구가 같은 세 단계로 되어 있습니다.")
    ui.html(HOW_TO)

    ui.toc_render(slot)
    ui.footer()


def help_page() -> None:
    slot = ui.toc_start()
    topbar("안내")
    st.title("안내")
    st.caption("처음 쓰는 분을 위한 안내입니다. 사용 순서, 파일 준비 방법, 용어 설명이 있습니다.")

    ui.section_title("사용 방법", "모든 도구가 같은 세 단계로 되어 있습니다.")
    ui.html(HOW_TO)

    ui.section_title("화면 구성", "어디에 무엇이 있는지 알려 드립니다.")
    ui.html(
        '<table class="j-map">'
        "<tr><td style='width:22%'><b>위쪽 탭</b></td><td>분석 영역을 고릅니다. 임상시험 결과보고서의 보고 순서대로 놓여 있습니다.</td></tr>"
        "<tr><td><b>왼쪽 메뉴</b></td><td>모든 도구의 목록입니다. 그 아래 '이 페이지의 항목'을 누르면 해당 위치로 바로 이동합니다.</td></tr>"
        "<tr><td><b>도구 화면</b></td><td>안내 카드(목적, 답하는 질문, 필요한 파일) 다음에 입력, 설정, 결과 순서로 나옵니다.</td></tr>"
        "<tr><td><b>읽는 법</b></td><td>결과 표나 그림 바로 아래에, 그 결과를 어떻게 해석하는지 적혀 있습니다.</td></tr>"
        "</table>"
    )

    ui.section_title("내 자료 준비하기", "CSV 파일이고, 열 이름은 임상시험 자료 표준(CDISC)을 따릅니다.")
    ui.html(
        '<table class="j-map">'
        "<tr><td style='width:22%'><b>대상자 번호</b></td><td>모든 파일에 <code>USUBJID</code> 열이 있어야 하고, 같은 대상자는 같은 값을 써야 합니다. 이 값으로 파일들을 연결합니다.</td></tr>"
        "<tr><td><b>열 이름</b></td><td>아래 예시 입력 파일과 같은 열 이름으로 맞춥니다. 도구마다 필요한 열은 그 도구의 '필요한 열과 데이터 미리 보기'에 나옵니다.</td></tr>"
        "<tr><td><b>빠진 열</b></td><td>필요한 열이 없으면 어떤 열이 없는지 화면에 표시됩니다.</td></tr>"
        "</table>"
    )

    ui.section_title("예시 입력 파일", "가상 데이터입니다. 내 자료를 어떤 형식으로 준비해야 하는지 확인할 때 씁니다.")
    items = list(ui.FILES.items())
    for start in range(0, len(items), 4):
        for col, (name, (label, unit)) in zip(st.columns(4), items[start:start + 4]):
            path = ui.EXAMPLES / f"{name}.csv"
            with col.container(border=True):
                st.markdown(f"**{label}**")
                st.caption(unit)
                if path.exists():
                    st.download_button(f"{name}.csv", path.read_bytes(), f"{name}.csv", "text/csv", key=f"start_{name}")

    ui.section_title("용어 풀이", "처음 보는 말이 나오면 여기서 찾아보세요.")
    ui.html('<table class="j-map">' + "".join(
        f'<tr><td style="width:22%"><b>{term}</b></td><td>{meaning}</td></tr>' for term, meaning in GLOSSARY
    ) + "</table>")
    ui.toc_render(slot)
    ui.footer()


PAGES: dict = {}


def main() -> None:
    st.set_page_config(page_title="임상시험 분석 도구", page_icon=":material/monitoring:", layout="wide")
    ui.html(ui.CSS)
    PAGES["홈"] = st.Page(home, title="홈", icon=":material/home:", url_path="home", default=True)
    PAGES["안내"] = st.Page(help_page, title="사용 안내", icon=":material/help:", url_path="help")
    nav = {"": [PAGES["홈"]]}
    for i, area in enumerate(AREAS):
        pages = []
        for tool in area["tools"]:
            title = tool["name"] + ("" if tool["run"] else " (준비 중)")
            page = st.Page(make_tool_page(area, tool), title=title, icon=ICONS[i], url_path=SLUGS[tool["name"]])
            PAGES[tool["name"]] = page
            pages.append(page)
        nav[area_name(area)] = pages
    nav["안내"] = [PAGES["안내"]]
    st.navigation(nav, position="sidebar", expanded=True).run()


main()
