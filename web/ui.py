"""웹 앱의 공통 화면 요소: 스타일, 단계 표시, 안내 카드, 입력 파일, 출력 표."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import streamlit as st

ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "examples"
DOCS = ROOT / "docs" / "tools"

# 그림에 쓰는 색 (군 순서대로). 색각 이상이 있어도 구분되는 조합.
COLORS = ["#ff4b4b", "#0068c9", "#29b09d", "#8b5cf6"]

CSS = """
<style>
.block-container { max-width: 1160px; padding-top: 3.75rem; padding-bottom: 2rem; }
[data-testid="stHeader"] { border-bottom: 1px solid #e0e3ea; background: rgba(255,255,255,0.96); }
h1 { letter-spacing: -0.02em; }

/* 첫 화면 */
.j-hero { background: linear-gradient(135deg, #fff5f5 0%, #f0f2f6 70%); border: 1px solid #e0e3ea;
          border-radius: 20px; padding: 48px 44px 40px; margin: 6px 0 8px; }
.j-hero .j-tag { display: inline-block; background: #ff4b4b; color: #fff; font-size: 0.75rem; font-weight: 700;
                 letter-spacing: 0.06em; padding: 4px 12px; border-radius: 999px; margin-bottom: 16px; }
.j-hero h1 { color: #1f2130; font-size: 2.5rem; line-height: 1.25; margin: 0 0 14px; padding: 0; }
.j-hero p { color: #555867; font-size: 1.08rem; line-height: 1.7; max-width: 720px; margin: 0; }
.j-stats { display: flex; gap: 40px; margin-top: 28px; flex-wrap: wrap; }
.j-stats b { display: block; font-size: 1.7rem; color: #ff4b4b; line-height: 1.2; }
.j-stats span { color: #555867; font-size: 0.88rem; }
.j-sec { margin: 44px 0 14px; }
.j-sec h2 { font-size: 1.5rem; color: #1f2130; margin: 0 0 4px; padding: 0; letter-spacing: -0.01em; }
.j-sec p { color: #7a7d8c; font-size: 0.95rem; margin: 0; }
.j-area-no { color: #ff4b4b; font-weight: 800; font-size: 0.85rem; letter-spacing: 0.05em; }
.j-area-name { font-size: 1.2rem; font-weight: 700; color: #1f2130; margin: 2px 0 6px; }
.j-area-about { color: #555867; font-size: 0.9rem; line-height: 1.55; margin-bottom: 8px; min-height: 4.2em; }
[data-testid="stPageLink"] a { border-radius: 8px; }
[data-testid="stPageLink"] a:hover { background: #fff0f0; }

/* 도구 페이지 */
.j-crumb { color: #7a7d8c; font-size: 0.88rem; margin-bottom: 2px; }
.j-crumb b { color: #31333f; }
.j-crumb .j-e3 { float: right; background: #f0f2f6; border-radius: 999px; padding: 2px 12px; font-size: 0.78rem; }
.j-cards { display: grid; grid-template-columns: repeat(3, 1fr); gap: 14px; margin: 10px 0 6px; }
@media (max-width: 800px) { .j-cards { grid-template-columns: 1fr; } .j-hero { padding: 30px 22px; }
                            .j-hero h1 { font-size: 1.8rem; } }
.j-card { background: #fff; border: 1px solid #e0e3ea; border-radius: 14px; padding: 16px 18px;
          color: #31333f; font-size: 0.93rem; line-height: 1.6; box-shadow: 0 1px 2px rgba(31,33,48,0.04); }
.j-card .k { font-size: 0.78rem; font-weight: 700; color: #ff4b4b; letter-spacing: 0.02em; margin-bottom: 6px; }
.j-card ul { margin: 0; padding-left: 1.1rem; }
.j-step { display: flex; align-items: center; gap: 12px; margin: 36px 0 12px;
          padding-bottom: 10px; border-bottom: 2px solid #e0e3ea; }
.j-step .n { width: 34px; height: 34px; border-radius: 50%; background: #ff4b4b; color: #fff; flex: none;
             display: flex; align-items: center; justify-content: center; font-weight: 700; }
.j-step .t { font-size: 1.25rem; font-weight: 700; color: #1f2130; }
.j-step .s { color: #7a7d8c; font-size: 0.9rem; }
.j-read { border-left: 4px solid #ff4b4b; background: #f7f8fa; color: #31333f; padding: 12px 16px;
          border-radius: 0 10px 10px 0; margin: 6px 0 22px; font-size: 0.92rem; line-height: 1.65; }
.j-read .k { font-weight: 700; color: #ff4b4b; }
.j-read ul { margin: 2px 0 0; padding-left: 1.1rem; }
.j-out { font-size: 1.05rem; font-weight: 700; color: #1f2130; margin: 22px 0 6px; }
.j-soon { background: #fffbeb; border: 1px solid #fde68a; color: #78350f; border-radius: 12px;
          padding: 14px 16px; margin-top: 10px; font-size: 0.93rem; }
table.j-map { width: 100%; border-collapse: collapse; font-size: 0.92rem; color: #31333f; }
table.j-map td { padding: 10px 12px; border-bottom: 1px solid #e0e3ea; vertical-align: top; }

/* 왼쪽 메뉴의 항목 목록 */
.j-step, .j-out, .j-sec { scroll-margin-top: 80px; }
.j-toc { border-top: 1px solid #e0e3ea; margin-top: 10px; padding-top: 14px; }
.j-toc .h { font-size: 0.78rem; font-weight: 700; color: #ff4b4b; letter-spacing: 0.03em; margin-bottom: 8px; }
.j-toc a { display: block; text-decoration: none; color: #31333f; padding: 4px 8px; border-radius: 6px;
           font-size: 0.88rem; line-height: 1.4; }
.j-toc a.l1 { font-weight: 700; margin-top: 6px; }
.j-toc a.l2 { padding-left: 20px; color: #555867; }
.j-toc a:hover { background: #ffe9e9; color: #ff4b4b; }

/* 상단 탭: 탭마다 글자 길이만큼 폭을 차지하고, 창이 좁으면 다음 줄로 넘어간다 */
.st-key-topbar { position: sticky; top: 3.75rem; z-index: 50; background: #fff; border-bottom: 1px solid #e0e3ea;
                 padding: 2px 0 0; margin-bottom: 14px; }
.st-key-topbar [data-testid="stHorizontalBlock"] { flex-wrap: wrap !important; gap: 0 !important; }
.st-key-topbar [data-testid="stColumn"] { flex: 0 0 auto !important; width: auto !important; min-width: 0 !important; }
.st-key-topbar [data-testid="stPageLink"] a { justify-content: center; border-radius: 0; padding: 10px 5px; gap: 0;
                 border-bottom: 3px solid transparent; }
.st-key-topbar [data-testid="stPageLink"] p { font-weight: 600; font-size: 0.88rem; white-space: nowrap;
                 overflow: visible; text-overflow: clip; }
.st-key-topbar [data-testid="stPageLink"] [data-testid="stIconMaterial"] { display: none; }
.st-key-topbar [data-testid="stPageLink"] a:hover { background: #fff5f5; border-bottom-color: #ffb3b3; }
.st-key-tab_current [data-testid="stPageLink"] a { border-bottom-color: #ff4b4b; background: transparent; }
.st-key-tab_current [data-testid="stPageLink"] p { color: #ff4b4b; }

/* 바닥글 */
.j-foot { margin-top: 64px; padding: 22px 0 6px; border-top: 1px solid #e0e3ea; color: #7a7d8c;
          font-size: 0.84rem; line-height: 1.7; display: flex; justify-content: space-between; gap: 24px; flex-wrap: wrap; }
.j-foot b { color: #31333f; }
</style>
"""


def html(text: str) -> None:
    st.markdown(text, unsafe_allow_html=True)


def section_title(title: str, hint: str) -> None:
    html(f'<div class="j-sec" id="{_anchor(title, 1)}"><h2>{title}</h2><p>{hint}</p></div>')


def footer() -> None:
    html(
        '<div class="j-foot"><div><b>임상시험 분석 도구</b><br>'
        "계산은 공개된 통계 방법으로 구현했고, 결과를 통계 프로그램 JMP Clinical과 비교해 검증했습니다.</div>"
        "<div>예시 입력 파일은 가상 데이터입니다.<br>올린 파일은 이 컴퓨터에서만 계산에 쓰이고 저장하지 않습니다.</div></div>"
    )


def bullets(items: list[str]) -> str:
    return "<ul>" + "".join(f"<li>{x}</li>" for x in items) + "</ul>"


def intro(purpose: str, questions: list[str], files: list[str]) -> None:
    """도구 맨 위의 안내 카드: 목적, 답하는 질문, 필요한 파일."""
    html(
        '<div class="j-cards">'
        f'<div class="j-card"><div class="k">무엇을 하는 도구인가요</div>{purpose}</div>'
        f'<div class="j-card"><div class="k">이런 질문에 답합니다</div>{bullets(questions)}</div>'
        f'<div class="j-card"><div class="k">필요한 파일</div>{bullets(files)}</div>'
        "</div>"
    )


def _anchor(title: str, level: int) -> str:
    """이 페이지의 항목 목록(왼쪽 메뉴)에 제목을 등록하고, 그 제목으로 건너뛸 수 있는 id를 돌려준다."""
    toc = st.session_state.setdefault("_toc", [])
    anchor = f"sec-{len(toc) + 1}"
    toc.append((level, title, anchor))
    return anchor


def toc_start():
    """페이지를 그리기 전에 부른다. 왼쪽 메뉴에 항목 목록이 들어갈 자리를 잡아 둔다."""
    st.session_state["_toc"] = []
    return st.sidebar.empty()


def toc_render(slot) -> None:
    """페이지를 다 그린 뒤에 부른다. 그리는 동안 등록된 제목으로 항목 목록을 채운다."""
    items = "".join(
        f'<a class="l{level}" href="#{anchor}" target="_self">{title}</a>'
        for level, title, anchor in st.session_state.get("_toc", [])
    )
    if items:
        slot.markdown(f'<div class="j-toc"><div class="h">이 페이지의 항목</div>{items}</div>', unsafe_allow_html=True)


def step(number: int, title: str, hint: str) -> None:
    anchor = _anchor(f"{number} · {title}", 1)
    html(f'<div class="j-step" id="{anchor}"><div class="n">{number}</div><div><span class="t">{title}</span>'
         f' &nbsp;<span class="s">{hint}</span></div></div>')


def out_title(text: str) -> None:
    html(f'<div class="j-out" id="{_anchor(text, 2)}">{text}</div>')


def reading(items: list[str]) -> None:
    """출력 아래에 붙이는 '읽는 법' 안내."""
    html(f'<div class="j-read"><span class="k">읽는 법</span>{bullets(items)}</div>')


def doc(name: str) -> None:
    path = DOCS / f"{name}.md"
    if path.exists():
        with st.expander("자세한 설명 보기 (계산 방법, 출력 열, JMP 검증 결과)"):
            st.markdown(path.read_text(encoding="utf-8"))


# ---------- 입력 ----------

FILES = {
    "adsl": ("대상자 표 (ADSL)", "대상자 1명이 1행"),
    "adae": ("이상반응 표 (ADAE)", "이상반응 1건이 1행"),
    "lb": ("검사 표 (LB)", "측정 1건이 1행"),
    "vs": ("활력징후 표 (VS)", "측정 1건이 1행"),
    "ds": ("시험 종료 기록 (DS)", "종료·중단 기록 1건이 1행"),
    "ex": ("투여 기록 (EX)", "투여 구간 1개가 1행"),
    "adtte": ("사건 발생 시간 표 (ADTTE)", "대상자 1명이 1행"),
    "pc": ("혈중 농도 표 (PC)", "측정 1건이 1행"),
    "tr": ("종양 크기 표 (TR)", "대상자 × 방문이 1행"),
}

COLUMNS = {
    "USUBJID": "대상자 번호",
    "TRT01P": "투여군. 다른 열 이름이어도 됩니다 (2단계에서 고릅니다)",
    "SAFFL": "안전성 분석 집단 여부 (Y/N). 시험약을 1회 이상 투여받았으면 Y",
    "AGE": "연속형 변수의 예: 나이",
    "SEX": "범주형 변수의 예: 성별",
    "AEDECOD": "이상반응명 (대표용어, PT)",
    "AEBODSYS": "기관계 분류 (SOC). 이상반응을 신체 기관별로 묶은 것",
    "AESEV": "중증도 (MILD / MODERATE / SEVERE)",
    "AESER": "중대한 이상반응 여부 (Y/N)",
    "AEREL": "약물과의 관련성 (RELATED, POSSIBLY RELATED 등)",
    "AEACN": "시험약에 대한 조치 (DRUG WITHDRAWN 등)",
    "AEOUT": "결과 (FATAL 등)",
    "AESTDY": "시작일의 시험일 (첫 투여일 = 1, 투여 전이면 음수)",
    "TESTCD": "검사 코드 (ALT, HGB, SYSBP 등)",
    "STRESN": "결과값 (숫자)",
    "STNRLO": "정상범위 하한",
    "STNRHI": "정상범위 상한",
    "BLFL": "기저치 표시. 투여 전 기준이 되는 측정이면 Y",
    "DY": "측정일의 시험일 (첫 투여일 = 1)",
    "VISITNUM": "방문 번호. 기저치 기록은 비워도 됩니다",
    "DSCAT": "기록의 종류. DISPOSITION EVENT인 행만 씁니다",
    "DSDECOD": "종료 상태 또는 중단 사유 (COMPLETED, ADVERSE EVENT 등)",
    "EXDOSE": "용량 (숫자)",
    "EXSTDY": "투여 구간을 시작한 시험일 (첫 투여일 = 1)",
    "EXENDY": "투여 구간을 끝낸 시험일",
    "TRTP": "투여군. 다른 열 이름이어도 됩니다 (2단계에서 고릅니다)",
    "PCSTRESN": "혈중 약물 농도 (숫자)",
    "TRSTRESN": "표적 병변 지름의 합 (mm)",
    "TRBLFL": "기저치 표시. 투여 전 측정이면 Y",
    "NEWLFL": "그 방문에서 새 병변이 발견됐으면 Y (선택)",
    "PCTPTNUM": "투여 후 경과 시간 (숫자, 투여 전 = 0)",
    "AVAL": "사건 발생 또는 관찰 종료까지의 시간 (일 등)",
    "CNSR": "중도절단 표시. 0 = 사건 발생, 1 = 사건 없이 관찰 종료",
    "PARAMCD": "평가변수 코드 (OS, PFS 등). 여러 개면 2단계에서 고릅니다",
}


@st.cache_data
def read_csv(source) -> pd.DataFrame:
    return pd.read_csv(source, low_memory=False)


def input_file(tool: str, name: str, required: list[str], prefix: str = "") -> pd.DataFrame | None:
    """입력 파일 하나를 받는다. 올린 파일이 없으면 예시 입력 파일을 쓴다.

    required 중 접두어 없이 적힌 이름(TESTCD 등)은 prefix 를 붙여 찾는다 (LB → LBTESTCD).
    """
    label, unit = FILES[name]
    example = EXAMPLES / f"{name}.csv"
    with st.container(border=True):
        left, right = st.columns([3, 2])
        uploaded = left.file_uploader(f"**{label}** — CSV, {unit}", type="csv", key=f"{tool}_up_{name}")
        right.markdown("**예시 입력 파일**")
        right.caption("형식을 확인하거나 그대로 실행해 볼 수 있는 가상 데이터입니다.")
        if example.exists():
            right.download_button(f"{name}.csv 내려받기", example.read_bytes(), f"{name}.csv", "text/csv",
                                  key=f"{tool}_ex_{name}")
        if uploaded is not None:
            df, source = read_csv(uploaded), f"올린 파일 `{uploaded.name}`"
        elif example.exists():
            df, source = read_csv(example), "예시 입력 파일 — 내 파일을 올리면 바뀝니다"
        else:
            st.error("예시 입력 파일이 없습니다. `python3 examples/make_examples.py`를 실행하세요.")
            return None
        st.caption(f"지금 사용 중: {source} · {len(df):,}행 {df.shape[1]}열")

        def actual(col: str) -> str:
            return col if col in ("USUBJID", "VISITNUM") or col in df.columns or not prefix else prefix + col

        with st.expander("필요한 열과 데이터 미리 보기"):
            st.dataframe(
                pd.DataFrame({"열 이름": [actual(c) for c in required], "뜻": [COLUMNS.get(c, "") for c in required]}),
                hide_index=True, width="stretch",
            )
            st.caption("앞 5행")
            st.dataframe(df.head(5), hide_index=True, width="stretch")
        missing = [actual(c) for c in required if actual(c) not in df.columns and c != "TRT01P"]
        if missing:
            st.error(f"이 파일에 필요한 열이 없습니다: {', '.join(missing)}")
            return None
    return df


# ---------- 파라미터 ----------

def group_columns(df: pd.DataFrame) -> list[str]:
    """투여군으로 쓸 만한 열: 범주 수가 2~10개인 열."""
    return [c for c in df.columns if 2 <= df[c].nunique() <= 10]


def pick(options: list, preferred) -> int:
    return options.index(preferred) if preferred in options else 0


def by_selector(adsl: pd.DataFrame, where, key: str) -> str:
    groups = group_columns(adsl)
    return where.selectbox("투여군 열", groups, index=pick(groups, "TRT01P"), key=key,
                           help="대상자 표에서 비교할 군을 나타내는 열입니다. 보통 TRT01P(계획된 투여군)입니다.")


# ---------- 출력 ----------

# 출력 열 코드 → (화면에 보이는 이름, 도움말, 숫자 형식). 보고서와 함께 쓰므로 ctanalysis.labels 에 둔다.
from ctanalysis.labels import LABELS  # noqa: E402


def show(df: pd.DataFrame, filename: str) -> None:
    """출력 표 (한글 열 이름, 도움말)와 CSV 내려받기 버튼. 내려받는 파일의 열 이름은 원래 코드다."""
    config = {}
    for col in df.columns:
        label, tip, fmt = LABELS.get(col, (col, None, None))
        if fmt and pd.api.types.is_numeric_dtype(df[col]):
            config[col] = st.column_config.NumberColumn(label, help=tip, format=fmt)
        else:
            config[col] = st.column_config.Column(label, help=tip)
    st.dataframe(df, hide_index=True, column_config=config, width="stretch")
    st.download_button("이 표를 CSV로 내려받기", df.to_csv(index=False).encode("utf-8-sig"), filename, "text/csv",
                       key=f"dl_{filename}")
