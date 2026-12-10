# 임상시험 분석 도구 (clinical-trial-analysis)

> Web-based clinical trial analysis toolkit in Python (Streamlit app + Quarto report). Covers disposition, demographics, exposure, adverse events, labs and vitals, liver safety screening, survival, tumor response, and pharmacokinetics from CDISC ADaM/SDTM data.

임상시험 자료를 웹 화면에서 분석하는 도구 모음입니다. 임상시험 결과보고서(ICH E3)에 들어가는 분석을 Python으로 구현했고, 계산 결과를 통계 프로그램 JMP Clinical과 비교해 검증했습니다.

- 파일을 올리고, 설정을 고르면, 표와 그림이 나옵니다.
- 통계 프로그램을 따로 설치할 필요가 없습니다. Python만 있으면 됩니다.
- 전체 분석을 보고서 한 편(Quarto)으로도 만들 수 있습니다. 예시 자료로 만든 보고서: <https://heesohee.github.io/clinical-trial-analysis/>
- 예시 입력 파일이 들어 있어서 설치하자마자 실행해 볼 수 있습니다.

## 1. 설치

Python 3.10 이상이 필요합니다. 터미널에서 이 폴더로 이동한 뒤 필요한 패키지를 설치합니다.

```bash
pip install -r requirements.txt
```

## 2. 실행

```bash
python3 -m streamlit run web/app.py
```

브라우저에 화면이 열립니다. 열리지 않으면 터미널에 나온 주소(보통 `http://localhost:8501`)를 브라우저에 입력합니다. 끝낼 때는 터미널에서 Ctrl+C를 누릅니다.

## 3. 사용 방법

화면은 웹 사이트처럼 되어 있고, 도구마다 주소가 따로 있습니다 (예: `http://localhost:8501/survival`).

- **위쪽 탭** — 분석 영역 6개(시험 대상자, 노출, 이상반응, 검사·활력징후, 유효성, 약동학)와 안내.
- **왼쪽 메뉴** — 모든 도구의 목록. 그 아래 "이 페이지의 항목"을 누르면 화면을 내리지 않고 해당 위치로 이동합니다.

도구 화면은 모두 같은 순서입니다.

1. **입력** — CSV 파일을 올립니다. 올리지 않으면 예시 입력 파일로 실행됩니다.
2. **설정** — 비교할 군, 변수, 판정 기준을 고릅니다. 기본값 그대로 두어도 됩니다.
3. **결과** — 표와 그림이 나옵니다. 결과마다 "읽는 법"이 붙어 있고, 표는 CSV로 내려받을 수 있습니다.

처음이라면 "안내" 탭에 사용 방법, 파일 준비 방법, 용어 풀이가 있습니다.

## 4. 분석 영역과 도구

탭 순서는 임상시험 결과보고서의 국제 기준(ICH E3)이 정한 보고 순서를 따릅니다.

| 탭 | 무엇을 확인하나 | 도구 | 상태 |
|---|---|---|---|
| 1 시험 대상자 | 누가 참여했고 군들이 비슷한지 | 대상자 흐름 | 사용 가능 |
| | | 인구통계 분포 | 사용 가능 |
| 2 노출 | 시험약을 얼마나 투여받았는지 | 투여 기간·용량 요약 | 사용 가능 |
| 3 이상반응 | 이상반응이 얼마나 흔하고 시험약 때문에 늘었는지 | TEAE 요약 | 사용 가능 |
| | | AE 위험 리포트 | 사용 가능 |
| | | 사망·중대한 이상반응 | 사용 가능 |
| 4 검사·활력징후 | 검사 수치와 혈압 등이 어떻게 변했는지 | 변화량·Shift 표 | 사용 가능 |
| | | 간독성 스크리닝 | 사용 가능 |
| 5 유효성 | 시험약이 효과가 있었는지 | 생존분석 | 사용 가능 |
| | | 종양 반응 | 사용 가능 (가상 자료로 검증) |
| 6 약동학 | 약이 몸에서 어떻게 움직이는지 | 농도-시간 분석 | 사용 가능 |

도구별 자세한 설명(계산 방법, 출력 열, JMP 검증 결과)은 `docs/tools/`에 있고, 웹 화면의 각 도구 맨 아래에서도 볼 수 있습니다.

## 5. 내 자료 준비하기

입력은 CSV 파일이고, 열 이름은 임상시험 자료 표준(CDISC)을 따릅니다. `examples/` 폴더의 예시 파일과 같은 열 이름으로 맞추면 됩니다.

| 파일 | 한 행의 단위 | 꼭 필요한 열 | 쓰는 도구 |
|---|---|---|---|
| 대상자 표 `adsl.csv` | 대상자 1명 | `USUBJID`, 투여군 열(`TRT01P`), `SAFFL` | 생존분석을 뺀 모든 도구 |
| 이상반응 표 `adae.csv` | 이상반응 1건 | `USUBJID`, `AEDECOD`, `AEBODSYS`, `AESTDY` | TEAE 요약, AE 위험 리포트, 사망·중대한 이상반응 |
| 검사 표 `lb.csv` | 측정 1건 | `USUBJID`, `LBTESTCD`, `LBSTRESN`, `LBSTNRLO`, `LBSTNRHI`, `LBBLFL`, `LBDY`, `VISITNUM` | 변화량·Shift 표, 간독성 스크리닝 |
| 활력징후 표 `vs.csv` | 측정 1건 | `USUBJID`, `VSTESTCD`, `VSSTRESN`, `VSBLFL`, `VISITNUM` | 변화량·Shift 표 |
| 시험 종료 기록 `ds.csv` | 종료·중단 기록 1건 | `USUBJID`, `DSCAT`, `DSDECOD` | 대상자 흐름 |
| 투여 기록 `ex.csv` | 투여 구간 1개 | `USUBJID`, `EXDOSE`, `EXSTDY`, `EXENDY` | 투여 기간·용량 요약 |
| 사건 발생 시간 표 `adtte.csv` | 대상자 1명 | `USUBJID`, 투여군 열(`TRTP`), `AVAL`, `CNSR` | 생존분석 |
| 혈중 농도 표 `pc.csv` | 측정 1건 | `USUBJID`, `PCTPTNUM`, `PCSTRESN` | 농도-시간 분석 |
| 종양 크기 표 `tr.csv` | 대상자 × 방문 | `USUBJID`, `TRSTRESN`, `TRBLFL`, `VISITNUM` | 종양 반응 |

- `USUBJID`(대상자 번호)로 파일들을 연결합니다. 모든 파일에서 같은 값을 써야 합니다.
- 도구마다 필요한 열과 뜻은 웹 화면의 "필요한 열과 데이터 미리 보기"에 나옵니다. 열이 빠져 있으면 어떤 열이 없는지 알려 줍니다.
- 예시 파일은 가상 데이터입니다. 다시 만들려면 `python3 examples/make_examples.py`를 실행합니다.

## 6. 전체 분석을 보고서 한 편으로 만들기 (Quarto)

웹 화면에서 도구를 하나씩 쓰는 대신, 모든 분석을 한 번에 돌려 보고서(HTML) 한 편으로 만들 수 있습니다. [Quarto](https://quarto.org)가 설치되어 있어야 합니다.

```bash
quarto render report/clinical_report.qmd
```

`report/clinical_report.html`이 만들어집니다. 예시 자료로 만든 결과는 <https://heesohee.github.io/clinical-trial-analysis/>에서 볼 수 있습니다. 그림까지 한 파일에 들어 있어서 그대로 전달할 수 있습니다. 왼쪽에 목차가 있고, 절마다 결과와 읽는 법이 나오며, "코드 보기"를 누르면 계산 코드가 펼쳐집니다.

기본값은 예시 입력 파일(`examples/`)로 만듭니다. 내 자료로 만들 때는 자료 폴더와 군 이름을 바꿉니다.

```bash
quarto render report/clinical_report.qmd -P data_dir:/내/자료/폴더 -P treatment:"Drug A" -P control:Placebo
```

| 설정 | 기본값 | 뜻 |
|---|---|---|
| `data_dir` | `../examples` | CSV 파일이 있는 폴더. 파일 이름은 예시와 같아야 합니다 (`adsl.csv`, `adae.csv` 등) |
| `by` | `TRT01P` | 대상자 표의 투여군 열 |
| `by_tte` | `TRTP` | 사건 발생 시간 표의 투여군 열 |
| `treatment`, `control` | `Drug A`, `Placebo` | 시험군과 대조군의 이름 |
| `pk_dose` | 100 | 약동학 용량 |

대상자 표(`adsl.csv`)는 꼭 있어야 합니다. 나머지 파일은 없으면 그 절을 건너뜁니다.

## 7. 웹 화면 없이 Python에서 쓰기

```python
import sys
sys.path.insert(0, "src")

import pandas as pd
from ctanalysis.ae_risk import ae_risk_report

adsl = pd.read_csv("examples/adsl.csv")
adae = pd.read_csv("examples/adae.csv")
result = ae_risk_report(adae, adsl, treatment="Drug A", control="Placebo")
print(result.sort_values("fisher_p").head())
```

| 도구 | 함수 |
|---|---|
| 대상자 흐름 | `ctanalysis.disposition.disposition_summary` |
| 인구통계 분포 | `ctanalysis.demographics.demographics_distribution` |
| 투여 기간·용량 요약 | `ctanalysis.exposure.exposure_summary` |
| TEAE 요약 | `ctanalysis.teae.teae_summary` |
| AE 위험 리포트 | `ctanalysis.ae_risk.ae_risk_report` |
| 사망·중대한 이상반응 | `ctanalysis.serious_ae.serious_ae_report` |
| 변화량·Shift 표 | `ctanalysis.findings.findings_summary` |
| 간독성 스크리닝 | `ctanalysis.hys_law.hys_law_screening` |
| 생존분석 | `ctanalysis.survival.survival_analysis` |
| 농도-시간 분석 | `ctanalysis.pk.pk_analysis` |
| 종양 반응 | `ctanalysis.tumor.tumor_response` |

## 8. 폴더 구성

| 폴더 | 내용 |
|---|---|
| `web/` | 웹 화면 (`app.py`는 탭과 도구, `ui.py`는 공통 화면 요소) |
| `src/ctanalysis/` | 분석 계산 코드. 도구 하나가 파일 하나 |
| `report/` | 전체 분석 보고서 (Quarto 문서와 렌더링 결과) |
| `examples/` | 예시 입력 파일과 생성 스크립트 |
| `docs/` | 도구별 설명 문서 |
| `tests/` | JMP 결과와 비교하는 테스트, 검증용 가상 자료(`data/`), JMP에서 계산한 기준값(`reference/`) |
| `jsl/` | 검증 기준값을 계산한 JMP 스크립트 |

## 9. 개발자용: 계산 결과 검증

분석 도구를 쓰는 데는 필요 없습니다. 계산이 맞는지는 같은 자료를 통계 프로그램 JMP Clinical로 계산한 값과 비교해 확인합니다. 테스트는 JMP 없이도 돌아갑니다.

```bash
python3 -m pytest
```

- `tests/data/` — 검증용 가상 자료 (대상자 600명). `python3 examples/make_examples.py tests/data 600`으로 만든 것입니다.
- `tests/reference/` — 위 자료를 JMP Clinical 19.2.1에 넣어 계산한 결과. 테스트는 Python 결과를 이 값과 비교합니다.
- `jsl/ref_*.jsl` — 기준값을 만든 JMP 스크립트. JMP에서 열면 자동 실행됩니다.

저장소에 실제 임상시험 자료는 없습니다. 입력 자료는 모두 이 프로젝트에서 만든 가상 자료입니다.

기준값을 다시 만들거나 새 도구를 추가할 때만 JMP Clinical이 필요합니다. 스크립트는 자기 위치를 기준으로 `tests/data/`를 읽고 `tests/reference/`에 씁니다.

새 도구를 추가하는 순서: `src/ctanalysis/`에 계산 함수 → `jsl/`과 `tests/`에 검증 → `docs/tools/`에 설명 문서 → `web/app.py`의 `AREAS`에 등록하고 `SLUGS`에 주소를 정한다.
