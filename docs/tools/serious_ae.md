# 사망·중대한 이상반응

- 모듈: `src/ctanalysis/serious_ae.py`
- 대응 항목: 임상시험 결과보고서(ICH E3 12.3)의 사망, 중대한 이상반응.
- 검증 방법: 수치는 JMP에서 같은 규칙으로 Join, Subset, Summary를 실행한 출력과 비교해 검증했다.
- 검증: `tests/test_serious_ae.py` (6개 통과, JMP Clinical 19.2.1 기준, 가상 자료 600명). 중대한 이상반응과 사망 두 경우 모두 이상반응명별 대상자 수·건수, 대상자별 첫 발생일, 군별 요약이 일치한다.

## 1. 기능 설명

중대한 이상반응 또는 사망으로 이어진 이상반응만 골라서 목록과 요약을 만든다.

- **목록**: 한 행이 이상반응 1건. 보고서에 한 건씩 나열할 때 쓴다.
- **이상반응명별 표**: 군 × 기관계 분류 × 이상반응명의 대상자 수(한 대상자는 한 번만)와 건수.
- **첫 발생일**: 대상자마다 가장 먼저 생긴 날을 구하고, 군별로 요약한다.

분석 집단과 TEAE 기준은 TEAE 요약과 같다 (`SAFFL == "Y"`, `AESTDY >= 1`).

## 2. 입력

예시 입력 파일: `examples/adsl.csv`, `examples/adae.csv` (가상 데이터)

**ADSL** — 대상자 1명이 1행: `USUBJID`, 투여군 열(`TRT01P`), `SAFFL`

**ADAE** — 이상반응 1건이 1행

| 열 | 설명 |
|---|---|
| `USUBJID` | 대상자 번호 |
| `AEDECOD`, `AEBODSYS` | 이상반응명, 기관계 분류 |
| `AESER` | 중대한 이상반응 여부. `Y`인 행이 중대한 이상반응 |
| `AEOUT` | 결과. `FATAL`인 행이 사망으로 이어진 이상반응 |
| `AESTDY` | 시작일의 시험일 |
| `AESEV`, `AEREL`, `AEACN` | 중증도, 약물 관련성, 시험약 조치. 있으면 목록에 함께 나온다 |

## 3. 파라미터

| 파라미터 | 기본값 | 설명 |
|---|---|---|
| `kind` | `serious` | `serious` = 중대한 이상반응, `fatal` = 사망으로 이어진 이상반응 |
| `by` | `TRT01P` | 투여군 열 |
| `pop_flag` | `SAFFL` | 분석 집단 열 |
| `start_day` | `AESTDY` | 시작일 열 |

## 4. 예시

```python
import pandas as pd
from ctanalysis.serious_ae import serious_ae_report

adsl = pd.read_csv("examples/adsl.csv")
adae = pd.read_csv("examples/adae.csv")
res = serious_ae_report(adae, adsl, kind="serious")
```

## 5. 출력

결과는 dict다. 아래 값은 예시 입력 파일로 실행한 것이다.

### `res["summary"]` — 군별 요약

| TRT01P | n_subjects | subjects | percent | events | first_day_mean | first_day_median | first_day_min | first_day_max |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| Drug A | 59 | 8 | 13.6 | 8 | 14.1 | 12.5 | 5 | 28 |
| Placebo | 58 | 7 | 12.1 | 7 | 15.7 | 16.0 | 3 | 27 |

- `n_subjects`는 군의 전체 대상자 수, `subjects`와 `percent`는 해당 이상반응을 겪은 대상자다.
- `first_day_*`는 대상자별 첫 발생일(첫 투여일 = 1)의 평균, 중앙값, 최소, 최대다.
- 해당 이상반응이 없는 군은 대상자 수가 0이고 첫 발생일은 비어 있다.

### `res["by_pt"]` — 이상반응명별

| TRT01P | AEBODSYS | AEDECOD | subjects | percent | events |
|:---|:---|:---|---:|---:|---:|
| Drug A | GASTROINTESTINAL DISORDERS | Diarrhoea | 1 | 1.7 | 1 |
| Drug A | GASTROINTESTINAL DISORDERS | Nausea | 1 | 1.7 | 1 |
| Drug A | GENERAL DISORDERS AND ADMINISTRATION SITE CONDITIONS | Fatigue | 2 | 3.4 | 2 |

### `res["listing"]` — 목록

| TRT01P | USUBJID | AEBODSYS | AEDECOD | AESTDY | AESEV | AESER | AEREL | AEACN | AEOUT |
|:---|:---|:---|:---|---:|:---|:---|:---|:---|:---|
| Drug A | EX-001 | VASCULAR DISORDERS | Hypotension | 11 | SEVERE | Y | POSSIBLY RELATED | DOSE NOT CHANGED | RECOVERED/RESOLVED |
| Drug A | EX-025 | GENERAL DISORDERS AND ADMINISTRATION SITE CONDITIONS | Fatigue | 14 | SEVERE | Y | NOT RELATED | DOSE NOT CHANGED | RECOVERED/RESOLVED |

- 투여군, 대상자, 시작일 순으로 정렬한다.

### `res["subjects"]` — 대상자별 건수와 첫 발생일

예시 입력 파일에서 `kind="fatal"`로 실행하면 사망으로 이어진 이상반응이 1건 나온다 (Drug A군 EX-051, Hypotension, 시험일 28일).

## 6. 아직 없는 것

- 발생까지의 시간을 중도절단까지 고려해 비교하는 분석. 대상자별 관찰 기간이 있어야 한다. 사건 발생 시간 표(ADTTE)가 있으면 생존분석 도구로 할 수 있다.
- ADSL의 사망 정보(`DEATHFL`, 사망일)를 쓰는 사망 목록
- 대상자별 서술문
