# 치료 후 발생 이상반응 요약 (TEAE Summary)

- 모듈: `src/ctanalysis/teae.py`
- 검증 방법: 수치는 JMP에서 같은 조건으로 Join, Subset, Summary를 실행한 출력과 비교해 검증했다.
- 검증: `tests/test_teae.py` (9개 통과, JMP Clinical 19.2.1 기준, 가상 자료 600명). 분모, 개요 6개 구분, SOC별, SOC × PT별의 대상자 수와 건수가 모든 행에서 정확히 일치한다.

TEAE 기준은 이 프로젝트에서 정한 기본값이다. JMP 기준값도 같은 기준으로 뽑았다. 검증이 확인하는 것은 이 규칙에 따른 계산이 정확한지이고, 규칙 자체가 옳은지는 아니다.

## 1. 기능 설명

투여를 시작한 뒤에 생긴 이상반응(TEAE)을 투여군별로 센다. 임상시험 보고서의 안전성 표에 해당한다.

| 함수 | 하는 일 |
|---|---|
| `denominators(adsl, by, pop_flag)` | 분석 집단의 군별 대상자 수. 백분율의 분모로 쓴다 |
| `prepare_teae(adae, adsl, by, pop_flag, start_day)` | ADAE에 투여군을 붙이고 TEAE 행만 남긴다 |
| `teae_overview(teae, denom, by)` | 구분별 대상자 수와 건수 |
| `teae_by_term(teae, denom, by, levels)` | 기관계 분류(SOC)별, 또는 SOC × 대표용어(PT)별 대상자 수와 건수 |
| `teae_summary(adae, adsl, by)` | 위 표를 한 번에 계산 |

세는 규칙:

- **TEAE**: 안전성 분석 집단(`SAFFL == "Y"`)에서 시작일의 시험일 `AESTDY`가 1 이상인 이상반응. 투여 종료 후 며칠까지 포함할지에 대한 상한은 두지 않았다.
- **대상자 수(`subjects`)**: 같은 대상자가 같은 용어를 여러 번 겪어도 한 번만 센다.
- **건수(`events`)**: ADAE의 행 수 그대로다.
- **백분율(`percent`)**: 대상자 수 ÷ 그 군의 안전성 분석 집단 대상자 수.

개요 표의 구분:

| category | 조건 |
|---|---|
| `any` | TEAE 전체 |
| `serious` | `AESER == "Y"` |
| `severe` | `AESEV == "SEVERE"` |
| `related` | `AEREL`이 `RELATED` 또는 `POSSIBLY RELATED` |
| `withdrawn` | `AEACN == "DRUG WITHDRAWN"` |
| `fatal` | `AEOUT == "FATAL"` |

## 2. 입력

예시 입력 파일: `examples/adae.csv`, `examples/adsl.csv` (가상 데이터)

**ADAE** — 이상반응 1건이 1행. 예시는 214행, 대상자 94명, 대표용어 9종, 기관계 분류 6종이다.

| 열 | 설명 |
|---|---|
| `USUBJID` | 대상자 번호 |
| `AEDECOD` | 대표용어 (PT) |
| `AEBODSYS` | 기관계 분류 (SOC) |
| `AESEV` | 중증도 (`MILD`, `MODERATE`, `SEVERE`) |
| `AESER` | 중대한 이상반응 여부 (`Y`, `N`) |
| `AEREL` | 약물과의 관련성 |
| `AEACN` | 시험약에 대한 조치 |
| `AEOUT` | 결과 |
| `AESTDY` | 시작일의 시험일 (첫 투여일 = 1, 투여 전이면 음수) |

**ADSL** — 대상자 1명이 1행: `USUBJID`, 투여군 열(`TRT01P`), `SAFFL`

앞 2행:

| USUBJID | AEDECOD | AEBODSYS | AESEV | AESER | AEREL | AEACN | AEOUT | AESTDY |
|:---|:---|:---|:---|:---|:---|:---|:---|---:|
| EX-001 | Hypotension | VASCULAR DISORDERS | SEVERE | Y | POSSIBLY RELATED | DOSE NOT CHANGED | RECOVERED/RESOLVED | 11 |
| EX-004 | Headache | NERVOUS SYSTEM DISORDERS | MODERATE | N | UNLIKELY RELATED | DOSE NOT CHANGED | RECOVERED/RESOLVED | 9 |

214건 중 `AESTDY`가 1 미만인 15건은 투여 전에 시작한 것이라 빠진다. 남는 TEAE는 199건이다.

## 3. 파라미터

| 파라미터 | 기본값 | 설명 |
|---|---|---|
| `by` | `TRT01P` | 투여군 열 |
| `pop_flag` | `SAFFL` | 분석 집단 열. `None`이면 전체 대상자 |
| `start_day` | `AESTDY` | 시작일 열 |

## 4. 예시

```python
import pandas as pd
from ctanalysis.teae import teae_summary

adae = pd.read_csv("examples/adae.csv")
adsl = pd.read_csv("examples/adsl.csv")
res = teae_summary(adae, adsl, by="TRT01P")
```

`Screen Failure` 3명은 `SAFFL`이 `N`이라 자동으로 빠진다.

## 5. 출력

결과는 dict다. 아래 값은 예시 입력 파일로 실행한 것이다.

### `res["denominators"]` — 분모

Drug A 59명, Placebo 58명.

### `res["overview"]` — 개요

| category | TRT01P | subjects | percent | events |
|:---|:---|---:|---:|---:|
| any | Drug A | 51 | 86.4 | 106 |
| any | Placebo | 42 | 72.4 | 93 |
| serious | Drug A | 8 | 13.6 | 8 |
| serious | Placebo | 7 | 12.1 | 7 |
| severe | Drug A | 11 | 18.6 | 11 |
| severe | Placebo | 14 | 24.1 | 14 |
| related | Drug A | 32 | 54.2 | 46 |
| related | Placebo | 7 | 12.1 | 7 |
| withdrawn | Drug A | 8 | 13.6 | 10 |
| withdrawn | Placebo | 3 | 5.2 | 3 |
| fatal | Drug A | 1 | 1.7 | 1 |

- 대상자 수는 사람 수, 건수는 발생 횟수다.
- 약물 관련 TEAE는 Drug A군 54.2%, Placebo군 12.1%로 차이가 크다.
- 해당 대상자가 없는 조합은 행이 없다 (Placebo군의 `fatal`).

### `res["by_soc"]` — SOC별 (12행)

### `res["by_soc_pt"]` — SOC × PT별 (18행)

| TRT01P | AEBODSYS | AEDECOD | subjects | percent | events |
|:---|:---|:---|---:|---:|---:|
| Drug A | GASTROINTESTINAL DISORDERS | Diarrhoea | 10 | 16.9 | 11 |
| Drug A | GASTROINTESTINAL DISORDERS | Nausea | 16 | 27.1 | 19 |
| Drug A | GENERAL DISORDERS AND ADMINISTRATION SITE CONDITIONS | Fatigue | 4 | 6.8 | 5 |

군을 옆으로 펼치려면 `pivot`을 쓴다:

```python
res["by_soc_pt"].pivot(index=["AEBODSYS", "AEDECOD"], columns="TRT01P", values="subjects").fillna(0)
```

## 6. 아직 없는 것

- 군 사이 차이에 대한 검정과 위험 추정. AE 위험 리포트에서 다룬다.
- TEAE 기간의 상한 (예: 마지막 투여 후 30일까지)
- 대상자별 최고 중증도 기준 집계
