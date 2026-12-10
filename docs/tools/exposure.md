# 투여 기간·용량 요약 (Exposure Summary)

- 모듈: `src/ctanalysis/exposure.py`
- 검증 방법: 수치는 JMP에서 같은 규칙으로 Summary, Join을 실행한 출력과 비교해 검증했다.
- 검증: `tests/test_disposition_exposure.py`의 `test_exposure_subjects`, `test_exposure_by_arm` (JMP Clinical 19.2.1 기준, 가상 자료). 대상자 585명의 값과 군별 요약이 일치한다. 기간 구간 표는 JMP와 비교하지 않았다.

투여 기간과 평균 용량의 정의는 이 프로젝트에서 정한 기본값이다. JMP 기준값도 같은 정의로 뽑았다. 검증이 확인하는 것은 이 정의에 따른 계산이 정확한지이고, 정의 자체가 옳은지는 아니다.

## 1. 기능 설명

대상자가 시험약을 얼마나 오래, 어느 정도 용량으로 투여받았는지 군별로 요약한다. 이상반응 발생률을 해석하는 바탕이 된다.

대상자별로 구하는 값:

| 열 | 정의 |
|---|---|
| `n_records` | 투여 기록 수 |
| `first_day` | 첫 투여 시험일 (`EXSTDY`의 최솟값) |
| `last_day` | 마지막 투여 시험일 (`EXENDY`의 최댓값) |
| `duration` | 투여 기간(일) = `last_day` − `first_day` + 1. 중간에 쉰 날도 포함한다 |
| `avg_dose` | 투여 기록의 `EXDOSE` 평균. 기록의 길이로 가중하지 않는다 |
| `max_dose` | `EXDOSE` 최댓값 |

## 2. 입력

예시 입력 파일: `examples/adsl.csv`, `examples/ex.csv` (가상 데이터)

**ADSL** — 대상자 1명이 1행: `USUBJID`, 투여군 열(`TRT01P`), `SAFFL`

**EX** — 투여 구간 1개가 1행

| 열 | 설명 |
|---|---|
| `USUBJID` | 대상자 번호 |
| `EXDOSE` | 용량 |
| `EXSTDY` | 구간을 시작한 시험일 (첫 투여일 = 1) |
| `EXENDY` | 구간을 끝낸 시험일 |

예시 `ex.csv` 앞 2행:

| USUBJID | EXTRT | EXDOSE | EXDOSU | EXSTDY | EXENDY |
|:---|:---|---:|:---|---:|---:|
| EX-001 | Drug A | 100 | mg | 1 | 28 |
| EX-002 | Placebo | 0 | mg | 1 | 25 |

## 3. 파라미터

| 파라미터 | 기본값 | 설명 |
|---|---|---|
| `by` | `TRT01P` | 투여군 열 |
| `pop_flag` | `SAFFL` | 분석 집단 열. `None`이면 전체 대상자 |
| `cutoffs` | `(1, 7, 14)` | 기간 구간 표의 기준 일수 |

## 4. 예시

```python
import pandas as pd
from ctanalysis.exposure import exposure_summary

adsl = pd.read_csv("examples/adsl.csv")
ex = pd.read_csv("examples/ex.csv")
res = exposure_summary(ex, adsl, by="TRT01P")
```

## 5. 출력

결과는 dict다. 아래 값은 예시 입력 파일로 실행한 것이다.

### `res["by_arm"]` — 군별 투여 기간과 용량

| TRT01P | n | duration_mean | duration_std | duration_median | duration_min | duration_max | avg_dose_mean | n_records_mean |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| Drug A | 59 | 24.20 | 7.05 | 28 | 5 | 28 | 97.03 | 1.12 |
| Placebo | 58 | 25.84 | 5.30 | 28 | 7 | 28 | 0.00 | 1.38 |

- `duration_*`은 투여 기간(일)의 평균, 표준편차, 중앙값, 최소, 최대다.
- `avg_dose_mean`은 대상자별 평균 용량의 평균이다. 위약군은 용량이 0으로 기록되어 0이다.
- 두 군의 투여 기간이 비슷해야 이상반응 발생률을 그대로 비교할 수 있다.

### `res["categories"]` — 기준 일수 이상 투여받은 대상자

| min_days | TRT01P | subjects | percent |
|---:|:---|---:|---:|
| 1 | Drug A | 59 | 100.0 |
| 1 | Placebo | 58 | 100.0 |
| 7 | Drug A | 56 | 94.9 |
| 7 | Placebo | 58 | 100.0 |
| 14 | Drug A | 52 | 88.1 |
| 14 | Placebo | 55 | 94.8 |

### `res["subjects"]` — 대상자별 값

1절의 열에 `USUBJID`와 투여군이 붙은 표. 예시에서는 117행.

## 6. 아직 없는 것

- 실제 투여한 날만 세는 기간 (중간 휴약 제외)
- 구간 길이로 가중한 평균 용량, 누적 용량
- 인-시간(person-time) 합계
