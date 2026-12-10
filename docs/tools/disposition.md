# 대상자 흐름 (Disposition)

- 모듈: `src/ctanalysis/disposition.py`
- 검증 방법: 수치는 JMP에서 같은 규칙으로 Join, Subset, Summary를 실행한 출력과 비교해 검증했다.
- 검증: `tests/test_disposition_exposure.py`의 `test_disposition` (JMP Clinical 19.2.1 기준, 가상 자료 600명). 군별 대상자 수와 사유별 대상자 수가 모두 일치한다.

## 1. 기능 설명

시험을 끝까지 마친 대상자와 도중에 중단한 대상자를 투여군별로 세고, 중단한 사유를 나눈다.

- DS에서 `DSCAT`이 `DISPOSITION EVENT`인 기록만 쓴다.
- 투여군 × `DSDECOD`로 대상자 수를 센다. 한 대상자는 같은 사유에서 한 번만 센다.
- 백분율의 분모는 그 군의 전체 대상자 수다.
- `completed`로 지정한 값(기본 `COMPLETED`)은 완료, 나머지는 모두 중단으로 묶는다.

## 2. 입력

예시 입력 파일: `examples/adsl.csv`, `examples/ds.csv` (가상 데이터)

**ADSL** — 대상자 1명이 1행: `USUBJID`, 투여군 열(`TRT01P`)

**DS** — 종료·중단 기록 1건이 1행

| 열 | 설명 |
|---|---|
| `USUBJID` | 대상자 번호 |
| `DSCAT` | 기록의 종류. `DISPOSITION EVENT`인 행만 쓴다 |
| `DSDECOD` | 종료 상태 또는 중단 사유 |

예시 `ds.csv` 앞 2행:

| USUBJID | DSCAT | DSDECOD | DSSTDY |
|:---|:---|:---|---:|
| EX-001 | DISPOSITION EVENT | COMPLETED | 29 |
| EX-002 | DISPOSITION EVENT | COMPLETED | 29 |

## 3. 파라미터

| 파라미터 | 기본값 | 설명 |
|---|---|---|
| `by` | `TRT01P` | 투여군 열 |
| `pop_flag` | `None` | 분석 집단 열. `None`이면 ADSL의 모든 대상자 |
| `category` | `DISPOSITION EVENT` | 쓸 `DSCAT` 값. `None`이면 모든 기록 |
| `completed` | `COMPLETED` | 완료를 뜻하는 `DSDECOD` 값 |

## 4. 예시

```python
import pandas as pd
from ctanalysis.disposition import disposition_summary

adsl = pd.read_csv("examples/adsl.csv")
ds = pd.read_csv("examples/ds.csv")
res = disposition_summary(ds, adsl[adsl["TRT01P"] != "Screen Failure"], by="TRT01P")
```

## 5. 출력

결과는 dict다. 아래 값은 예시 입력 파일로 실행한 것이다.

### `res["overall"]` — 완료와 중단

| TRT01P | status | subjects | percent |
|:---|:---|---:|---:|
| Drug A | 완료 | 43 | 72.9 |
| Drug A | 중단 | 16 | 27.1 |
| Placebo | 완료 | 49 | 84.5 |
| Placebo | 중단 | 9 | 15.5 |

### `res["by_term"]` — 종료 상태·중단 사유별

| TRT01P | DSDECOD | subjects | percent |
|:---|:---|---:|---:|
| Drug A | ADVERSE EVENT | 11 | 18.6 |
| Drug A | COMPLETED | 43 | 72.9 |
| Drug A | LOST TO FOLLOW-UP | 4 | 6.8 |
| Drug A | WITHDRAWAL BY SUBJECT | 1 | 1.7 |
| Placebo | ADVERSE EVENT | 2 | 3.4 |
| Placebo | COMPLETED | 49 | 84.5 |
| Placebo | LOST TO FOLLOW-UP | 3 | 5.2 |
| Placebo | WITHDRAWAL BY SUBJECT | 4 | 6.9 |

- `subjects`는 대상자 수, `percent`는 그 군 전체 대상자 중 비율이다.
- 예시에서는 Drug A군의 중단이 더 많고(27.1% 대 15.5%), 이상반응으로 인한 중단이 차이의 대부분이다(18.6% 대 3.4%).

### `res["denominators"]` — 군별 전체 대상자 수

## 6. 아직 없는 것

- 중단까지 걸린 시간 분석 (Discontinuation Time to Event)
- 시험 흐름도 그림 (Study Flow Diagram)
- 군 사이 중단 비율 검정
