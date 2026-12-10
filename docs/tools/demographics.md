# 인구통계 분포 (Demographics Distribution)

- 모듈: `src/ctanalysis/demographics.py`
- 검증 방법: 수치는 JMP 기본 플랫폼(Summary, Oneway, Contingency) 출력과 비교해 검증했다.
- 검증: `tests/test_demographics.py` (5개 통과, JMP Clinical 19.2.1 기준, 가상 자료 600명)

| 항목 | 일치 정도 |
|---|---|
| 군별 요약 통계 (N, 평균, 표준편차, 표준오차, 분위수) | 유효숫자 9자리 |
| 일원분산분석 표 | JMP 리포트에 표시되는 자릿수 |
| 군 × 범주 빈도 | 정확히 일치 |
| 카이제곱 검정 (Pearson, 가능도비), R²(U) | JMP 리포트에 표시되는 자릿수 |

## 1. 기능 설명

비교할 군들의 기본 특성이 고르게 나뉘었는지 확인하는 표를 만든다. 임상시험 보고서의 "Table 1"에 해당한다.

| 함수 | 하는 일 |
|---|---|
| `continuous_summary(df, var, by)` | 연속형 변수의 군별 N, 평균, 표준편차, 표준오차, 최소, Q1, 중앙값, Q3, 최대 |
| `oneway_anova(df, var, by)` | 군 사이 평균 차이에 대한 일원분산분석 표 |
| `categorical_counts(df, var, by)` | 범주형 변수의 군별 빈도와 군 내 백분율 |
| `chi_square_tests(df, var, by)` | 군 × 범주 분할표의 Pearson, 가능도비 카이제곱 검정 |
| `demographics_distribution(df, by, continuous, categorical)` | 위 네 가지를 변수 목록에 대해 한 번에 실행 |

분위수는 JMP와 같은 정의를 쓴다: (n+1)p 번째 위치를 선형 보간한다.

## 2. 입력

예시 입력 파일: `examples/adsl.csv` (가상 데이터, 120명)

**ADSL** — 대상자 1명이 1행

| 열 | 설명 |
|---|---|
| `USUBJID` | 대상자 번호 |
| `TRT01P` | 투여군 (다른 열 이름도 된다) |
| `AGE` 등 | 요약할 연속형 변수 |
| `SEX`, `RACE`, `AGEGR1` 등 | 요약할 범주형 변수 |

앞 2행:

| USUBJID | TRT01P | SAFFL | AGE | AGEGR1 | SEX | RACE |
|:---|:---|:---|---:|:---|:---|:---|
| EX-001 | Drug A | Y | 71 | >= 65 | F | ASIAN |
| EX-002 | Placebo | Y | 39 | < 65 | M | ASIAN |

예시에는 투여받지 않은 `Screen Failure` 3명이 들어 있다. 군 비교에서는 빼고 실행한다.

## 3. 파라미터

| 파라미터 | 설명 |
|---|---|
| `by` | 투여군 열 |
| `continuous` | 연속형 변수 목록 |
| `categorical` | 범주형 변수 목록 |

## 4. 예시

```python
import pandas as pd
from ctanalysis.demographics import demographics_distribution

adsl = pd.read_csv("examples/adsl.csv")
treated = adsl[adsl["TRT01P"] != "Screen Failure"]
res = demographics_distribution(treated, by="TRT01P", continuous=["AGE"], categorical=["SEX", "RACE", "AGEGR1"])
```

## 5. 출력

결과는 dict다. 아래 값은 예시 입력 파일로 실행한 것이다.

### `res["continuous"]["AGE"]["summary"]` — 요약 통계

| TRT01P | n_rows | n | mean | std | sem | min | q25 | median | q75 | max |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Drug A | 59 | 59 | 56.76 | 11.83 | 1.54 | 31 | 51.0 | 55 | 65.00 | 85 |
| Placebo | 58 | 58 | 55.53 | 9.64 | 1.27 | 30 | 50.5 | 55 | 61.25 | 76 |

- `n_rows`는 군의 행 수, `n`은 결측을 뺀 값의 수다.
- `sem`은 표준오차(표준편차 / √n)다.

### `res["continuous"]["AGE"]["anova"]` — 일원분산분석

| source | df | sum_sq | mean_sq | f_ratio | p_value |
|:---|---:|---:|---:|---:|---:|
| TRT01P | 1 | 44.12 | 44.12 | 0.3783 | 0.5397 |
| error | 115 | 13413.11 | 116.64 | | |
| c_total | 116 | 13457.23 | | | |

- 첫 행이 군 사이 변동, `error`가 군 내 변동, `c_total`이 전체다.
- p = 0.54로, 군 사이 평균 나이 차이는 유의하지 않다.

### `res["categorical"]["SEX"]["counts"]` — 빈도

| TRT01P | SEX | count | percent |
|:---|:---|---:|---:|
| Drug A | F | 37 | 62.7 |
| Drug A | M | 22 | 37.3 |
| Placebo | F | 26 | 44.8 |
| Placebo | M | 32 | 55.2 |

- `percent`는 군 안에서의 비율이다. 빈도가 0인 조합은 행이 없다.

### `res["categorical"]["SEX"]["tests"]` — 카이제곱 검정

| 키 | 값 | 뜻 |
|---|---:|---|
| `n` | 117 | 전체 대상자 수 |
| `df` | 1 | 자유도 = (군 수 − 1) × (범주 수 − 1) |
| `neg_loglik` | 1.892 | 모형의 −로그가능도 감소분 (가능도비 카이제곱의 절반) |
| `r2_u` | 0.0234 | 불확실성 계수 R²(U) |
| `lr_chi2` / `lr_p` | 3.785 / 0.0517 | 가능도비 카이제곱 검정 |
| `pearson_chi2` / `pearson_p` | 3.764 / 0.0524 | Pearson 카이제곱 검정 |

- p = 0.052로 0.05에 가깝다. 여성 비율이 Drug A군 62.7%, Placebo군 44.8%로 차이가 있어 보이지만 유의 수준에는 못 미친다.
- 대상자 수가 5명 미만인 칸이 많으면 카이제곱 근사가 부정확할 수 있다.

## 6. 아직 없는 것

- 그래프 (히스토그램, 막대 그래프)
- 분석 집단 필터(SAFFL 등)를 자동으로 적용하는 옵션
- Fisher 정확검정
