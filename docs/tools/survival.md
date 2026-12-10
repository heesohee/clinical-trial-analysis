# 생존분석 (Survival Analysis)

- 모듈: `src/ctanalysis/survival.py`
- 검증 방법: JMP의 Survival 플랫폼(Kaplan-Meier, 군 간 검정)과 Fit Model의 Proportional Hazard(Cox 모형) 출력과 비교했다.
- 검증: `tests/test_survival.py` (6개 통과, JMP Clinical 19.2.1 기준, 가상 자료 585명)

| 항목 | JMP와 비교한 범위 | 일치 정도 |
|---|---|---|
| 시점별 생존율, 표준오차, 사건·중도절단·위험 대상자 수 | 두 군의 모든 시점 | 유효숫자 9자리 이상 |
| 생존율 신뢰구간 | 두 군의 모든 시점 | 유효숫자 8자리 |
| 사건 수, 중도절단 수, 평균, 평균의 표준오차 | 두 군과 전체 | 유효숫자 10자리 |
| 중앙값과 신뢰구간, 25%·75% 분위 시간 | 두 군과 전체 | 정확히 일치 |
| Log-rank, Wilcoxon 검정 | 카이제곱, 자유도, p값 | 유효숫자 9자리 |
| Cox 모형 | 로그 위험비, 표준오차, 로그가능도, 가능도비·Wald 검정 | 유효숫자 6자리 이상 |

위험비의 신뢰구간은 JMP와 방법이 다르다. 이 모듈은 Wald 신뢰구간을, JMP는 가능도 기반 신뢰구간을 낸다. 그래서 신뢰구간은 비교하지 않았다.

## 1. 기능 설명

사건(사망, 질병 진행 등)이 생기기까지의 시간을 군별로 추정하고 비교한다. 관찰이 끝날 때까지 사건이 생기지 않은 대상자(중도절단)도 그때까지의 정보를 반영한다.

| 함수 | 하는 일 |
|---|---|
| `km_table(time, event)` | Kaplan-Meier 추정표 (시점별 생존율, 표준오차, 신뢰구간) |
| `km_summary(km)` | 사건 수, 평균, 중앙값과 신뢰구간, 분위 시간 |
| `group_tests(time, event, group)` | Log-rank, Wilcoxon 검정 |
| `cox_model(time, event, group, control)` | 대조군 대비 위험비 |
| `survival_analysis(adtte, by, control)` | 위 결과를 한 번에 계산 |

계산 방법:

| 항목 | 방법 |
|---|---|
| 생존율 | Kaplan-Meier (승법 극한) 추정 |
| 표준오차 | Greenwood 공식 |
| 생존율 신뢰구간 | logit 변환 |
| 평균 | 마지막 사건 시점까지의 생존곡선 아래 넓이 (제한 평균) |
| 중앙값 | 생존율이 처음 0.5 이하가 되는 시점. 정확히 0.5이면 그 시점과 다음 사건 시점의 평균 |
| 중앙값 신뢰구간 | log(−log) 변환 신뢰 한계가 0.5를 지나는 시점 |
| Wilcoxon 검정 | Gehan-Breslow 가중 (위험 대상자 수로 가중) |
| Cox 모형 | 부분 가능도, 동점은 Breslow 방법 |

## 2. 입력

예시 입력 파일: `examples/adtte.csv` (가상 데이터)

**ADTTE** — 대상자 1명이 1행 (평가변수가 여러 개면 대상자 × 평가변수가 1행)

| 열 | 설명 |
|---|---|
| `USUBJID` | 대상자 번호 |
| `TRTP` | 투여군 (다른 열 이름도 된다) |
| `AVAL` | 사건 발생 또는 관찰 종료까지의 시간 |
| `CNSR` | 중도절단 표시. 0 = 사건 발생, 그 외 = 사건 없이 관찰 종료 |
| `PARAMCD` | 평가변수 코드 (선택). 여러 개면 하나를 골라 분석한다 |

예시 `adtte.csv` 앞 2행:

| USUBJID | TRTP | PARAMCD | PARAM | AVAL | CNSR |
|:---|:---|:---|:---|---:|---:|
| EX-001 | Drug A | PFS | Progression-Free Survival (days) | 161 | 1 |
| EX-002 | Placebo | PFS | Progression-Free Survival (days) | 46 | 0 |

EX-001은 161일까지 사건 없이 관찰이 끝났고, EX-002는 46일에 사건이 생겼다.

## 3. 파라미터

| 파라미터 | 기본값 | 설명 |
|---|---|---|
| `by` | `TRTP` | 투여군 열 |
| `time` | `AVAL` | 시간 열 |
| `censor` | `CNSR` | 중도절단 표시 열 |
| `control` | 이름순 마지막 군 | 위험비의 기준이 되는 대조군 |
| `alpha` | 0.05 | 1 − 신뢰수준 |

## 4. 예시

```python
import pandas as pd
from ctanalysis.survival import survival_analysis

adtte = pd.read_csv("examples/adtte.csv")
res = survival_analysis(adtte, by="TRTP", control="Placebo")
```

## 5. 출력

결과는 dict다. 아래 값은 예시 입력 파일로 실행한 것이다.

### `res["summary"]` — 군별 요약

| TRTP | n | events | censored | mean | mean_se | median | median_lower | median_upper | q25 | q75 |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Drug A | 59 | 31 | 28 | 205.35 | 14.15 | 227 | 168 | 270 | 134 | 315 |
| Placebo | 58 | 45 | 13 | 125.35 | 12.66 | 100 | 75 | 143 | 46 | 233 |
| 전체 | 117 | 76 | 41 | 168.08 | 10.39 | 153 | 134 | 221 | 75 | 270 |

- `events`는 사건을 겪은 대상자 수, `censored`는 사건 없이 관찰이 끝난 대상자 수다.
- `median`은 절반이 사건을 겪은 시점이다. Drug A군 227일, Placebo군 100일이다.
- `q25`, `q75`는 25%, 75%가 사건을 겪은 시점이다.
- 사건이 그 비율에 못 미치면 값이 비어 있다.
- `mean`은 마지막 사건 시점까지만 계산해서 실제보다 작게 나올 수 있다.

### `res["tests"]` — 군 간 검정

| test | chi2 | df | p_value |
|:---|---:|---:|---:|
| logrank | 12.10 | 1 | 0.0005 |
| wilcoxon | 15.01 | 1 | 0.0001 |

- p값이 0.05보다 작으면 두 군의 생존곡선이 다르다고 본다.
- Log-rank는 전체 기간을 고르게, Wilcoxon은 초기 차이를 더 크게 반영한다.

### `res["cox"]` — Cox 모형

`res["cox"]["hazard_ratios"]`:

| group | control | log_hr | std_err | hr | hr_lower | hr_upper | p_value |
|:---|:---|---:|---:|---:|---:|---:|---:|
| Drug A | Placebo | −0.798 | 0.236 | 0.450 | 0.284 | 0.715 | 0.0007 |

- `hr`(위험비)이 0.45이므로 Drug A군의 사건 위험이 Placebo군보다 55% 낮다.
- 신뢰구간(0.284~0.715)이 1을 포함하지 않아 차이가 유의하다.
- 그 밖에 `neg_loglik`, `neg_loglik_null`, `lr_chi2`, `lr_p`, `wald_chi2`, `wald_p`, `df`가 들어 있다.

### `res["curves"]` — 시점별 생존율

| TRTP | time | at_risk | events | censored | survival | std_err | lower | upper |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| Drug A | 14 | 59 | 1 | 0 | 0.9831 | 0.0168 | 0.8893 | 0.9976 |
| Drug A | 17 | 58 | 2 | 0 | 0.9492 | 0.0286 | 0.8539 | 0.9835 |

- 관찰된 시점마다 한 행이다. 생존곡선은 이 표의 `time`과 `survival`로 그린다.

## 6. 아직 없는 것

- 층화 분석, 공변량을 넣은 Cox 모형
- 비례위험 가정 점검
- 위험비의 가능도 기반 신뢰구간 (JMP 방식)
- 위험 대상자 수 표가 붙은 생존곡선 그림
