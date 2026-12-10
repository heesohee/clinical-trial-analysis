# 이상반응 위험 리포트 (Adverse Events Risk Report)

- 모듈: `src/ctanalysis/ae_risk.py`
- 검증 방법: 수치는 JMP Contingency 플랫폼의 Fisher 정확검정, 위험도 차이, 승산비 출력과 비교해 검증했다.
- 검증: `tests/test_ae_risk.py` (4개 통과, JMP Clinical 19.2.1 기준, 가상 자료 600명의 대표용어 9개)

| 지표 | 일치 정도 |
|---|---|
| 대상자 수 | 정확히 일치 |
| 위험차와 신뢰구간 | 소수점 12자리 |
| 오즈비와 신뢰구간 | 유효숫자 10자리 |
| Fisher 정확검정 (양측, 단측 2개) | 유효숫자 8자리 |
| 상대위험과 신뢰구간 | **JMP와 비교하지 않음** |
| FDR 보정 p값 | JMP와 비교하지 않음 |

상대위험은 JMP 옵션이 범주 선택 대화상자를 띄워 스크립트로 뽑지 못했다. 상대위험 값은 두 군 비율의 나눗셈이고, 신뢰구간은 표준적인 로그 변환 방법이다.

가상 자료에는 대표용어가 9개뿐이고 한쪽 군이 0명인 용어가 없어서, 0인 칸의 처리는 JMP와 비교하지 못했다.

## 1. 기능 설명

이상반응 용어마다 시험군과 대조군의 발생 위험을 비교한다. 어떤 이상반응이 시험약에서 더 많이(또는 적게) 생기는지 찾는 표다.

| 함수 | 하는 일 |
|---|---|
| `risk_2x2(a, n1, c, n0)` | 2×2 분할표 하나의 위험 추정값. `a/n1`은 시험군, `c/n0`은 대조군의 발생 대상자 수/전체 |
| `ae_risk_report(adae, adsl, treatment, control, ...)` | 용어마다 `risk_2x2`를 계산해 한 행씩 낸다 |

출력 열 (방향은 모두 시험군 대 대조군):

| 열 | 뜻 | 계산 |
|---|---|---|
| `n_trt`, `pct_trt` | 시험군의 발생 대상자 수, 백분율 | |
| `n_ctl`, `pct_ctl` | 대조군의 발생 대상자 수, 백분율 | |
| `rd`, `rd_lo`, `rd_hi` | 위험차 | p_trt − p_ctl, Wald 신뢰구간 |
| `rr`, `rr_lo`, `rr_hi` | 상대위험 | p_trt ÷ p_ctl, 로그 변환 신뢰구간 |
| `or`, `or_lo`, `or_hi` | 오즈비 | odds_trt ÷ odds_ctl, 로그 변환 Wald 신뢰구간 |
| `fisher_p` | Fisher 정확검정 양측 p값 | |
| `fisher_greater_p` | 단측: 시험군의 위험이 더 크다 | |
| `fisher_less_p` | 단측: 시험군의 위험이 더 작다 | |
| `fisher_fdr_p` | 용어 수만큼 검정한 것을 보정한 p값 | Benjamini-Hochberg |

- TEAE와 분석 집단의 기준은 TEAE 요약과 같다 (`SAFFL == "Y"`, `AESTDY >= 1`).
- 한 대상자는 같은 용어에서 한 번만 센다.
- 한쪽 군의 발생이 0명이면 상대위험과 오즈비는 `0` 또는 `inf`가 되고 신뢰구간은 `NaN`이다.
- JMP는 방향이 반대다 (위험도 차이 = 대조군 − 시험군, 승산비 = 대조군 ÷ 시험군). 같은 값을 부호와 역수만 바꿔 표시한 것이다.

## 2. 입력

예시 입력 파일: `examples/adae.csv`, `examples/adsl.csv` (가상 데이터). TEAE 요약과 같은 파일이다.

| 파일 | 쓰는 열 |
|---|---|
| ADAE | `USUBJID`, `AEDECOD` (또는 `AEBODSYS`), `AESTDY` |
| ADSL | `USUBJID`, 투여군 열(`TRT01P`), `SAFFL` |

## 3. 파라미터

| 파라미터 | 기본값 | 설명 |
|---|---|---|
| `treatment`, `control` | (필수) | 시험군과 대조군의 이름 |
| `by` | `TRT01P` | 투여군 열 |
| `term` | `AEDECOD` | 비교 단위. `AEBODSYS`를 주면 SOC 단위 |
| `alpha` | 0.05 | 1 − 신뢰수준 |

## 4. 예시

```python
import pandas as pd
from ctanalysis.ae_risk import ae_risk_report

adae = pd.read_csv("examples/adae.csv")
adsl = pd.read_csv("examples/adsl.csv")
res = ae_risk_report(adae, adsl, treatment="Drug A", control="Placebo")
res.sort_values("fisher_p")
```

## 5. 출력

9행 18열의 DataFrame. 아래는 예시 입력 파일로 실행해 p값 순으로 정렬한 것이다 (일부 열).

| AEDECOD | n_trt | pct_trt | n_ctl | pct_ctl | rd | rr (95% CI) | fisher_p | fisher_fdr_p |
|:---|---:|---:|---:|---:|---:|:---|---:|---:|
| Hypertension | 1 | 1.7 | 12 | 20.7 | −0.190 | 0.08 (0.01, 0.61) | 0.001 | 0.009 |
| Dizziness | 16 | 27.1 | 4 | 6.9 | 0.202 | 3.93 (1.40, 11.06) | 0.006 | 0.027 |
| Hypotension | 9 | 15.3 | 3 | 5.2 | 0.101 | 2.95 (0.84, 10.35) | 0.125 | 0.344 |
| Fatigue | 4 | 6.8 | 9 | 15.5 | −0.087 | 0.44 (0.14, 1.34) | 0.153 | 0.344 |
| Rash | 9 | 15.3 | 4 | 6.9 | 0.084 | 2.21 (0.72, 6.78) | 0.239 | 0.430 |

읽는 법:

- **위험차 > 0, 상대위험 > 1**: 시험군에서 더 많이 생긴다. 어지러움(Dizziness)은 Drug A군 27.1%, Placebo군 6.9%로 3.9배다.
- **위험차 < 0, 상대위험 < 1**: 시험군에서 덜 생긴다. 고혈압(Hypertension)은 0.08배다.
- **신뢰구간**: 위험차는 0을, 상대위험과 오즈비는 1을 포함하지 않으면 유의하다. 저혈압(Hypotension)은 2.95배지만 신뢰구간이 1을 포함해 유의하지 않다.
- **`fisher_p`와 `fisher_fdr_p`**: 용어를 여러 개 한꺼번에 검정하므로 보정 p값을 함께 본다. 예시에서 p < 0.05인 용어는 2개이고 보정 후에도 2개다.

## 6. 아직 없는 것

- Volcano 그림
- 위험차의 다른 신뢰구간 방법 (Newcombe 등), 0인 칸의 연속성 보정
- 3개 이상 투여군의 쌍별 비교 (지금은 시험군 1개와 대조군 1개만 비교)
- 발생률(인-시간 기준) 비교
