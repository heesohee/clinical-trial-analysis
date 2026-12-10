# Findings: 기저치 대비 변화량 표와 Shift 표

- 모듈: `src/ctanalysis/findings.py`
- 검증 방법: 수치는 JMP에서 같은 규칙으로 Join, Subset, Summary를 실행한 출력과 비교해 검증했다.
- 검증: `tests/test_findings.py` (4개 통과, JMP Clinical 19.2.1 기준, 가상 자료 600명)

| 표 | JMP와 비교한 범위 | 일치 정도 |
|---|---|---|
| 변화량 표 (검사 LB) | 군 × 검사 5종 × 방문 3회, 30행 전체 | 유효숫자 8자리 |
| 변화량 표 (활력징후 VS) | 군 × 검사 3종 × 방문 3회, 18행 전체 | 유효숫자 8자리 |
| Shift 표 (검사 LB) | 177행 전체 | 대상자 수 정확히 일치 |

기저치와 방문값을 정하는 규칙(아래 1절)은 이 프로젝트에서 정한 기본값이다. JMP 기준값도 같은 규칙으로 뽑았다. 검증이 확인하는 것은 이 규칙에 따른 계산이 정확한지이고, 규칙 자체가 옳은지는 아니다.

## 1. 기능 설명

검사나 활력징후 값이 투여 전(기저치)에 비해 얼마나 변했는지 투여군별로 요약한다.

- **변화량 표**: 방문마다 기저치 평균, 방문값 평균, 변화량의 요약 통계
- **Shift 표**: 기저치가 정상범위의 아래(LOW), 안(NORMAL), 위(HIGH) 중 어디였던 대상자가 방문 때 어디로 옮겨 갔는지 대상자 수

| 함수 | 하는 일 |
|---|---|
| `subject_visit_values(findings, adsl, prefix, by)` | 대상자 × 검사 × 방문 단위 표 (BASE, AVAL, CHG, 범주) |
| `change_from_baseline_table(values, by)` | 변화량 표 |
| `shift_table(values, by)` | Shift 표 (긴 형식) |
| `shift_matrix(shift, group, testcd, visitnum)` | Shift 표에서 하나를 골라 3×3 표로 편다 |
| `findings_summary(findings, adsl, prefix, by)` | 위 표를 한 번에 계산 |

규칙:

| 항목 | 규칙 |
|---|---|
| 분석 집단 | ADSL의 `SAFFL == "Y"` |
| 기저치 (BASE) | 대상자 × 검사별로 `--BLFL == "Y"`인 기록의 평균 |
| 방문값 (AVAL) | 대상자 × 검사 × `VISITNUM`별로 기저치가 아닌 기록의 평균. `VISITNUM`이 없는 기록은 뺀다 |
| 변화량 (CHG) | AVAL − BASE. 기저치와 방문값이 모두 있는 대상자만 쓴다 |
| 범주 | 값 < 정상 하한이면 LOW, 값 > 정상 상한이면 HIGH, 아니면 NORMAL. 한계값과 같은 값은 NORMAL |

## 2. 입력

예시 입력 파일: `examples/lb.csv`, `examples/vs.csv`, `examples/adsl.csv` (가상 데이터)

SDTM Findings 도메인(LB, VS, EG 등)을 그대로 받는다. 열 이름은 도메인 접두어로 만든다 (`prefix="LB"` → `LBTESTCD`, `LBSTRESN` …).

| 열 (LB 기준) | 설명 |
|---|---|
| `USUBJID` | 대상자 번호 |
| `LBTESTCD` | 검사 코드 |
| `LBSTRESN` | 결과값 |
| `LBSTNRLO`, `LBSTNRHI` | 정상범위 하한, 상한. 없으면 변화량 표만 나온다 |
| `LBBLFL` | 기저치 표시 (`Y`) |
| `VISITNUM` | 방문 번호 |

예시 `lb.csv`는 2,195행(117명, 검사 5종: ALT, AST, BILI, ALP, HGB), `vs.csv`는 1,316행(검사 3종: SYSBP, DIABP, HR)이다. 기저치 1회와 방문 3회(2, 3, 4)가 있다. 앞 3행:

| USUBJID | LBTESTCD | LBSTRESN | LBSTNRLO | LBSTNRHI | LBBLFL | LBDY | VISITNUM |
|:---|:---|---:|---:|---:|:---|---:|---:|
| EX-001 | ALT | 24.96 | 10 | 40 | Y | −1 | |
| EX-001 | ALT | 200.52 | 10 | 40 | | 8 | 2 |
| EX-001 | ALT | 237.18 | 10 | 40 | | 15 | 3 |

## 3. 파라미터

| 파라미터 | 기본값 | 설명 |
|---|---|---|
| `prefix` | (필수) | 도메인 접두어 (`LB`, `VS` 등) |
| `by` | `TRT01P` | 투여군 열 |
| `pop_flag` | `SAFFL` | 분석 집단 열 |

## 4. 예시

```python
import pandas as pd
from ctanalysis.findings import findings_summary, shift_matrix

adsl = pd.read_csv("examples/adsl.csv")
lb = findings_summary(pd.read_csv("examples/lb.csv"), adsl, prefix="LB")
vs = findings_summary(pd.read_csv("examples/vs.csv"), adsl, prefix="VS")

shift_matrix(lb["shift"], "Drug A", "ALT", 4)
```

## 5. 출력

결과는 dict다. 아래 값은 예시 입력 파일로 실행한 것이다.

### `lb["values"]` — 대상자 × 검사 × 방문 단위 (1,610행)

| USUBJID | TESTCD | VISITNUM | AVAL | TRT01P | BASE | NRLO | NRHI | CHG | BCAT | PCAT |
|:---|:---|---:|---:|:---|---:|---:|---:|---:|:---|:---|
| EX-001 | ALP | 2 | 84.98 | Drug A | 84.51 | 40 | 120 | 0.47 | NORMAL | NORMAL |
| EX-001 | ALP | 3 | 97.11 | Drug A | 84.51 | 40 | 120 | 12.60 | NORMAL | NORMAL |

- `BCAT`은 기저치의 범주, `PCAT`은 방문값의 범주다. 아래 두 표는 이 표를 집계한 것이다.

### `vs["change"]` — 변화량 표 (수축기 혈압)

| TRT01P | TESTCD | VISITNUM | n | base_mean | aval_mean | chg_mean | chg_std | chg_sem | chg_median | chg_min | chg_max |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Drug A | SYSBP | 2 | 51 | 138.16 | 136.18 | −1.99 | 7.10 | 0.99 | −2.36 | −14.89 | 15.73 |
| Drug A | SYSBP | 3 | 54 | 139.79 | 131.00 | −8.79 | 8.48 | 1.15 | −10.33 | −23.82 | 13.40 |
| Drug A | SYSBP | 4 | 51 | 138.50 | 126.63 | −11.86 | 8.49 | 1.19 | −12.34 | −27.24 | 6.59 |
| Placebo | SYSBP | 2 | 55 | 136.53 | 136.90 | 0.38 | 7.23 | 0.98 | 1.18 | −16.31 | 15.44 |
| Placebo | SYSBP | 3 | 52 | 137.64 | 137.08 | −0.56 | 7.60 | 1.05 | −0.37 | −22.41 | 14.23 |
| Placebo | SYSBP | 4 | 54 | 136.76 | 136.98 | 0.22 | 7.87 | 1.07 | −0.29 | −16.27 | 17.61 |

- `n`은 그 방문에 변화량이 있는 대상자 수다.
- `base_mean`은 그 방문에 값이 있는 대상자의 기저치 평균이라 방문마다 조금씩 다르다.
- Drug A군은 방문이 갈수록 수축기 혈압이 내려가고(방문 4에서 평균 −11.9), Placebo군은 거의 변하지 않는다.

### `shift_matrix(lb["shift"], "Drug A", "ALT", 4)` — Shift 표

ALT(정상범위 10~40), 방문 4. 행이 기저치, 열이 방문값이다.

Drug A군 (55명):

| 기저치 | LOW | NORMAL | HIGH |
|:---|---:|---:|---:|
| LOW | 0 | 3 | 1 |
| NORMAL | 0 | 21 | 26 |
| HIGH | 0 | 0 | 4 |

Placebo군 (47명):

| 기저치 | LOW | NORMAL | HIGH |
|:---|---:|---:|---:|
| LOW | 1 | 0 | 0 |
| NORMAL | 1 | 39 | 0 |
| HIGH | 0 | 3 | 3 |

- 대각선은 범주가 바뀌지 않은 대상자다.
- 기저치가 정상이었다가 방문 4에 정상범위 위로 올라간 대상자가 Drug A군 26명, Placebo군 0명이다.

같은 내용의 긴 형식은 `lb["shift"]`에 있다 (`TRT01P`, `TESTCD`, `VISITNUM`, `BCAT`, `PCAT`, `count`, `percent`). 대상자 수가 0인 조합은 행이 없다.

## 6. 아직 없는 것

- 기저치 정의 바꾸기 (투여 전 마지막 기록만 쓰기 등)
- 방문 대신 시험 기간 전체의 최댓값, 최솟값, 마지막 값으로 보는 Shift 표
- 군 사이 변화량 차이 검정 (Findings ANOVA)
- 상자 그림, Shift 그림, Waterfall 그림
