# 간독성 스크리닝 (Hy's Law Screening)

- 모듈: `src/ctanalysis/hys_law.py`
- 검증 방법: 수치는 JMP에서 같은 규칙으로 Subset, Summary, Split, Join을 실행한 출력과 비교해 검증했다.
- 검증: `tests/test_hys_law.py` (3개 통과, JMP Clinical 19.2.1 기준, 가상 자료). 대상자 585명의 검사별 최고값, 사분면, 후보 여부가 모두 일치한다.

분류 규칙과 기준값은 이 프로젝트에서 정한 기본값이다. JMP 기준값도 같은 규칙으로 뽑았다. 검증이 확인하는 것은 이 규칙에 따른 계산이 정확한지이고, 규칙 자체가 옳은지는 아니다.

## 1. 기능 설명

대상자마다 투여 시작 후 간 검사의 최고값을 정상 상한(ULN)의 배수로 구하고, 약물성 간손상이 의심되는 대상자를 찾는다. eDISH 그림과 같은 방식으로 네 사분면에 나눈다.

| 사분면 | 조건 | 뜻 |
|---|---|---|
| Hy's Law | ALT·AST ≥ 3 이고 빌리루빈 ≥ 2 | 간세포 손상과 빌리루빈 상승이 함께 있음 |
| Temple's Corollary | ALT·AST ≥ 3, 빌리루빈 < 2 | 간 효소만 상승 |
| Hyperbilirubinemia | ALT·AST < 3, 빌리루빈 ≥ 2 | 빌리루빈만 상승 |
| Normal | 그 외 | |

- **ALT·AST(AT)**: ALT 최고값과 AST 최고값 중 큰 값. 한쪽만 있으면 그 값을 쓴다.
- **Hy's Law 후보**: 사분면이 Hy's Law이고, ALP 최고값이 2 미만이거나 ALP 기록이 없는 대상자. ALP가 높으면 담즙 정체가 원인일 수 있어 뺀다.
- 최고값은 검사마다 따로 구한다. ALT·AST와 빌리루빈이 같은 시기에 올랐는지는 보지 않으므로, 후보는 개별 기록을 확인해야 한다.

| 함수 | 하는 일 |
|---|---|
| `peak_xuln(lb, adsl, by)` | 대상자별 검사 최고값 (정상 상한 배수) |
| `classify(peaks, at_cut, bili_cut, alp_cut)` | 사분면과 후보 여부 |
| `quadrant_table(subjects, by)` | 군 × 사분면 대상자 수 |
| `hys_law_screening(lb, adsl, ...)` | 위 결과를 한 번에 계산 |

## 2. 입력

예시 입력 파일: `examples/adsl.csv`, `examples/lb.csv` (가상 데이터)

**ADSL** — 대상자 1명이 1행

| 열 | 설명 |
|---|---|
| `USUBJID` | 대상자 번호 |
| `TRT01P` | 투여군 (다른 열 이름도 된다) |
| `SAFFL` | 안전성 분석 집단 여부. `Y`인 대상자만 쓴다 |

**LB** — 측정 1건이 1행

| 열 | 설명 |
|---|---|
| `USUBJID` | 대상자 번호 |
| `LBTESTCD` | 검사 코드. `ALT`, `AST`, `BILI`, `ALP`인 행만 쓴다 |
| `LBSTRESN` | 결과값 |
| `LBSTNRHI` | 정상범위 상한 |
| `LBDY` | 측정일의 시험일. 1 이상(투여 시작 후)인 행만 쓴다 |

예시 `lb.csv` 앞 2행:

| USUBJID | LBTESTCD | LBSTRESN | LBSTNRLO | LBSTNRHI | LBBLFL | LBDY | VISITNUM |
|:---|:---|---:|---:|---:|:---|---:|---:|
| EX-001 | ALT | 24.96 | 10 | 40 | Y | −1 | |
| EX-001 | ALT | 200.52 | 10 | 40 | | 8 | 2 |

## 3. 파라미터

| 파라미터 | 기본값 | 설명 |
|---|---|---|
| `by` | `TRT01P` | 투여군 열 |
| `pop_flag` | `SAFFL` | 분석 집단 열. `None`이면 전체 대상자 |
| `at_cut` | 3.0 | ALT·AST 기준 (× 정상 상한) |
| `bili_cut` | 2.0 | 빌리루빈 기준 (× 정상 상한) |
| `alp_cut` | 2.0 | ALP 기준 (× 정상 상한) |

## 4. 예시

```python
import pandas as pd
from ctanalysis.hys_law import hys_law_screening

adsl = pd.read_csv("examples/adsl.csv")
lb = pd.read_csv("examples/lb.csv")
res = hys_law_screening(lb, adsl, by="TRT01P")
```

## 5. 출력

결과는 dict다. 아래 값은 예시 입력 파일로 실행한 것이다.

### `res["quadrants"]` — 군 × 사분면 대상자 수

| TRT01P | QUADRANT | subjects | percent | hys_law_cases |
|:---|:---|---:|---:|---:|
| Drug A | Hy's Law | 3 | 5.1 | 3 |
| Drug A | Normal | 50 | 84.7 | 0 |
| Drug A | Temple's Corollary | 6 | 10.2 | 0 |
| Placebo | Normal | 58 | 100.0 | 0 |

- `subjects`는 그 사분면의 대상자 수, `percent`는 군 안에서의 비율이다.
- `hys_law_cases`는 그중 ALP 조건까지 만족한 후보 수다.
- 대상자가 없는 사분면은 행이 없다.

### `res["cases"]` — Hy's Law 후보 목록

| USUBJID | TRT01P | ALT | AST | BILI | ALP | AT | QUADRANT | HYSLAW |
|:---|:---|---:|---:|---:|---:|---:|:---|---:|
| EX-005 | Drug A | 9.56 | 3.66 | 3.07 | 0.99 | 9.56 | Hy's Law | 1 |
| EX-001 | Drug A | 6.34 | 2.83 | 3.03 | 0.81 | 6.34 | Hy's Law | 1 |
| EX-003 | Drug A | 6.70 | 4.98 | 2.33 | 0.63 | 6.70 | Hy's Law | 1 |

- `ALT`, `AST`, `BILI`, `ALP`는 투여 후 최고값을 정상 상한으로 나눈 배수다. EX-005의 ALT는 정상 상한의 9.56배까지 올랐다.
- 빌리루빈 최고값이 큰 순으로 정렬한다.

### `res["subjects"]` — 전체 대상자

`cases`와 같은 열이고, 분류한 대상자 전체(예시에서는 117명)가 들어 있다. `HYSLAW`는 후보면 1, 아니면 0이다. ALT·AST와 빌리루빈의 투여 후 기록이 모두 있는 대상자만 들어간다.

## 6. 아직 없는 것

- ALT·AST와 빌리루빈 상승의 시간 간격 조건 (예: 30일 이내)
- 기저치 대비 배수 기준
- 대상자별 시간 경과 그림
