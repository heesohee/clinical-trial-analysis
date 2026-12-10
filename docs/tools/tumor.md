# 종양 반응 (Tumor Response)

- 모듈: `src/ctanalysis/tumor.py`
- 검증 방법: 가상 자료(`tests/data/tr.csv`, 400명)로 검증했다.
- 검증: `tests/test_tumor.py` (11개 통과)

| 항목 | 확인 방법 | 결과 |
|---|---|---|
| 방문별 판정 규칙 (CR, PR, SD, PD) | 손으로 계산한 예 6개 | 일치 |
| 최고 반응은 첫 진행까지만 본다 | 손으로 계산한 예 1개 | 일치 |
| 반응률의 정확 신뢰구간 | 알려진 값 1개 | 일치 |
| 대상자별 기저치, 평가 방문 수, 최대 감소율 | JMP의 Summary와 수식 열 (332명) | 일치 |
| 군 × 최고 반응 대상자 수 | JMP의 Summary | 일치 |
| ORR 비교: Fisher 정확검정, 위험차, 오즈비 | JMP의 Contingency | 일치 |

**판정 규칙은 JMP와 비교하지 않았다.** JMP가 계산한 것은 Python이 판정한 최고 반응을 받아서 센 집계와 검정이다. 실제 종양 자료로 쓰기 전에 판정 결과를 표본으로 확인하는 것이 좋다.

## 1. 기능 설명

종양 크기(표적 병변 지름의 합)가 투여 전에 비해 얼마나 변했는지로 반응을 판정하고, 군별 반응률을 비교한다. 판정 규칙은 RECIST 1.1의 표적 병변 기준을 따른다.

방문별 판정 (위에서부터 먼저 해당하는 것):

| 판정 | 조건 |
|---|---|
| PD (진행) | 새 병변이 있거나, 지름 합이 그때까지의 최솟값보다 20% 이상이면서 5 mm 이상 증가 |
| CR (완전 반응) | 지름 합이 0 |
| PR (부분 반응) | 기저치보다 30% 이상 감소 |
| SD (안정) | 그 외 |

- **최고 반응 (BOR)**: 첫 PD 방문까지의 판정 중 가장 좋은 것 (CR > PR > SD > PD). 기저치 뒤 평가가 없으면 NE(평가 불가).
- **ORR (객관적 반응률)**: (CR + PR) ÷ 전체. **DCR (질병 조절률)**: (CR + PR + SD) ÷ 전체. 분모에는 NE도 들어간다.
- **신뢰구간**: Clopper-Pearson 정확 방법.
- **군 간 비교**: 두 군일 때 ORR의 위험차, 상대위험, 오즈비, Fisher 정확검정.

단순화한 부분: 비표적 병변, 림프절의 단축 기준, 다음 방문에서의 반응 확정은 다루지 않는다.

## 2. 입력

예시 입력 파일: `examples/tr.csv`, `examples/adsl.csv` (가상 데이터)

**TR** — 대상자 × 방문이 1행

| 열 | 설명 |
|---|---|
| `USUBJID` | 대상자 번호 |
| `TRSTRESN` | 표적 병변 지름의 합 (mm) |
| `TRBLFL` | 기저치 표시. 투여 전 측정이면 `Y` |
| `VISITNUM` | 방문 번호. 이 순서대로 판정한다 |
| `NEWLFL` | 그 방문에서 새 병변이 발견됐으면 `Y` (선택) |

**ADSL** — 대상자 1명이 1행: `USUBJID`, 투여군 열(`TRT01P`)

예시 `tr.csv` 앞 3행:

| USUBJID | TRTESTCD | TRSTRESN | TRBLFL | VISITNUM | TRDY | NEWLFL |
|:---|:---|---:|:---|---:|---:|:---|
| EX-001 | SUMDIAM | 48 | Y | 1 | −7 | N |
| EX-001 | SUMDIAM | 44 | | 2 | 42 | N |
| EX-001 | SUMDIAM | 41 | | 3 | 84 | N |

예시는 80명(군별 40명)이고, 기저치 1회와 6주 간격 방문 최대 4회다.

## 3. 파라미터

| 파라미터 | 기본값 | 설명 |
|---|---|---|
| `by` | `TRT01P` | 투여군 열 |
| `control` | 이름순 마지막 군 | 비교의 기준이 되는 대조군 |
| `pr_cut` | 30 | 부분 반응 기준 (기저치 대비 % 감소) |
| `pd_cut` | 20 | 진행 기준 (이전 최솟값 대비 % 증가) |
| `pd_abs` | 5 | 진행으로 보는 최소 증가량 (mm) |
| `alpha` | 0.05 | 1 − 신뢰수준 |

## 4. 예시

```python
import pandas as pd
from ctanalysis.tumor import tumor_response

tr = pd.read_csv("examples/tr.csv")
adsl = pd.read_csv("examples/adsl.csv")
res = tumor_response(tr, adsl, by="TRT01P", control="Placebo")
```

## 5. 출력

결과는 dict다. 아래 값은 예시 입력 파일로 실행한 것이다.

### `res["rates"]` — 군별 반응률

| TRT01P | rate | responders | n_subjects | percent | lower | upper |
|:---|:---|---:|---:|---:|---:|---:|
| Drug A | ORR | 21 | 40 | 52.5 | 36.1 | 68.5 |
| Drug A | DCR | 34 | 40 | 85.0 | 70.2 | 94.3 |
| Placebo | ORR | 3 | 40 | 7.5 | 1.6 | 20.4 |
| Placebo | DCR | 17 | 40 | 42.5 | 27.0 | 59.1 |

- `percent`가 반응률, `lower`와 `upper`가 95% 신뢰구간(%)이다.

### `res["comparison"]` — ORR의 군 간 비교

Drug A 대 Placebo: 위험차 0.45 (0.275~0.625), 상대위험 7.0, 오즈비 13.6, Fisher p = 0.000017. 열 구성은 AE 위험 리포트와 같다.

### `res["counts"]` — 최고 반응 분포

| TRT01P | BOR | subjects | percent |
|:---|:---|---:|---:|
| Drug A | PR | 21 | 52.5 |
| Drug A | SD | 13 | 32.5 |
| Drug A | NE | 6 | 15.0 |
| Placebo | PR | 3 | 7.5 |
| Placebo | SD | 14 | 35.0 |
| Placebo | PD | 16 | 40.0 |
| Placebo | NE | 7 | 17.5 |

### `res["subjects"]` — 대상자별 최고 반응

| USUBJID | TRT01P | BASE | n_visits | BOR | best_pchg |
|:---|:---|---:|---:|:---|---:|
| EX-001 | Drug A | 48 | 4 | PR | −31.2 |
| EX-002 | Placebo | 50 | 2 | SD | −8.0 |

- `best_pchg`는 기저치 대비 가장 많이 줄었을 때의 변화율(%)이다. Waterfall 그림은 이 값을 그린다.

### `res["visits"]` — 방문별 판정

| USUBJID | TRT01P | VISITNUM | BASE | AVAL | PCHG | NADIR | NEW_LESION | RESP |
|:---|:---|---:|---:|---:|---:|---:|:---|:---|
| EX-001 | Drug A | 2 | 48 | 44 | −8.3 | 48 | N | SD |
| EX-001 | Drug A | 5 | 48 | 33 | −31.2 | 36 | N | PR |

- `NADIR`는 그 방문 전까지 가장 작았던 값으로, 진행 판정의 기준이다.

## 6. 아직 없는 것

- 반응 확정 (4주 이상 간격의 다음 평가에서 재확인)
- 비표적 병변과 전체 반응의 통합 판정
- 반응 지속 기간, 대상자별 시간 경과 그림 (Swimmer 그림)
