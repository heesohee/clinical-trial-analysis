"""예시 입력 파일을 만든다 (가상 데이터, 난수 시드 고정).

실행: python3 examples/make_examples.py              → examples/ 에 대상자 120명
      python3 examples/make_examples.py 폴더 600      → 지정한 폴더에 대상자 600명 (JMP 비교 검증용 tests/data)
결과: adsl, adae, lb, vs, ds, ex, adtte, tr, pc (.csv)

실제 임상시험 자료가 아니다. 각 도구가 요구하는 열만 담은 최소 형식이며,
CDISC ADaM/SDTM 열 이름을 따른다.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd


def build(out: Path, n: int = 120) -> None:
    """대상자 n명의 가상 자료를 out 폴더에 만든다. n이 같으면 항상 같은 파일이 나온다."""
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(20261112)

    # ---------- ADSL: 대상자 1명이 1행 ----------
    N = n
    arm = np.array(["Drug A", "Placebo"])[np.arange(N) % 2]
    age = rng.normal(55, 12, N).round().clip(20, 85).astype(int)
    adsl = pd.DataFrame(
        {
            "USUBJID": [f"EX-{i:03d}" for i in range(1, N + 1)],
            "TRT01P": arm,
            "SAFFL": "Y",
            "AGE": age,
            "AGEGR1": np.where(age < 65, "< 65", ">= 65"),
            "SEX": rng.choice(["F", "M"], N, p=[0.55, 0.45]),
            "RACE": rng.choice(["ASIAN", "WHITE", "BLACK OR AFRICAN AMERICAN", "OTHER"], N, p=[0.5, 0.35, 0.1, 0.05]),
        }
    )
    # 투여받지 않은 대상자 3명
    adsl.loc[adsl.index[-max(3, n // 40):], ["TRT01P", "SAFFL"]] = ["Screen Failure", "N"]
    safety = adsl[adsl["SAFFL"] == "Y"]

    # ---------- ADAE: 이상반응 1건이 1행 ----------
    # (대표용어, 기관계 분류, Drug A 발생 확률, Placebo 발생 확률)
    TERMS = [
        ("Headache", "NERVOUS SYSTEM DISORDERS", 0.30, 0.28),
        ("Dizziness", "NERVOUS SYSTEM DISORDERS", 0.25, 0.10),
        ("Nausea", "GASTROINTESTINAL DISORDERS", 0.35, 0.15),
        ("Diarrhoea", "GASTROINTESTINAL DISORDERS", 0.15, 0.14),
        ("Hypotension", "VASCULAR DISORDERS", 0.22, 0.06),
        ("Hypertension", "VASCULAR DISORDERS", 0.05, 0.18),
        ("Rash", "SKIN AND SUBCUTANEOUS TISSUE DISORDERS", 0.12, 0.05),
        ("Fatigue", "GENERAL DISORDERS AND ADMINISTRATION SITE CONDITIONS", 0.20, 0.18),
        ("ALT increased", "INVESTIGATIONS", 0.10, 0.03),
    ]
    rows = []
    for sid, trt in zip(safety["USUBJID"], safety["TRT01P"]):
        for pt, soc, p_drug, p_pbo in TERMS:
            if rng.random() >= (p_drug if trt == "Drug A" else p_pbo):
                continue
            for _ in range(1 + (rng.random() < 0.25)):  # 일부는 같은 용어가 두 번
                sev = rng.choice(["MILD", "MODERATE", "SEVERE"], p=[0.6, 0.3, 0.1])
                rows.append(
                    {
                        "USUBJID": sid,
                        "AEDECOD": pt,
                        "AEBODSYS": soc,
                        "AESEV": sev,
                        "AESER": "Y" if sev == "SEVERE" and rng.random() < 0.5 else "N",
                        "AEREL": rng.choice(
                            ["NOT RELATED", "UNLIKELY RELATED", "POSSIBLY RELATED", "RELATED"],
                            p=[0.4, 0.2, 0.25, 0.15] if trt == "Drug A" else [0.6, 0.25, 0.1, 0.05],
                        ),
                        "AEACN": rng.choice(["DOSE NOT CHANGED", "DOSE MODIFIED", "DRUG WITHDRAWN"], p=[0.8, 0.12, 0.08]),
                        "AEOUT": rng.choice(["RECOVERED/RESOLVED", "RECOVERING/RESOLVING", "NOT RECOVERED/NOT RESOLVED"], p=[0.8, 0.15, 0.05]),
                        "AESTDY": int(rng.choice([-3, -1] + list(range(1, 29)))),  # 음수는 투여 전 시작
                    }
                )
    adae = pd.DataFrame(rows)
    # 중대한 이상반응의 일부는 사망으로 이어진 것으로 둔다 (위 값들이 바뀌지 않게 난수 생성기를 따로 쓴다)
    rng6 = np.random.default_rng(20261117)
    serious = adae.index[adae["AESER"] == "Y"]
    adae.loc[serious[rng6.random(len(serious)) < 0.15], "AEOUT"] = "FATAL"

    # ---------- LB, VS: 측정 1건이 1행 ----------
    VISITS = [(None, -1, "Y"), (2, 8, ""), (3, 15, ""), (4, 29, "")]  # (VISITNUM, 시험일, 기저치 표시)


    def findings(prefix: str, tests: list[tuple]) -> pd.DataFrame:
        """tests: (코드, 평균, 표준편차, 하한, 상한, Drug A의 방문당 변화)"""
        out = []
        for sid, trt in zip(safety["USUBJID"], safety["TRT01P"]):
            for code, mean, sd, lo, hi, drift in tests:
                level = rng.normal(mean, sd)
                for k, (visit, day, blfl) in enumerate(VISITS):
                    if visit is not None and rng.random() < 0.08:  # 방문 누락
                        continue
                    value = level + rng.normal(0, sd * 0.4) + (drift * k if trt == "Drug A" else 0)
                    row = {"USUBJID": sid, f"{prefix}TESTCD": code, f"{prefix}STRESN": round(max(value, 0.05), 2)}
                    if lo is not None:
                        row |= {f"{prefix}STNRLO": lo, f"{prefix}STNRHI": hi}
                    row |= {f"{prefix}BLFL": blfl, f"{prefix}DY": day, "VISITNUM": visit}
                    out.append(row)
        return pd.DataFrame(out)


    lb = findings(
        "LB",
        [
            ("ALT", 28, 9, 10, 40, 4),
            ("AST", 26, 8, 10, 40, 3),
            ("BILI", 0.7, 0.2, 0.2, 1.2, 0.03),
            ("ALP", 80, 20, 40, 120, 1),
            ("HGB", 13.5, 1.3, 11.5, 17.5, -0.3),
        ],
    )
    # 간독성 스크리닝 예시용: 몇 명의 투여 후 값을 크게 올린다 (ALT·AST·빌리루빈, 일부는 ALT·AST만)
    post = lb["LBDY"] >= 1
    ids = safety.loc[safety["TRT01P"] == "Drug A", "USUBJID"].to_numpy()
    for sid in ids[:3]:
        lb.loc[post & (lb["USUBJID"] == sid) & lb["LBTESTCD"].isin(["ALT", "AST"]), "LBSTRESN"] *= 6
        lb.loc[post & (lb["USUBJID"] == sid) & (lb["LBTESTCD"] == "BILI"), "LBSTRESN"] *= 4
    for sid in ids[3:9]:
        lb.loc[post & (lb["USUBJID"] == sid) & lb["LBTESTCD"].isin(["ALT", "AST"]), "LBSTRESN"] *= 4
    lb["LBSTRESN"] = lb["LBSTRESN"].round(2)

    vs = findings(
        "VS",
        [
            ("SYSBP", 135, 14, None, None, -4),
            ("DIABP", 82, 9, None, None, -2),
            ("HR", 74, 9, None, None, 1),
        ],
    )

    for name, df in [("adsl", adsl), ("adae", adae), ("lb", lb), ("vs", vs)]:
        df.to_csv(out / f"{name}.csv", index=False)
        print(f"{name}.csv: {len(df)}행 {df.shape[1]}열")

    # ---------- DS, EX: 시험 종료 기록과 투여 기록 ----------
    # 위 파일들의 값이 바뀌지 않도록 난수 생성기를 따로 쓴다.
    rng2 = np.random.default_rng(20261113)
    ds_rows, ex_rows = [], []
    for sid, trt, saf in zip(adsl["USUBJID"], adsl["TRT01P"], adsl["SAFFL"]):
        if saf != "Y":
            ds_rows.append({"USUBJID": sid, "DSCAT": "DISPOSITION EVENT", "DSDECOD": "SCREEN FAILURE", "DSSTDY": -1})
            continue
        p = [0.78, 0.12, 0.06, 0.04] if trt == "Drug A" else [0.86, 0.04, 0.06, 0.04]
        reason = rng2.choice(["COMPLETED", "ADVERSE EVENT", "WITHDRAWAL BY SUBJECT", "LOST TO FOLLOW-UP"], p=p)
        last = 28 if reason == "COMPLETED" else int(rng2.integers(3, 27))
        ds_rows.append({"USUBJID": sid, "DSCAT": "DISPOSITION EVENT", "DSDECOD": reason, "DSSTDY": last + 1})
        # 투여 기록: 대부분 한 구간, 일부는 중간에 용량을 줄인다
        dose = 0 if trt == "Placebo" else 100
        if last > 10 and rng2.random() < 0.25:
            cut = int(rng2.integers(5, last - 2))
            spans = [(1, cut, dose), (cut + 1, last, dose // 2)]
        else:
            spans = [(1, last, dose)]
        for start, end, d in spans:
            ex_rows.append({"USUBJID": sid, "EXTRT": trt, "EXDOSE": d, "EXDOSU": "mg", "EXSTDY": start, "EXENDY": end})

    for name, df in [("ds", pd.DataFrame(ds_rows)), ("ex", pd.DataFrame(ex_rows))]:
        df.to_csv(out / f"{name}.csv", index=False)
        print(f"{name}.csv: {len(df)}행 {df.shape[1]}열")

    # ---------- ADTTE: 사건 발생 시간 (대상자 1명이 1행) ----------
    rng3 = np.random.default_rng(20261114)
    tte_rows = []
    for sid, trt in zip(safety["USUBJID"], safety["TRT01P"]):
        event_day = rng3.exponential(260 if trt == "Drug A" else 150)  # Drug A가 사건이 늦게 생긴다
        follow_up = rng3.uniform(120, 365)                              # 추적 관찰 기간
        happened = event_day <= follow_up
        tte_rows.append({
            "USUBJID": sid, "TRTP": trt, "PARAMCD": "PFS", "PARAM": "Progression-Free Survival (days)",
            "AVAL": int(np.ceil(min(event_day, follow_up))), "CNSR": 0 if happened else 1,
        })
    adtte = pd.DataFrame(tte_rows)
    adtte.to_csv(out / "adtte.csv", index=False)
    print(f"adtte.csv: {len(adtte)}행 {adtte.shape[1]}열")

    # ---------- PC: 혈중 약물 농도 (측정 1건이 1행) ----------
    # Drug A군 24명, 100 mg 1회 경구 투여 후 0~24시간. 1구획 흡수 모형에 측정 오차를 더했다.
    rng4 = np.random.default_rng(20261115)
    TIMES = [0, 0.5, 1, 2, 3, 4, 6, 8, 12, 24]
    pc_rows = []
    for sid in safety.loc[safety["TRT01P"] == "Drug A", "USUBJID"].head(n // 5):
        ka, ke, vd = rng4.lognormal(np.log(1.2), 0.3), rng4.lognormal(np.log(0.12), 0.25), rng4.lognormal(np.log(40), 0.2)
        for t in TIMES:
            true = 100 / vd * ka / (ka - ke) * (np.exp(-ke * t) - np.exp(-ka * t))
            value = 0.0 if t == 0 else round(float(true * rng4.lognormal(0, 0.08)), 3)
            pc_rows.append({"USUBJID": sid, "PCTESTCD": "DRUGA", "PCSTRESN": value, "PCSTRESU": "mg/L", "PCTPTNUM": t})
    pc = pd.DataFrame(pc_rows)
    pc.to_csv(out / "pc.csv", index=False)
    print(f"pc.csv: {len(pc)}행 {pc.shape[1]}열")

    # ---------- TR: 종양 크기 측정 (대상자 × 방문이 1행) ----------
    # 표적 병변 지름의 합(mm). 기저치 1회와 6주 간격 방문 최대 4회. 진행(PD)으로 판정되면 그 뒤 방문은 없다.
    rng5 = np.random.default_rng(20261116)
    tr_rows = []
    for sid, trt in list(zip(safety["USUBJID"], safety["TRT01P"]))[: n * 2 // 3]:
        base = float(np.round(rng5.uniform(30, 120)))
        tr_rows.append({"USUBJID": sid, "TRTESTCD": "SUMDIAM", "TRSTRESN": base, "TRBLFL": "Y",
                        "VISITNUM": 1, "TRDY": -7, "NEWLFL": "N"})
        # 방문마다 크기가 변하는 비율. Drug A는 줄어드는 대상자가 많다.
        rate = rng5.normal(-0.22, 0.25) if trt == "Drug A" else rng5.normal(0.08, 0.15)
        size, nadir = base, base
        for k in range(int(rng5.choice([0, 2, 3, 4, 4, 4]))):  # 0이면 기저치 뒤 평가 없음
            size = max(0.0, float(np.round(size * (1 + rate + rng5.normal(0, 0.06)))))
            if size < 5:
                size = 0.0  # 병변 소실
            new = "Y" if rng5.random() < (0.03 if trt == "Drug A" else 0.10) else "N"
            tr_rows.append({"USUBJID": sid, "TRTESTCD": "SUMDIAM", "TRSTRESN": size, "TRBLFL": "",
                            "VISITNUM": k + 2, "TRDY": 42 * (k + 1), "NEWLFL": new})
            if new == "Y" or (size >= nadir * 1.2 and size - nadir >= 5):
                break
            nadir = min(nadir, size)
    tr = pd.DataFrame(tr_rows)
    tr.to_csv(out / "tr.csv", index=False)
    print(f"tr.csv: {len(tr)}행 {tr.shape[1]}열")


if __name__ == "__main__":
    if len(sys.argv) == 3:
        build(Path(sys.argv[1]), int(sys.argv[2]))
    else:
        build(Path(__file__).resolve().parent)
