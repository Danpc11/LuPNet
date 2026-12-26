#!/usr/bin/env python3
"""Characteristics of the catheterised patients (Table 2 of the article), from the clinical file, which is not distributed.
Prints and writes aggregate values only (results/figures/Table2_patients.tsv).

    python3 src/table2_patients.py --clinical FILE
"""
import argparse, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import noninvasive_tool as nt


def table(path):
    P = nt.load_clinical(path); d = pd.read_excel(path) if path.endswith("xlsx") else pd.read_csv(path, sep=None, engine="python"); d.columns = [str(c).strip() for c in d.columns]
    num = lambda c: pd.to_numeric(d[c], errors="coerce"); P["age"], P["women"], P["ctd"] = num("Edad"), num("Sexo (1=F, 2=M)") == 1, num("ETC (1=si, 0= no)") == 1; P["wedge"] = num("Cuña"); P["PVR_"] = num("RVP (UW)")
    A = P[P.mPAP.notna()]; B = A[A.FVC.notna() & A.DLCO.notna()]; rows = []
    q = lambda c, n: lambda X: f"{X[c].median():.{n}f} ({X[c].quantile(.25):.{n}f}-{X[c].quantile(.75):.{n}f}) [{X[c].notna().sum()}]"
    k = lambda f: lambda X: f"{int(f(X).sum())} ({100 * f(X).mean():.0f})"
    pre = lambda X: (lambda C: f"{int(((C.mPAP > 20) & (C.wedge <= 15) & (C.PVR_ > 2)).sum())} of {len(C)}")(X.dropna(subset=["wedge", "PVR_"]))
    for name, f in (("Age, y", q("age", 0)), ("Women, n (%)", k(lambda X: X.women)), ("Connective tissue disease or autoimmune features, n (%)", k(lambda X: X.ctd)),
                    ("CT pattern, NSIP / UIP / other", lambda X: " / ".join(str(int((X.group == g).sum())) for g in ("NSIP", "UIP", "other"))), ("FVC, % predicted", q("FVC", 0)), ("DLCO, % predicted", q("DLCO", 0)),
                    ("mPAP, mmHg", q("mPAP", 0)), ("Wedge pressure, mmHg", q("wedge", 0)), ("PVR, Wood units", q("PVR_", 1)), ("mPAP > 20 mmHg, n (%)", k(lambda X: X.mPAP > 20)), ("mPAP >= 35 mmHg, n (%)", k(lambda X: X.mPAP >= 35)),
                    ("Precapillary PH, complete data", pre), ("PA diameter, mm", q("PA_diam", 0)), ("BNP, pg/mL", q("BNP", 0)), ("Echo systolic pressure, mmHg", q("sPAP_echo", 0)), ("RV fractional area change, %", q("RV_FAC", 0)),
                    ("Tricuspid S', cm/s", q("S_wave", 1)), ("RV mid-diameter, cm", q("RV_mid", 1))):
        rows.append((name, f(A), f(B)))
    return pd.DataFrame(rows, columns=["characteristic", f"catheterised (n = {len(A)})", f"with FVC and DLCO (n = {len(B)})"])


if __name__ == "__main__":
    a = argparse.ArgumentParser(); a.add_argument("--clinical", required=True); a = a.parse_args(); T = table(a.clinical)
    out = nt.output_dir(nt.load_clinical(a.clinical)); T.to_csv(os.path.join(out, "Table2_patients.tsv"), sep="\t", index=False); print(T.to_string(index=False))
