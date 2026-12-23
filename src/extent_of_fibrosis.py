#!/usr/bin/env python3
"""Lung lost, FVC and DLCO of the simulated cases with and without PH (mPAP > 20 mmHg), by location of the lesion (table S31).
All stages: 200 cases plus the 60 of advanced disease. FVC 50-90%: the 200 cases, as in table S25.

    python3 src/extent_of_fibrosis.py
"""
import os, sys
import pandas as pd
from scipy.stats import mannwhitneyu
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cohort_io import cases, final_visits, last_visit
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); F = os.path.join(ROOT, "results", "ph_cohorts")
SETS = {"Diffuse": ("big2", "adv2"), "Mixed": ("big2_mix50", "adv2_mix50"), "Spreading": ("big2_field", "adv2_field"), "Scar only": ("big2_scar",)}
rows = []
for name, tags in SETS.items():
    L = []
    for t in tags:
        v = final_visits(F, t); lost = {i: 100 * (1 - last_visit(d)[1].healthy) for i, d in cases(F, t)}; v["lost"] = v.case.map(lost); v["tag"] = t; L.append(v)
    D = pd.concat(L, ignore_index=True)
    for lab, d in (("all stages", D), ("FVC 50-90%", D[(D.FVC >= 50) & (D.FVC <= 90) & (D.tag == tags[0])])):
        a, b = d[d.mPAP > 20], d[d.mPAP <= 20]; r = dict(location=name, cases=lab, n_PH=len(a), n_no_PH=len(b))
        for k in ("lost", "FVC", "DLCO"): r.update({f"{k}_PH": a[k].mean(), f"{k}_no_PH": b[k].mean(), f"{k}_P": mannwhitneyu(a[k], b[k]).pvalue if len(a) and len(b) else float("nan")})
        rows.append(r)
T = pd.DataFrame(rows); T.round(6).to_csv(os.path.join(ROOT, "results", "figures", "TableS31_extent_of_fibrosis.tsv"), sep="\t", index=False); print(T.round(3).to_string(index=False))
