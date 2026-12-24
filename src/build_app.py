#!/usr/bin/env python3
"""Build index.html (the PH-IPF calculator) from results/ph_calculator.json and data/virtual_ph_cohort.tsv.

    python3 src/fit_calculator.py && python3 src/validate_calculator.py && python3 src/build_app.py
"""
import json, os
import pandas as pd
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
C = json.load(open(os.path.join(ROOT, "results", "ph_calculator.json")))
V = pd.read_csv(os.path.join(ROOT, "data", "virtual_ph_cohort.tsv"), sep="\t")
pts = [[round(r.FVC, 1), round(r.DLCO, 1), round(r.mPAP, 1), int(r.vasculopathy)] for r in V.itertuples()]
t = open(os.path.join(ROOT, "src", "app_template.html"), encoding="utf-8").read()
# the figures quoted in the page are those of validate_calculator.py, never typed by hand
VAL = pd.read_csv(os.path.join(ROOT, "data", "calculator_validation.tsv"), sep="\t").set_index("inputs")
order = ["FVC + DLCO", "+ SpO2", "+ A-a gradient", "+ echo sPAP", "+ PA diameter", "+ compact set", "+ all"]
a, v, m = ([f"{VAL.loc[k, c]:.{d}f}" for k in order] for c, d in (("AUC_PH", 2), ("AUC_vasculopathy", 2), ("MAE_mPAP", 1)))
VALIDATION = (f"In simulated cases held out from the reference set, the area under the ROC curve for PH was {a[0]} with FVC and DLCO, {a[1]} with SpO₂, "
              f"{a[2]} with the alveolar–arterial gradient, {a[3]} with echocardiographic pressure, {a[4]} with pulmonary artery diameter, {a[5]} with diameter, BNP, S′ and RV mid-diameter, "
              f"and {a[6]} with every input; for relevant vasculopathy, {v[0]}, {v[1]}, {v[2]}, {v[3]}, {v[4]}, {v[5]} and {v[6]}. The mean error of the estimated mPAP fell from {m[0]} to {m[6]} mmHg.")
PAT = pd.read_csv(os.path.join(ROOT, "data", "calculator_validation_patients.tsv"), sep="\t").set_index("inputs"); p0, p1, p2, p3 = (PAT.loc[k] for k in ("FVC + DLCO", "+ PA diameter", "+ compact set", "+ echo sPAP"))
PATIENTS = (f"In {int(p0.n)} catheterised patients of one centre, referred for suspected PH ({int(p0.n_PH)} with PH), the area under the curve was {p0.AUC_PH:.2f} with FVC and DLCO, {p1.AUC_PH:.2f} with "
            f"pulmonary artery diameter, {p2.AUC_PH:.2f} with diameter, BNP, S′ and RV mid-diameter, and {p3.AUC_PH:.2f} with echocardiographic pressure. In them mPAP was underestimated by {-p3.bias:.1f} to {-p0.bias:.1f} mmHg on average, and the 90% interval, which holds only "
            f"the variation of the simulations, contained the measured pressure in {PAT.coverage90.min():.0f}–{PAT.coverage90.max():.0f}% of the patients.")
READER = open(os.path.join(ROOT, "src", "calculator_reader.js"), encoding="utf-8").read()
rep = {"__READER__": READER, "__VALIDATION__": VALIDATION, "__PATIENTS__": PATIENTS, "__COEF__": json.dumps(C), "__COHORT__": json.dumps(pts), "__NPAT__": str(len(pts)), "__NREF__": f"{len(C['reference']):,}", "__AUC__": f"{C['logistic']['auc_with_noise']:.2f}",
       "__FMIN__": f"{C['fvc_range'][0]:.0f}", "__FMAX__": f"{C['fvc_range'][1]:.0f}", "__DMIN__": f"{C['dlco_range'][0]:.0f}", "__DMAX__": f"{C['dlco_range'][1]:.0f}"}
for k, v in rep.items():
    t = t.replace(k, v)
assert "__" not in t, "unfilled placeholder"
open(os.path.join(ROOT, "index.html"), "w", encoding="utf-8").write(t); print("index.html written,", len(pts), "simulated cases")
