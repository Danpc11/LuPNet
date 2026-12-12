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
t = open(os.path.join(ROOT, "src", "app_template.html")).read()
# the figures quoted in the page are those of validate_calculator.py, never typed by hand
VAL = pd.read_csv(os.path.join(ROOT, "data", "calculator_validation.tsv"), sep="\t").set_index("inputs")
order = ["FVC + DLCO", "+ SpO2", "+ A-a gradient", "+ echo sPAP", "+ all three"]
quote = lambda col, d: [f"{VAL.loc[k, col]:.{d}f}" for k in order]
a, v, m = quote("AUC_PH", 2), quote("AUC_vasculopathy", 2), quote("MAE_mPAP", 1)
VALIDATION = (f"In simulated cases held out from the reference set, the area under the ROC curve for PH was {a[0]} with FVC and DLCO, {a[1]} with SpO₂, "
              f"{a[2]} with the alveolar–arterial gradient, {a[3]} with echocardiographic pressure and {a[4]} with all three; for relevant vasculopathy, "
              f"{v[0]}, {v[1]}, {v[2]}, {v[3]} and {v[4]}. The mean error of the estimated mPAP fell from {m[0]} to {m[4]} mmHg.")
rep = {"__VALIDATION__": VALIDATION, "__COEF__": json.dumps(C), "__COHORT__": json.dumps(pts), "__NPAT__": str(len(pts)), "__NREF__": f"{len(C['reference']):,}", "__AUC__": f"{C['logistic']['auc_with_noise']:.2f}",
       "__FMIN__": f"{C['fvc_range'][0]:.0f}", "__FMAX__": f"{C['fvc_range'][1]:.0f}", "__DMIN__": f"{C['dlco_range'][0]:.0f}", "__DMAX__": f"{C['dlco_range'][1]:.0f}"}
for k, v in rep.items():
    t = t.replace(k, v)
assert "__" not in t, "unfilled placeholder"
open(os.path.join(ROOT, "index.html"), "w").write(t); print("index.html written,", len(pts), "simulated cases")
