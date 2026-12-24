#!/usr/bin/env python3
"""Build the inputs of the PH-IPF calculator from the in silico cohorts.

1. data/virtual_ph_cohort.tsv: one row per simulated case (final visit) from the calibrated cohort (200 patients,
   tag big2), the advanced-disease cohort (60, tag adv2).
2. results/ph_calculator.json:
   - tissue_curve: expected mPAP from tissue loss alone as a function of FVC (simulated cases without vasculopathy);
   - dlco_curve: expected log DLCO for a given FVC without vasculopathy, and its residual SD;
   - mixture: two-component Gaussian mixture of the DLCO residual (all patients with vasculopathy model);
   - logistic: P(mPAP > 20 | FVC, DLCO), fitted with measurement noise (mPAP 2.5 mmHg, FVC and DLCO 5 points);
   - reference: simulated visits in established disease (calibrated and advanced cohorts; 25 per case) with FVC, DLCO,
     mPAP, alveolar-arterial O2 gradient, relevant vasculopathy and resting SpO2, used by the calculator to weight the visits by
     their likelihood given the patient's FVC and DLCO (measurement SD 5 points and spread of the healthy baseline, 13%
     and 15%) and, optionally, echocardiographic systolic pressure, the A-a gradient and resting SpO2 (SDs 8 mmHg, 6 mmHg
     and 2 points), and pulmonary artery diameter, BNP, tricuspid S' and RV mid-diameter;
   - measurement: linear relation of the last four with mPAP, from data/measurement_models.tsv (table S12 of the article).

    python3 src/fit_calculator.py --cohorts results/ph_cohorts
Cohort files are produced by src/ph_cohort.py.
"""
import argparse, json, os
import numpy as np, pandas as pd
import sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ph_stats import SD_MPAP, SD_PFT, SPREAD

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
ap = argparse.ArgumentParser(); ap.add_argument("--cohorts", default=os.path.join(ROOT, "results", "ph_cohorts")); a = ap.parse_args()


def load(tag, group):
    from cohort_io import cases, last_visit
    rows = []
    for _, d in cases(a.cohorts, tag):
        r0, x = last_visit(d)
        A = float(x["vasc_A"]) if "vasc_A" in d else 0.0
        rows.append(dict(cohort=group, mPAP=round(float(x.mPAP), 2), FVC=round(float(100 * x.FVC / r0.FVC), 3),
                         DLCO=round(float(100 * x.DLCO / r0.DLCO), 3), vasculopathy=int(A > 0), vasc_A=round(A, 3)))
    return pd.DataFrame(rows)


C = pd.concat([load("big2", "calibrated"), load("adv2", "advanced")], ignore_index=True)
C.to_csv(os.path.join(ROOT, "data", "virtual_ph_cohort.tsv"), sep="\t", index=False)
V = C.reset_index(drop=True)
H = V[V.vasculopathy == 0]
tissue = np.polyfit(H.FVC, H.mPAP, 2)
novasc = V[V.vasculopathy == 0]
dl = np.polyfit(novasc.FVC, np.log(novasc.DLCO), 2)
res = np.log(V.DLCO) - np.polyval(dl, V.FVC)
from sklearn.mixture import GaussianMixture
from sklearn.linear_model import LogisticRegression
gm = GaussianMixture(2, random_state=0).fit(res.values.reshape(-1, 1))
low = int(np.argmin(gm.means_.ravel()))
mix = dict(weights=gm.weights_.round(4).tolist(), means=gm.means_.ravel().round(4).tolist(),
           sds=np.sqrt(gm.covariances_.ravel()).round(4).tolist(), vascular_component=low)
rng = np.random.default_rng(0); Xs, ys = [], []
for _ in range(10):
    fv = V.FVC + rng.normal(0, SD_PFT, len(V)); d = (V.DLCO + rng.normal(0, SD_PFT, len(V))).clip(lower=5)
    Xs.append(np.c_[fv, np.log(fv / d)]); ys.append((V.mPAP + rng.normal(0, SD_MPAP, len(V))) > 20)
X = np.vstack(Xs); y = np.concatenate(ys)
lr = LogisticRegression().fit(X, y)
from sklearn.metrics import roc_auc_score
auc = roc_auc_score(y, lr.predict_proba(X)[:, 1])
out = dict(tissue_curve=tissue.round(6).tolist(), dlco_curve=dl.round(6).tolist(), dlco_residual_sd=round(float(res[V.vasculopathy == 0].std()), 4),
           mixture=mix, logistic=dict(intercept=round(float(lr.intercept_[0]), 4), coef_FVC=round(float(lr.coef_[0][0]), 5),
                                      coef_log_ratio=round(float(lr.coef_[0][1]), 4), auc_with_noise=round(float(auc), 3)),
           n_patients=int(len(V)), fvc_range=[float(V.FVC.min()), float(V.FVC.max())], dlco_range=[float(V.DLCO.min()), float(V.DLCO.max())])
# reference visits for the likelihood-weighted estimates (optional echocardiographic pressure and A-a gradient)
from cohort_io import cases as _cases, effective_lesion, usable
ref = []
for tag in ("big2", "adv2"):
    for i, d in _cases(a.cohorts, tag):
        r0 = d.iloc[0]
        s_ = d[usable(d) & (d.healthy >= 0.12) & (d.healthy <= 0.85)]
        if len(s_) == 0:
            continue
        s_ = s_.iloc[np.linspace(0, len(s_) - 1, min(25, len(s_))).round().astype(int)]
        ae = effective_lesion(d)
        for k, x in s_.iterrows():
            aeff = float(ae[k])
            # PH is classified on the simulated pressure, not on its rounded value; the last number gives every case one vote
            ref.append([round(float(100 * x.FVC / r0.FVC), 1), round(float(100 * x.DLCO / r0.DLCO), 1), round(float(x.mPAP), 1),
                        round(float(150 - x.PaCO2 / 0.8 - x.PaO2), 1), int(aeff >= 1.0), round(float(100 * x.SaO2), 1),
                        int(x.mPAP > 20), round(25.0 / len(s_), 3)])
out["reference"] = ref
out["reference_sd"] = dict(FVC=5.0, DLCO=5.0, sPAP=8.0, AaDO2=6.0, SpO2=2.0); out["spread"] = SPREAD
MM = pd.read_csv(os.path.join(ROOT, "data", "measurement_models.tsv"), sep="\t").set_index("measurement")
out["measurement"] = {k: [float(MM.loc[k, c]) for c in ("intercept", "slope", "sd")] for k in ("PA_diam", "logBNP", "S_wave", "RV_mid")}
json.dump(out, open(os.path.join(ROOT, "results", "ph_calculator.json"), "w"), indent=1)
print({k: v for k, v in out.items() if k != "reference"}); print(f"cohort table: {len(C)} rows; reference visits: {len(ref)}")
