#!/usr/bin/env python3
"""Validation of the research calculator (index.html) on simulated cases held out from its reference set.

For 130 held-out cases (one random visit each, with measurement noise and the spread of the healthy baseline), the
calculator's likelihood weighting is applied with FVC and DLCO and with each optional input. Prints the areas under the
ROC curve for PH (mPAP > 20 mmHg) and relevant vasculopathy and the mean error of mPAP,
and writes them to data/calculator_validation.tsv, from which build_app.py fills the figures quoted in the calculator.

    python3 src/validate_calculator.py
    python3 src/validate_calculator.py --clinical FILE     # also data/calculator_validation_patients.tsv, aggregate scores only
"""
import argparse, json, os, sys
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cohort_io import cases, usable

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
C = json.load(open(os.path.join(ROOT, "results", "ph_calculator.json")))
R = np.array(C["reference"], float)
from ph_stats import SPREAD_RHO
COL = dict(sPAP=(R[:, 2] - 2) / 0.61, AaDO2=R[:, 3], SpO2=R[:, 5])
SDs = dict(C["reference_sd"])           # the measurement errors the calculator itself assumes
MM = C["measurement"]
for k, (a_, b_, s_) in MM.items():
    COL[k] = a_ + b_ * R[:, 2]; SDs[k] = s_


def weights(obs, use, keep=slice(None)):
    """The likelihood weighting of the page: obs holds FVC, DLCO and the optional inputs in `use`."""
    ll = 0.0
    for j, k in ((0, "FVC"), (1, "DLCO")):
        sd = np.hypot(SDs[k], C["spread"][k] * R[keep, j]); ll = ll - 0.5 * ((R[keep, j] - obs[k]) / sd) ** 2 - np.log(sd)
    for u in use:
        ll = ll - 0.5 * ((COL[u][keep] - obs[u]) / SDs[u]) ** 2
    w = np.exp(ll - ll.max()) * R[keep, 7]
    return w / w.sum()                                                  # one vote per simulated case


def simulated():
    ids = []
    for tag in ("big2", "adv2"):
        for i, d in cases(os.path.join(ROOT, "results", "ph_cohorts"), tag):
            s = d[usable(d) & (d.healthy >= 0.12) & (d.healthy <= 0.85)]
            if len(s):
                ids += [f"{tag}{i}"] * min(25, len(s))
    ids = np.array(ids); assert len(ids) == len(R)
    test = np.random.default_rng(0).choice(np.unique(ids), 130, replace=False); OUT = []
    MIN, COMPACT = ("PA_diam",), ("PA_diam", "logBNP", "S_wave", "RV_mid")
    for name, use in (("FVC + DLCO", ()), ("+ SpO2", ("SpO2",)), ("+ A-a gradient", ("AaDO2",)), ("+ echo sPAP", ("sPAP",)), ("+ PA diameter", MIN),
                      ("+ compact set", COMPACT), ("+ all", COMPACT + ("sPAP", "AaDO2", "SpO2"))):
        g = np.random.default_rng(1); P, V, M, T, Tv, Tm = [], [], [], [], [], []
        for c in test:
            k = g.choice(np.where(ids == c)[0]); z = g.multivariate_normal([0, 0], [[1, SPREAD_RHO], [SPREAD_RHO, 1]])
            obs = {n: R[k, j] * (1 + C["spread"][n] * z[j]) + g.normal(0, SDs[n]) for j, n in ((0, "FVC"), (1, "DLCO"))}
            obs.update({n: COL[n][k] + g.normal(0, SDs[n]) for n in COL}); ref = ids != c; w = weights(obs, use, ref)
            P.append((w * R[ref, 6]).sum()); V.append((w * R[ref, 4]).sum()); M.append((w * R[ref, 2]).sum())      # PH as classified before rounding
            T.append(R[k, 6]); Tv.append(R[k, 4]); Tm.append(R[k, 2])
        OUT.append(dict(inputs=name, AUC_PH=round(float(roc_auc_score(T, P)), 2), AUC_vasculopathy=round(float(roc_auc_score(Tv, V)), 2),
                        MAE_mPAP=round(float(np.mean(np.abs(np.array(M) - np.array(Tm)))), 1)))
        print(f"{name:18s} AUC PH {OUT[-1]['AUC_PH']:.2f} | AUC relevant vasculopathy {OUT[-1]['AUC_vasculopathy']:.2f} | mean error mPAP {OUT[-1]['MAE_mPAP']:.1f} mmHg")
    pd.DataFrame(OUT).to_csv(os.path.join(ROOT, "data", "calculator_validation.tsv"), sep="\t", index=False)      # read by build_app.py: the page quotes these


def patients(path):
    """Scores in catheterised patients; the relation of each measurement with mPAP is fitted without the patient who is estimated."""
    import noninvasive_tool as nt
    V = nt.load_clinical(path); assert not nt.is_synthetic(V), "the synthetic file does not validate anything"
    V = V.dropna(subset=["FVC", "DLCO", "mPAP"]).reset_index(drop=True).rename(columns={"sPAP_echo": "sPAP"}); y = V.mPAP.values; OUT = []
    for name, use in (("FVC + DLCO", ()), ("+ echo sPAP", ("sPAP",)), ("+ PA diameter", ("PA_diam",)), ("+ compact set", tuple(nt.COMPACT))):
        E = []
        for i, row in V.iterrows():
            for k, (a_, b_, s_) in nt.fit_obs(V.drop(index=i)).items():
                if k in MM: COL[k] = a_ + b_ * R[:, 2]; SDs[k] = s_
            w = weights(row, [u for u in use if np.isfinite(float(row[u]))]); o = np.argsort(R[:, 2]); cw = np.cumsum(w[o]); q = lambda f: R[o, 2][np.searchsorted(cw, f)]
            E.append(((w * R[:, 6]).sum(), (w * R[:, 2]).sum(), q(0.05), q(0.95)))
        E = np.array(E)
        OUT.append(dict(inputs=name, n=len(y), n_PH=int((y > 20).sum()), AUC_PH=round(float(roc_auc_score(y > 20, E[:, 0])), 2), MAE_mPAP=round(float(np.abs(E[:, 1] - y).mean()), 1),
                        bias=round(float((E[:, 1] - y).mean()), 1), coverage90=round(float(100 * ((y >= E[:, 2]) & (y <= E[:, 3])).mean()))))
    D = pd.DataFrame(OUT); D.to_csv(os.path.join(ROOT, "data", "calculator_validation_patients.tsv"), sep="\t", index=False); print(D.to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--clinical", default=""); a = ap.parse_args()
    simulated()
    if a.clinical: patients(a.clinical)
