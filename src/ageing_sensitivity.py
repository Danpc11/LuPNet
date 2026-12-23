#!/usr/bin/env python3
"""Sensitivity of the pressures to the ageing of the vessels (table S32).

The manuscript cohorts move the resting shear of every vessel to 1.3 times the target after the healthy baseline
(age_M = 0.3, age_sigma = 0.3), an assumption. Here the same cases run without ageing (0, 0) and with half and 1.5 times
the offset; the fibrosis is identical, so every comparison is paired. The cases come from `WHAT=ageing bash
scripts/cohorts_local.sh` (not shipped); the pairs are written to data/ageing_sensitivity.tsv, which is versioned, and
without the cases the script reads that table.

    python3 src/ageing_sensitivity.py [--dir FOLDER]
"""
import argparse, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cohort_io import final_visits
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); TSV = os.path.join(ROOT, "data", "ageing_sensitivity.tsv")
TAGS = {"none_age0": "big2_age0", "none_age15": "big2_age15", "none_age45": "big2_age45", "diffuse_age0": "big2_age0_lesion"}


def main():
    a = argparse.ArgumentParser(); a.add_argument("--dir", default=os.path.join(ROOT, "results", "ph_cohorts")); a = a.parse_args()
    if any(f.startswith("big2_age0_") for f in os.listdir(a.dir)):
        T = pd.read_csv(os.path.join(ROOT, "data", "paired_lesion.tsv"), sep="\t").set_index("case")[["FVC", "DLCO", "lesion_A", "mPAP_none", "mPAP_diffuse"]]
        for k, t in TAGS.items():
            X = final_visits(a.dir, t).set_index("case"); assert np.allclose(X.FVC, T.FVC.loc[X.index], atol=1e-3), "the fibrosis of the pairs differs"
            T["mPAP_" + k] = X.mPAP
            if k == "diffuse_age0": T["DLCO_diffuse_age0"] = X.DLCO
        T["DLCO_diffuse"] = final_visits(os.path.join(ROOT, "results", "ph_cohorts"), "big2").set_index("case").DLCO
        T.round(4).to_csv(TSV, sep="\t")
    T = pd.read_csv(TSV, sep="\t"); rows = []
    for k, off in (("none_age0", 0.0), ("none_age15", 0.15), ("none", 0.3), ("none_age45", 0.45)):
        for lab, d in (("FVC < 50", T[T.FVC < 50]), ("FVC >= 50", T[T.FVC >= 50])):
            for sub, e in (("all", d), ("paired", d[d.mPAP_none_age15.notna() & d.mPAP_none_age45.notna()])):
                v = e["mPAP_" + k].dropna()
                if len(v): rows.append(dict(offset=off, cases=lab, subset=sub, n=len(v), median=v.median(), highest=v.max(), gt20=int((v > 20).sum()), ge25=int((v >= 25).sum()), shift=(v - e.mPAP_none[v.index]).median()))
    S = pd.DataFrame(rows).round(2); S.to_csv(os.path.join(ROOT, "results", "figures", "TableS32_ageing.tsv"), sep="\t", index=False); print(S.to_string(index=False))
    # the diffuse cohort with and without ageing, lesion parameters unchanged (not refitted)
    from ph_stats import bootstrap, point, TARGETS
    R = []
    for off, base, k in ((0.0, "mPAP_none_age0", "mPAP_diffuse_age0"), (0.3, "mPAP_none", "mPAP_diffuse")):
        D = T.dropna(subset=["mPAP_none_age0"]).copy(); D["DLCO"] = D["DLCO_diffuse" + ("_age0" if off == 0 else "")].fillna(D.DLCO); D["m"] = D[k].where(D.lesion_A > 0, D[base]); L = D[D.lesion_A > 0]; add = L.m - L[base]; A = D[D.FVC < 50]; B = D[D.FVC >= 50]
        X = np.c_[np.ones(len(L)), np.log(L.lesion_A), (100 - L.FVC) / 10]; c = np.linalg.lstsq(X, np.log(add), rcond=None)[0]
        G = B.assign(mPAP=B.m)[["mPAP", "FVC", "DLCO"]].reset_index(drop=True); ci, pt = bootstrap(G), point(G)
        R.append(dict(offset=off, added_median=add.median(), added_q25=add.quantile(.25), added_q75=add.quantile(.75), added_max=add.max(), change_per_10_FVC_pct=100 * (np.exp(c[2]) - 1),
                      gt20_mild=100 * (B.m > 20).mean(), ge25_adv=100 * (A.m >= 25).mean(), gt40_adv=100 * (A.m > 40).mean(), n_mild=len(B), n_adv=len(A),
                      **{t: f"{pt[t]:.2f} ({ci[t][0]:.2f} to {ci[t][1]:.2f})" for t in TARGETS}, targets_inside=sum(ci[t][0] <= v <= ci[t][1] for t, v in TARGETS.items())))
    R = pd.DataFrame(R).round(2); R.to_csv(os.path.join(ROOT, "results", "figures", "TableS32_ageing_diffuse.tsv"), sep="\t", index=False); print(R.T.to_string(header=False)); print(TARGETS)


if __name__ == "__main__":
    main()
