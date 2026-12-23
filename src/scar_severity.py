#!/usr/bin/env python3
"""A lesion confined to the scar with the severity factor of the spreading lesion (5.8), paired with the same cases
without lesion and with the scar-only lesion at the severity of the reference cohort.

The cases come from `WHAT=scar bash scripts/cohorts_local.sh` (big2_scar_x5.8; not shipped); the pairs are written to
data/scar_severity.tsv, which is versioned, and without the cases the script reads that table.

    python3 src/scar_severity.py [--dir FOLDER]
"""
import argparse, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cohort_io import final_visits
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); TAG = "big2_scar_x5.8"


def main():
    a = argparse.ArgumentParser(); a.add_argument("--dir", default=os.path.join(ROOT, "results", "ph_cohorts")); a = a.parse_args(); out = os.path.join(ROOT, "data", "scar_severity.tsv")
    if any(f.startswith(TAG) for f in os.listdir(a.dir)):
        X = final_visits(a.dir, TAG).set_index("case"); P = pd.read_csv(os.path.join(ROOT, "data", "paired_lesion.tsv"), sep="\t").set_index("case").loc[X.index]
        assert np.allclose(X.FVC, P.FVC, atol=1e-3), "the fibrosis of the pairs differs"
        pd.DataFrame(dict(FVC=P.FVC, lesion_A=P.lesion_A, mPAP_none=P.mPAP_none, mPAP_scar=P.mPAP_scar, mPAP_scar_x5_8=X.mPAP)).round(4).to_csv(out, sep="\t")
    T = pd.read_csv(out, sep="\t"); L = T[T.lesion_A > 0]
    for k in ("mPAP_scar", "mPAP_scar_x5_8"):
        d = L[k] - L.mPAP_none
        print(f"{k}: {len(L)} of {len(T)} cases with lesion | added median {d.median():.2f} (IQR {d.quantile(.25):.2f}-{d.quantile(.75):.2f}), max {d.max():.2f} mmHg | highest mPAP {L[k].max():.1f} | >= 25: {(L[k] >= 25).sum()} | > 20: {(L[k] > 20).sum()} (without lesion {(L.mPAP_none > 20).sum()}) | > 20 with FVC >= 50: {((L[k] > 20) & (L.FVC >= 50)).sum()} of {(L.FVC >= 50).sum()}")


if __name__ == "__main__":
    main()
