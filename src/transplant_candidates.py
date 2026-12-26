#!/usr/bin/env python3
"""Simulated cases matched to the transplant candidates of Shorr et al. (Eur Respir J 2007; 30: 715), table S33.

The registry gives FVC (% predicted) as mean and SD in three groups of mPAP: 49.6 (15.7) in 1362 patients below 25 mmHg,
48.4 (16.7) in 932 with 25-40 mmHg and 51.4 (20.8) in 231 above 40 mmHg, that is 49.3 (16.6) in all. FVC of the simulated
cases is a percentage of their own baseline, so the spread of the healthy baseline (13%) and the measurement error
(5 points) are taken out of that SD (14.5). The cases of each location are weighted by bands of 10 points of FVC so that
they follow that distribution.

A second set of values replaces the left atrial pressure of the model (8 mmHg) by a draw from the wedge pressures of the
registry (10.2, SD 5.6 mmHg), taken as independent of the lesion.

    python3 src/transplant_candidates.py
"""
import os, sys
import numpy as np, pandas as pd
from scipy.stats import norm
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cohort_io import final_visits
from ph_stats import SD_PFT, SPREAD
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); F = os.path.join(ROOT, "results", "ph_cohorts"); OUT = os.path.join(ROOT, "results", "figures")
N = np.array([1362, 932, 231]); FVC = np.array([49.6, 48.4, 51.4]); SD = np.array([15.7, 16.7, 20.8]); WEDGE = np.array([8.3, 12.1, 14.0]); SDW = np.array([4.2, 5.5, 8.2])
pool = lambda m, s: ((N * m).sum() / N.sum(), np.sqrt((N * (s ** 2 + (m - (N * m).sum() / N.sum()) ** 2)).sum() / N.sum()))
MU, SD_ALL = pool(FVC, SD); W_MU, W_SD = pool(WEDGE, SDW); SD_IN = np.sqrt(SD_ALL ** 2 - (SPREAD["FVC"] * MU) ** 2 - SD_PFT ** 2)
REGISTRY = dict(ge25=100 * N[1:].sum() / N.sum(), gt40=100 * N[2] / N.sum(), dFVC_25_40=FVC[1] - FVC[0], dFVC_gt40=FVC[2] - FVC[0])
LOCATIONS = {"diffuse": ("big2", "adv2"), "mix50": ("big2_mix50", "adv2_mix50"), "field": ("big2_field", "adv2_field"), "scar": ("big2_scar",)}
LAP = 8.0


def weights(f):
    edges = np.arange(10, 101, 10); b = np.digitize(f, edges); p = np.diff(norm.cdf(edges, MU, SD_IN)); w = np.zeros(len(f))
    for j in np.unique(b): w[b == j] = p[j - 1] / (b == j).sum()
    return w / w.sum()


def score(D, wedge=False):
    f, w = D.FVC.values, weights(D.FVC.values)
    if wedge:                                   # expectation over the distribution of wedge pressure, truncated at 0
        q = np.maximum(norm.ppf((np.arange(200) + 0.5) / 200, W_MU, W_SD), 0) - LAP; p = (D.mPAP.values[:, None] + q).ravel(); f = np.repeat(f, 200); w = np.repeat(w, 200) / 200
    else:
        p = D.mPAP.values
    m = lambda s: (w[s] * f[s]).sum() / w[s].sum() if s.any() else np.nan
    lo, mid, hi = p < 25, (p >= 25) & (p <= 40), p > 40
    return dict(ge25=100 * w[~lo].sum(), gt40=100 * w[hi].sum(), dFVC_25_40=m(mid) - m(lo), dFVC_gt40=m(hi) - m(lo))


def matched(tags, wedge=False, n=1000, seed=1):
    """Point values and 95% bootstrap intervals over cases."""
    D = pd.concat([final_visits(F, t) for t in tags], ignore_index=True); rng = np.random.default_rng(seed); e = score(D, wedge)
    B = pd.DataFrame([score(D.iloc[rng.integers(0, len(D), len(D))], wedge) for _ in range(n)])
    return {k: (v, *(np.nanpercentile(B[k], [2.5, 97.5]) if B[k].notna().any() else (np.nan, np.nan))) for k, v in e.items()}


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True); rows = [dict(location="registry", wedge="", **{k: f"{v:.1f}" for k, v in REGISTRY.items()})]
    for wedge in (False, True):
        for k, tags in LOCATIONS.items():
            r = matched(tags, wedge, n=300 if wedge else 1000); d = 1
            rows.append(dict(location=k, wedge="registry" if wedge else "8 mmHg", **{q: "" if np.isnan(v[0]) else f"{v[0]:.1f} ({v[1]:.1f} to {v[2]:.1f})" for q, v in r.items()}))
    T = pd.DataFrame(rows); T.to_csv(os.path.join(OUT, "TableS33_transplant_candidates.tsv"), sep="\t", index=False)
    print(f"registry: FVC {MU:.1f} (SD {SD_ALL:.1f}; {SD_IN:.1f} without baseline spread and error), wedge {W_MU:.1f} (SD {W_SD:.1f})"); print(T.to_string(index=False))
