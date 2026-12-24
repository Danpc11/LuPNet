#!/usr/bin/env python3
"""Checks quoted in the text of the article: amplification of the lesion by fibrosis with and without vascular ageing,
correlation of pressure with FVC with and without lesion, paired differences between patterns of fibrosis, interaction in the parts of the pressure of a patient, and influence of
each patient without PH on the area under the curve. Prints summaries only; no patient-level value is written.

    python3 src/robustness_checks.py [--clinical FILE] [--reps 20]      # the refits take about 15 minutes
"""
import argparse, os, sys, warnings
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import noninvasive_tool as nt
from cohort_io import final_visits
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")


def amplification(n=4000):
    """Percentage by which the added pressure rises per 10 points of FVC lost, at the same severity."""
    T = pd.read_csv(os.path.join(ROOT, "data", "ageing_sensitivity.tsv"), sep="\t"); L = T[T.lesion_A > 0].dropna(subset=["mPAP_diffuse_age0"]); rng = np.random.default_rng(1)
    def one(d, a, b):
        X = np.c_[np.ones(len(d)), np.log(d.lesion_A), (100 - d.FVC) / 10]
        return 100 * (np.exp(np.linalg.lstsq(X, np.log(d[b] - d[a]), rcond=None)[0][2]) - 1)
    f = lambda d: (one(d, "mPAP_none_age0", "mPAP_diffuse_age0"), one(d, "mPAP_none", "mPAP_diffuse"))
    B = np.percentile([f(L.iloc[rng.integers(0, len(L), len(L))]) for _ in range(n)], [2.5, 97.5], axis=0); p = f(L)
    for k, name in enumerate(("without ageing", "with ageing")):
        print(f"amplification {name}: {p[k]:.1f}% per 10 points of FVC ({B[0, k]:.1f} to {B[1, k]:.1f}), {len(L)} cases")


def correlation(n=4000):
    """Correlation of mPAP with FVC in the same lungs without and with the diffuse lesion, free of measurement error."""
    P = pd.read_csv(os.path.join(ROOT, "data", "paired_lesion.tsv"), sep="\t"); rng = np.random.default_rng(3)
    M = P[(P.FVC >= 50) & (P.FVC <= 90)].reset_index(drop=True); L = P[P.lesion_A > 0].reset_index(drop=True)
    for name, D, x, y, how in (("mPAP-FVC, no lesion", M, "mPAP_none", "FVC", "pearson"), ("mPAP-FVC, diffuse lesion", M, "mPAP_diffuse", "FVC", "pearson"), ("mPAP-severity (rank), diffuse lesion", L, "mPAP_diffuse", "lesion_A", "spearman")):
        f = lambda d: d[x].corr(d[y], method=how); lo, hi = np.percentile([f(D.iloc[rng.integers(0, len(D), len(D))]) for _ in range(n)], [2.5, 97.5])
        print(f"r {name}: {f(D):.2f} ({lo:.2f} to {hi:.2f}), {len(D)} cases")


def patterns(n=3000):
    """Differences from the reference pattern; the three cohorts share the seeds, so cases are resampled in pairs."""
    get = lambda s: pd.concat([final_visits(os.path.join(ROOT, "results", "ph_cohorts"), t + s).assign(k=lambda d, t=t: t + "_" + d.case.astype(str)) for t in ("big2", "adv2")]).set_index("k")
    C = {k: get(s) for k, s in (("reference", ""), ("UIP", "_uip"), ("NSIP", "_nsip"))}; ids = C["reference"].index; rng = np.random.default_rng(2)
    def f(D):
        a, m = D[D.FVC < 50], D[(D.FVC >= 50) & (D.FVC <= 90)]
        return np.array([100 * (a.mPAP >= 25).mean(), 100 * (m.mPAP > 20).mean()])
    J = [ids[rng.integers(0, len(ids), len(ids))] for _ in range(n)]; B = {k: np.array([f(D.loc[j]) for j in J]) for k, D in C.items()}
    for k in ("UIP", "NSIP"):
        d, q = f(C[k]) - f(C["reference"]), np.percentile(B[k] - B["reference"], [2.5, 97.5], axis=0)
        for i, name in enumerate(("mPAP >= 25, FVC < 50%", "mPAP > 20, FVC 50-90%")):
            print(f"{k} - reference, {name}: {d[i]:+.1f} points ({q[0, i]:.1f} to {q[1, i]:.1f})")


def patients(path, reps):
    from sklearn.metrics import roc_auc_score  # noqa: F401  (needed by cross_validate)
    T = nt.trajectory_points(); RP = nt.references_by_pattern(T); have = set(T.tag)
    V = nt.load_clinical(path).dropna(subset=["FVC", "DLCO", "mPAP"]).reset_index(drop=True)
    FP = {g: nt.surface(T[T.tag.isin([x for x in tags if x in have] + (["hom"] if g == "other" else []))])[0] for g, tags in nt.REFERENCE_TAGS.items()}; r = []
    for j, row in V.iterrows():
        rest = V.drop(index=j); R, F, n = RP[row.group], FP[row.group], len(RP[row.group])
        w = nt.posterior(R, row, nt.OPTIONAL, nt.fit_obs(rest), None, nt.severity_weights(R, rest.mPAP.values))
        f0 = F.predict(np.c_[R.lost, np.zeros(n)]); h = F.predict(np.c_[np.full(n, 0.05), R.Aeff]); b = F.predict(np.array([[0.05, 0.0]]))[0]
        lesion = (w * (R.mPAP - f0)).sum(); r.append((lesion - (w * (h - b)).sum(), lesion))
    i, L = np.array(r).T
    print("interaction, mmHg: median %.1f (IQR %.1f to %.1f), highest %.1f; %.0f%% of the part of the lesion" % (*np.percentile(i, [50, 25, 75]), i.max(), np.median(100 * i / L)))
    sets = {"FVC + DLCO": [], "minimum": nt.MINIMUM, "compact": nt.COMPACT}
    A = [nt.cross_validate(V.drop(index=k), RP, sets, n_rep=reps, prior="severity")[0].AUC_LuPNet.values for k in np.where(V.mPAP <= nt.PH_MMHG)[0]]
    for k, a in zip(sets, np.sort(np.array(A), axis=0).T):
        print(f"AUC for PH without one patient with mPAP <= 20, {k}: " + ", ".join(f"{x:.2f}" for x in a))


if __name__ == "__main__":
    warnings.filterwarnings("ignore"); ap = argparse.ArgumentParser(); ap.add_argument("--clinical"); ap.add_argument("--reps", type=int, default=20); a = ap.parse_args()
    amplification(); correlation(); patterns()
    if a.clinical: patients(a.clinical, a.reps)
