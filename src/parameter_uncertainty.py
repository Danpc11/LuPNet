#!/usr/bin/env python3
"""Uncertainty of the lesion parameters, and how identifiable they are, without new simulations.

The lesion of a case is drawn independently of its fibrosis: present with probability p_vasc, severity lognormal
(median a_med, log-SD a_sig). A cohort simulated with (0.7, 1.5, 1.1) is therefore a sample from which the cohort of
any other (p_vasc, a_med, a_sig) follows by weighting every case with the ratio of the two densities of its draw
(importance weights). The script
  1. checks the weighting against the cohorts actually simulated with p_vasc 0.50 and 0.85 (pv0.50, pv0.85);
  2. draws parameter sets from a flat prior and weights each by how well its cohort meets the seven benchmarks
     (Gaussian errors: sampling error of the weighted cohort plus that of the clinical series, 488 patients);
  3. reports the posterior of the three parameters and their correlations (identifiability), and the share of the
     evidence of each lesion time constant (1, 2 and 3 years; cohorts tau1.0, big2, tau3.0);
  4. recomputes the intervals of the benchmarks and of the predictions for advanced disease with the parameters
     drawn from that posterior in every bootstrap resample, next to the intervals with the parameters fixed.
Not covered: the parameters of the fibrosis, the ageing offset and the capillary cap, which would need new cohorts.

    python3 src/parameter_uncertainty.py        # tables S27 and S28
"""
import os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cohort_io import final_visits, MANUSCRIPT as MS
from ph_stats import TARGETS, SD_MPAP, SD_PFT, _one, bootstrap

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); F = os.path.join(ROOT, "results", "ph_cohorts")
OUT = os.path.join(ROOT, "results", "figures"); N_CLINICAL = 488          # ARTEMIS-IPF, the source of six of the seven benchmarks
THETA0 = (MS["p_vasc"], MS["a_med"], MS["a_sig"]); PRIOR = dict(p_vasc=(0.40, 0.95), a_med=(0.7, 3.5), a_sig=(0.7, 1.5))


def lognormal(a, med, sig):
    return np.exp(-0.5 * ((np.log(a) - np.log(med)) / sig) ** 2) / (a * sig * np.sqrt(2 * np.pi))


def weights(A, theta, theta0=THETA0):
    """Importance weight of each case: density of its lesion draw under theta over that under the simulated design."""
    p, med, sig = theta; p0, med0, sig0 = theta0; A = np.asarray(A, float); w = np.full(len(A), (1 - p) / (1 - p0)); has = A > 0
    w[has] = p / p0 * lognormal(A[has], med, sig) / lognormal(A[has], med0, sig0)
    return w


def band(D):
    return ((D.FVC >= 50) & (D.FVC <= 90)).values


def weighted_benchmarks(D, w):
    """The seven benchmarks of a weighted cohort (proportions and ratio without noise, correlations as expected with
    measurement noise) and its effective sample size."""
    m = band(D); w = w[m] / w[m].sum(); x = D[m]; ess = 1.0 / np.sum(w ** 2); mp = x.mPAP.values; ph = mp >= 25
    def r(col, sd):
        v = x[col].values; mm, mv = np.sum(w * mp), np.sum(w * v); cov = np.sum(w * (mp - mm) * (v - mv))
        return cov / np.sqrt((np.sum(w * (mp - mm) ** 2) + SD_MPAP ** 2) * (np.sum(w * (v - mv) ** 2) + sd ** 2))
    ratio = (np.sum(w[ph] * x.DLCO.values[ph]) / w[ph].sum()) / (np.sum(w[~ph] * x.DLCO.values[~ph]) / w[~ph].sum()) if w[ph].sum() > 0 and w[~ph].sum() > 0 else np.nan
    return dict(lt20=100 * w[mp < 20].sum(), b20_25=100 * w[(mp >= 20) & (mp < 25)].sum(), ge25=100 * w[ph].sum(), ge35=100 * w[mp >= 35].sum(),
                rDLCO=r("DLCO", SD_PFT), rFVC=r("FVC", SD_PFT), ratio=ratio), ess


def chi2(b, ess, se_ratio):
    """Squared distance to the benchmarks in units of their standard error (weighted cohort and clinical series)."""
    q = 0.0
    for k in ("lt20", "b20_25", "ge25", "ge35"):
        p, t = b[k] / 100, TARGETS[k] / 100; q += (p - t) ** 2 / (max(p * (1 - p), 1e-4) / ess + t * (1 - t) / N_CLINICAL)
    for k in ("rDLCO", "rFVC"):
        q += (np.arctanh(b[k]) - np.arctanh(TARGETS[k])) ** 2 / (1 / max(ess - 3, 1) + 1 / (N_CLINICAL - 3))
    return q + (b["ratio"] - TARGETS["ratio"]) ** 2 / (se_ratio ** 2 * 113 / ess) if np.isfinite(b["ratio"]) else np.inf


def wq(x, w, q):
    o = np.argsort(x); c = np.cumsum(w[o]) / w.sum()
    return float(np.interp(q, c, np.asarray(x, float)[o]))


def advanced(B, A2):
    lo = pd.concat([B[B.FVC < 50], A2[A2.FVC < 50]])
    return dict(PH_FVC_lt50=100 * (lo.mPAP >= 25).mean(), mPAP_gt40_FVC_lt50=100 * (lo.mPAP > 40).mean()) if len(lo) else dict(PH_FVC_lt50=np.nan, mPAP_gt40_FVC_lt50=np.nan)


def main(n_theta=6000, n_boot=2000, seed=0):
    os.makedirs(OUT, exist_ok=True); rng = np.random.default_rng(seed)
    B, A2 = final_visits(F, "big2"), final_visits(F, "adv2"); ci0 = bootstrap(B[band(B)].reset_index(drop=True)); se_ratio = (ci0["ratio"][1] - ci0["ratio"][0]) / 3.92
    # 1. the weighting against cohorts simulated with another prevalence of the lesion
    chk = []
    for tag, p in (("pv0.50", 0.50), ("pv0.85", 0.85)):
        S = final_visits(F, tag); sim, _ = weighted_benchmarks(S, np.ones(len(S))); wb, ess = weighted_benchmarks(B, weights(B.vasc_A, (p, THETA0[1], THETA0[2])))
        chk += [dict(check=f"p_vasc {p:.2f}", quantity=k, simulated=sim[k], weighted=wb[k], effective_cases=ess) for k in TARGETS]
    chk = pd.DataFrame(chk)
    # 2. posterior of the lesion parameters given the seven benchmarks
    TH = np.c_[rng.uniform(*PRIOR["p_vasc"], n_theta), np.exp(rng.uniform(*np.log(PRIOR["a_med"]), n_theta)), rng.uniform(*PRIOR["a_sig"], n_theta)]
    q = np.full(n_theta, np.inf); ess = np.zeros(n_theta); allin = np.zeros(n_theta, bool)
    for i, th in enumerate(TH):
        b, ess[i] = weighted_benchmarks(B, weights(B.vasc_A, th))
        if ess[i] >= 30:
            q[i] = chi2(b, ess[i], se_ratio)
            allin[i] = all(abs(b[k] - TARGETS[k]) <= 1.96 * (ci0[k][1] - ci0[k][0]) / 3.92 * np.sqrt(113 / ess[i]) for k in TARGETS)
    om = np.exp(-0.5 * (q - q.min())); om /= om.sum(); b0, e0 = weighted_benchmarks(B, np.ones(len(B)))
    post = [dict(parameter=n_, calibrated=THETA0[j], median=wq(TH[:, j], om, 0.5), lo95=wq(TH[:, j], om, 0.025), hi95=wq(TH[:, j], om, 0.975), prior_lo=PRIOR[n_][0], prior_hi=PRIOR[n_][1],
                 share_of_prior_range=(wq(TH[:, j], om, 0.975) - wq(TH[:, j], om, 0.025)) / (PRIOR[n_][1] - PRIOR[n_][0])) for j, n_ in enumerate(PRIOR)]
    mu = om @ TH; C = (TH - mu).T @ ((TH - mu) * om[:, None]); sd = np.sqrt(np.diag(C)); R = C / np.outer(sd, sd)
    extra = [dict(parameter="correlation p_vasc, a_med", median=R[0, 1]), dict(parameter="correlation p_vasc, a_sig", median=R[0, 2]), dict(parameter="correlation a_med, a_sig", median=R[1, 2]),
             dict(parameter="chi2 of the calibrated set (7 benchmarks)", median=chi2(b0, e0, se_ratio)), dict(parameter="lowest chi2 in the prior", median=float(q.min())),
             dict(parameter="share of the prior with the 7 benchmarks inside (%)", median=100 * allin.mean()), dict(parameter="effective draws of the posterior", median=1 / np.sum(om ** 2))]
    # lesion time constant: evidence of 1, 2 and 3 years, each averaged over the same parameter draws
    ev = {}
    for tau, tag in ((1.0, "tau1.0"), (2.0, "big2"), (3.0, "tau3.0")):
        D = final_visits(F, tag); qq = []
        for th in TH[:1500]:
            b, e = weighted_benchmarks(D, weights(D.vasc_A, th)); qq.append(chi2(b, e, se_ratio) if e >= 30 else np.inf)
        ev[tau] = float(np.mean(np.exp(-0.5 * np.array(qq))))
    extra += [dict(parameter=f"share of the evidence, time constant {t:g} y (%)", median=100 * v / sum(ev.values())) for t, v in ev.items()]
    P = pd.concat([pd.DataFrame(post), pd.DataFrame(extra)], ignore_index=True)
    # 4. intervals with the parameters fixed and with the parameters drawn from their posterior
    def resample(theta):
        wb, wa = weights(B.vasc_A, theta), weights(A2.vasc_A, theta)
        bb = B.iloc[rng.choice(len(B), len(B), p=wb / wb.sum())].reset_index(drop=True); aa = A2.iloc[rng.choice(len(A2), len(A2), p=wa / wa.sum())].reset_index(drop=True)
        m = bb[band(bb)].reset_index(drop=True); o = _one(m, rng) if len(m) > 10 else {k: np.nan for k in TARGETS}
        o["gt20"] = 100 * (m.mPAP > 20).mean() if len(m) else np.nan; o["lesion_present"] = 100 * (bb.vasc_A > 0).mean(); o.update(advanced(bb, aa)); return o
    fixed = pd.DataFrame([resample(THETA0) for _ in range(n_boot)]); idx = rng.choice(n_theta, n_boot, p=om); prop = pd.DataFrame([resample(TH[i]) for i in idx])
    pt = dict(_one(B[band(B)].reset_index(drop=True), np.random.default_rng(2)), **advanced(B, A2)); pt.update(b0); pt["gt20"] = 100 * (B.mPAP[band(B)] > 20).mean(); pt["lesion_present"] = 100 * (B.vasc_A > 0).mean()
    tg = dict(TARGETS)               # transplant candidates are compared in transplant_candidates.py, at matched FVC
    U = pd.DataFrame([dict(quantity=k, benchmark=tg.get(k, np.nan), estimate=pt[k], fixed_lo=np.nanpercentile(fixed[k], 2.5), fixed_hi=np.nanpercentile(fixed[k], 97.5),
                           with_parameters_lo=np.nanpercentile(prop[k], 2.5), with_parameters_hi=np.nanpercentile(prop[k], 97.5)) for k in fixed.columns])
    U["width_ratio"] = (U.with_parameters_hi - U.with_parameters_lo) / (U.fixed_hi - U.fixed_lo)
    U["benchmark_inside"] = [("" if np.isnan(t) else ("yes" if lo <= t <= hi else "no")) for t, lo, hi in zip(U.benchmark, U.with_parameters_lo, U.with_parameters_hi)]
    U.round(3).to_csv(os.path.join(OUT, "TableS27_parameter_uncertainty.tsv"), sep="\t", index=False)
    P.round(3).to_csv(os.path.join(OUT, "TableS28_lesion_parameters_posterior.tsv"), sep="\t", index=False)
    pd.DataFrame(np.c_[TH, om, q, ess, allin], columns=["p_vasc", "a_med", "a_sig", "weight", "chi2", "effective_cases", "all_inside"]).round(5).to_csv(os.path.join(OUT, "parameter_draws.tsv.gz"), sep="\t", index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
    print("weighting against simulated cohorts:"); print(chk.round(2).to_string(index=False)); print(); print(P.round(3).to_string(index=False)); print(); print(U.round(2).to_string(index=False))
    print("tables S27 and S28 written")
    return chk, P, U


if __name__ == "__main__":
    main()
