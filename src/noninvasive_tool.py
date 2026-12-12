#!/usr/bin/env python3
"""Individual, non-invasive estimate of pulmonary hypertension in fibrosing interstitial lung disease.

Inputs: FVC and DLCO (% predicted) are required; echocardiographic systolic pressure, pulmonary artery diameter on CT,
BNP, right ventricular fractional area change and right atrial area are optional, in any combination.
Right heart catheterisation is never an input: it is used only to fit the measurement models and to score the tool.

Structure (Bayes):
    p(state | data)  ∝  prior_LuPNet(state)  x  p(FVC, DLCO | state)  x  prod_k p(x_k | mPAP(state))
  - prior: the simulated visits of the manuscript cohorts (big2 and adv2, established disease), each with its lung
    lost, effective lesion, FVC, DLCO, mPAP and PVR. The share of visits with PH is re-weighted to the prevalence of
    the population the tool is used in (--prevalence, or the training folds in cross-validation).
  - FVC and DLCO: measurement noise (5 points) plus the inter-individual spread of the healthy baseline (13% and 15%,
    supplement table S8), because the model gives % of the case's own baseline and patients give % predicted.
  - optional inputs: x_k = a_k + b_k mPAP + noise, fitted on catheterised patients (training folds only).
What the model adds to the estimate: mPAP with an interval, the probability of a relevant vasculopathy, and the split
of the pressure into what the lost lung explains and what the lesion adds, from the partial dependence surface
mPAP = F(lung lost, effective lesion) of the simulations (R2 0.998).

    python3 src/noninvasive_tool.py --clinical patients.xlsx        # cross-validation and tables
Columns of the clinical file are mapped in COLS; the file is not part of the repository.
"""
import argparse, os, sys, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cohort_io import cases, usable, effective_lesion

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
OUT = os.path.join(ROOT, "results", "figures")
SYN_OUT = os.path.join(ROOT, "results", "synthetic")      # outputs of a synthetic clinical file never share a folder with real ones
from ph_stats import SD_PFT, SPREAD
OPTIONAL = ["sPAP_echo", "PA_diam", "logBNP", "RV_FAC", "RA_area"]
EXTRA = ["S_wave", "RV_mid"]              # tricuspid S' wave (cm/s) and mid diameter of the right ventricle (cm): linear echo measurements
# the two sets the tool reports for every patient: what a patient already has, and that plus a blood test and two linear echo measurements
MINIMUM = ["PA_diam"]; COMPACT = ["PA_diam", "logBNP", "S_wave", "RV_mid"]
COLS = {"FVC": "FVC (%)", "DLCO": "DLCO aj (%)", "mPAP": "PmAP", "PVR": "RVP (UW)", "PAWP": "Cuña", "sPAP_echo": "PSAP",
        "PA_diam": "Diámetro AP (mm)", "BNP": "BNP (pg/mL)", "RV_FAC": "FACVD (%)", "RA_area": "ÁREA_AD(CM2)",
        "S_wave": "ONDA S TRICUSPIUDEA (CM/S)", "RV_mid": "VD DIAM MEDIO",
        "pattern": "Patrón tomográfico", "dx": "Diagnóstico", "ID": "ID"}


# ------------------------------------------------------------------ reference (prior) and partial dependence surface
# reference cohorts of each tomographic pattern; "other" and any pattern without its own cohort use the calibrated set
REFERENCE_TAGS = {"UIP": ("big2_uip", "adv2_uip"), "NSIP": ("big2_nsip", "adv2_nsip"), "other": ("big2", "adv2")}
# cohorts drawn with severe lesions only (every case has one, median severity 15): they give the reference visits between 45 and
# 65 mmHg, which the manuscript cohorts hardly contain. They say nothing about prevalence and are used only with the severity
# prior, which re-weights the reference to the distribution of mPAP of the population the tool is used in.
SEVERE_TAGS = {"UIP": ("sev2_uip",), "NSIP": ("sev2_nsip",), "other": ("sev2",)}
COHORTS = os.environ.get("LUPNET_COHORTS") or os.path.join(ROOT, "results", "ph_cohorts")


def trajectory_points(tags=("big2", "adv2", "hom", "big2_uip", "big2_nsip", "adv2_uip", "adv2_nsip", "sev2", "sev2_uip", "sev2_nsip")):
    rows = []
    for tag in tags:
        for i, d in cases(COHORTS, tag):
            r0 = d.iloc[0]; d = d.assign(_Aeff=effective_lesion(d))                         # severity as applied
            for _, x in d.iloc[1:][usable(d).iloc[1:].values].iterrows():
                rows.append(dict(case=f"{tag}{i}", tag=tag, lost=1 - x.healthy, Aeff=float(x._Aeff),
                                 mPAP=x.mPAP, PVR=x.PVR, FVC=100 * x.FVC / r0.FVC, DLCO=100 * x.DLCO / r0.DLCO, SpO2=100 * x.SaO2))
    return pd.DataFrame(rows)


def surface(T):
    """mPAP = F(lung lost, effective lesion): gradient-boosted fit to every simulated visit."""
    from sklearn.ensemble import HistGradientBoostingRegressor
    em = HistGradientBoostingRegressor(max_iter=400, learning_rate=0.06, min_samples_leaf=20, random_state=0).fit(T[["lost", "Aeff"]], T.mPAP)
    return em, float(em.score(T[["lost", "Aeff"]], T.mPAP))


def reference(T, per_case=25, tags=("big2", "adv2")):
    """Visits in established disease of the cohorts with vasculopathy prior (as the published calculator)."""
    R = T[T.tag.isin(list(tags)) & (T.lost >= 0.15) & (T.lost <= 0.88)]
    keep = []
    for _, g in R.groupby("case", sort=False):
        keep.extend(g.index[np.linspace(0, len(g) - 1, min(per_case, len(g))).round().astype(int)])
    R = R.loc[keep].reset_index(drop=True)
    # one vote per simulated case: a case seen at 25 visits must not weigh 25 times a case seen at one (mean weight 1)
    R["cw"] = 1.0 / R.groupby("case")["case"].transform("size"); R["cw"] = R.cw / R.cw.mean()
    return R


def case_weights(R):
    return R["cw"].values if "cw" in R else np.ones(len(R))


# ------------------------------------------------------------------ measurement models and posterior
def fit_obs(train):
    """x = a + b mPAP + N(0, sd), per optional input, from catheterised patients."""
    M = {}
    for k in OPTIONAL + EXTRA:
        if k not in train:
            continue
        s = np.isfinite(train[k].astype(float)) & train.mPAP.notna()      # a BNP of 0 has no logarithm: not an observation
        if s.sum() < 8:
            continue
        b, a = np.polyfit(train.mPAP[s], train[k][s], 1)
        M[k] = (a, b, float(np.std(train[k][s] - (a + b * train.mPAP[s]), ddof=2)))
    return M


PH_MMHG = 20.0            # pulmonary hypertension is mPAP above this (2022 ESC/ERS); 25 mmHg and above is kept as a severity class
EDGES = np.array([-np.inf, 20, 25, 35, 45, np.inf])       # mPAP classes of the severity prior, mmHg


def severity_weights(R, mpap_population, pseudo=0.5):
    """Prior weights that give the reference visits the distribution of mPAP of the population the tool is used in
    (five classes; `pseudo` counts per class keep an empty class from being excluded)."""
    cp = np.histogram(mpap_population, EDGES)[0] + pseudo; cp = cp / cp.sum()
    cw = case_weights(R); cr = np.histogram(R.mPAP.values, EDGES, weights=cw)[0] / cw.sum()
    k = np.digitize(R.mPAP.values, EDGES[1:-1])
    return cp[k] / np.maximum(cr[k], 1e-9)


def posterior(R, row, use, M, prevalence=None, prior_w=None):
    """Weights of the reference visits given a patient's data. `use`: optional inputs to include."""
    ll = np.zeros(len(R))
    for k in ("FVC", "DLCO"):
        sd = np.hypot(SD_PFT, SPREAD[k] * R[k].values)
        ll += -0.5 * ((R[k].values - row[k]) / sd) ** 2 - np.log(sd)
    for k in use:
        if k in M and np.isfinite(float(row[k])):
            a, b, sd = M[k]; ll += -0.5 * ((a + b * R.mPAP.values - row[k]) / sd) ** 2
    cw = case_weights(R); w = np.exp(ll - ll.max()) * cw
    if prior_w is not None:
        w = w * prior_w
    elif prevalence is not None:
        ph = R.mPAP.values > PH_MMHG; p0 = float((cw * ph).sum() / cw.sum())
        w = w * np.where(ph, prevalence / p0, (1 - prevalence) / (1 - p0))
    return w / w.sum()


def discrepancy_sd(est, var, measured):
    """SD of what the reference does not explain in catheterised patients: their squared error beyond the variance of
    the estimate. It widens the interval of a new patient (summarise, extra_sd)."""
    return float(np.sqrt(max(0.0, np.mean((np.asarray(measured, float) - np.asarray(est, float)) ** 2) - np.mean(var))))


def summarise(R, w, F=None, extra_sd=0.0):
    """Estimate from the weighted reference visits. With extra_sd > 0 the interval (lo, hi) and the probabilities (pPH,
    pPH20) are those of one distribution: the reference visits spread by the discrepancy between the reference and
    catheterised patients, which holds what the model lacks and the error of the catheter measurement (SD_MPAP). They
    are therefore statements about the pressure a catheterisation would read. lo_ref, hi_ref, pPH_ref and pPH20_ref
    keep the reference alone (uncertainty of the simulated state only)."""
    o = np.argsort(R.mPAP.values); cw = np.cumsum(w[o]); m = R.mPAP.values
    mean = float((w * m).sum()); lo = float(m[o][np.searchsorted(cw, 0.05)]); hi = float(m[o][min(np.searchsorted(cw, 0.95), len(m) - 1)])
    lo_ref, hi_ref = lo, hi
    if extra_sd > 0:
        from scipy.stats import norm
        g = np.linspace(m.min() - 4 * extra_sd, m.max() + 4 * extra_sd, 300); k = w > 1e-9 * w.max()
        cdf = (w[k][None, :] * norm.cdf((g[:, None] - m[k][None, :]) / extra_sd)).sum(1) / w[k].sum()
        lo, hi = (float(v) for v in np.interp([0.05, 0.95], cdf, g))
        above = lambda thr: float((w[k] * norm.sf((thr - m[k]) / extra_sd)).sum() / w[k].sum())
        p25, p20 = above(25.0), above(20.0)
    else:
        p25, p20 = float((w * (m >= 25)).sum()), float((w * (m > 20)).sum())
    out = dict(mPAP=mean, lo=lo, hi=hi, lo_ref=lo_ref, hi_ref=hi_ref, var=float((w * m ** 2).sum() - mean ** 2),
               pPH_ref=float((w * (m >= 25)).sum()), pPH20_ref=float((w * (m > 20)).sum()),
               pPH=p25, pPH20=p20, pVasc=float((w * (R.Aeff.values >= 1)).sum()),
               PVR=float((w * R.PVR.values).sum()), lost=float((w * R.lost.values).sum()))
    if F is not None:
        f0 = F.predict(np.c_[R.lost.values, np.zeros(len(R))]); base = float(F.predict(np.array([[0.05, 0.0]]))[0])
        out.update(baseline=base, from_lung_lost=float((w * (f0 - base)).sum()), from_lesion=float((w * (m - f0)).sum()))
    return out


# ------------------------------------------------------------------ clinical file
def load_clinical(path):
    ext = os.path.splitext(path)[1].lower()
    d = pd.read_csv(path, sep="\t" if ext in (".tsv", ".txt") else ",") if ext in (".tsv", ".txt", ".csv") else pd.read_excel(path)
    d.columns = [str(c).strip() for c in d.columns]
    P = pd.DataFrame({k: d[v] for k, v in COLS.items() if v in d.columns})
    for k in P.columns.difference(["pattern", "dx", "ID"]):
        P[k] = pd.to_numeric(P[k], errors="coerce")
    for k in ["BNP"] + [k for k in OPTIONAL + EXTRA if k != "logBNP"]:
        if k not in P:
            P[k] = np.nan                                                # a file without the column: the input is missing for everyone
    P["PA_diam"] = P.PA_diam.where(P.PA_diam > 0); P["logBNP"] = np.log(P.BNP.where(P.BNP > 0))      # 0 is not a measurement
    pat = P.pattern.astype(str).str.upper()
    P["group"] = np.where(pat.str.contains("NIU"), "UIP", np.where(pat.str.contains("NINE"), "NSIP", "other"))
    return P


def is_synthetic(P):
    """True for the synthetic clinical file (every ID starts with SYN-)."""
    return bool(len(P)) and bool(P.ID.astype(str).str.startswith("SYN-").all())


def output_dir(P):
    d = SYN_OUT if is_synthetic(P) else OUT; os.makedirs(d, exist_ok=True)
    return d


def references_by_pattern(T, severe=False):
    """One reference per tomographic pattern; falls back to the calibrated set when a pattern cohort is absent.
    severe: add the severe-lesion cohort of the pattern (of the calibrated set when the pattern has none)."""
    have = set(T.tag.unique()); out = {}
    for g, tags in REFERENCE_TAGS.items():
        present = tuple(t for t in tags if t in have)          # the advanced cohort of a pattern is used when it exists
        if severe:
            sv = tuple(t for t in SEVERE_TAGS[g] if t in have) or tuple(t for t in SEVERE_TAGS["other"] if t in have)
            present = (present if present else REFERENCE_TAGS["other"]) + sv
        out[g] = reference(T, tags=present if present else REFERENCE_TAGS["other"])
    return out


def cross_validate(P, R, sets, n_rep=20, k=5, seed=0, prior="prevalence"):
    """Repeated k-fold: measurement models and prevalence from the training folds; scores on the held-out patients.
    Returns one row per input set and the out-of-fold estimates of every patient (mean over repeats)."""
    from sklearn.metrics import roc_auc_score
    from sklearn.linear_model import LogisticRegression
    from sklearn.preprocessing import StandardScaler
    from sklearn.pipeline import make_pipeline
    V = P.dropna(subset=["FVC", "DLCO", "mPAP"]).reset_index(drop=True); y = (V.mPAP > PH_MMHG).values; y25 = (V.mPAP >= 25).values
    rng = np.random.default_rng(seed); res, per = [], {}
    FOLDS = [rng.permutation(len(V)) % k for _ in range(n_rep)]          # the same partitions for every set of inputs: comparisons are paired
    for name, use in sets.items():
        if use and V[use].notna().sum().min() < 8:                       # an input of the set is absent from the file
            continue
        est = np.zeros((n_rep, len(V))); pph = np.zeros_like(est); lo = np.zeros_like(est); hi = np.zeros_like(est); plr = np.full_like(est, np.nan)
        lor = np.zeros_like(est); hir = np.zeros_like(est); sdd = []; pph20 = np.zeros_like(est); pphr = np.zeros_like(est); pphr20 = np.zeros_like(est)
        cc = V[["FVC", "DLCO"] + use].notna().all(axis=1).values                 # complete cases, for the regression
        for r in range(n_rep):
            fold = FOLDS[r]
            for f in range(k):
                tr, te = np.where(fold != f)[0], np.where(fold == f)[0]
                M = fit_obs(V.iloc[tr]); prev = float(y[tr].mean())
                PW = {g: severity_weights(Rg, V.mPAP.values[tr]) for g, Rg in R.items()} if prior == "severity" else None
                # discrepancy between the reference and patients, from the training folds only
                tr_s = [summarise(R[V.group.iloc[j]], posterior(R[V.group.iloc[j]], V.iloc[j], use, M, prev, PW[V.group.iloc[j]] if PW else None)) for j in tr]
                sd_d = discrepancy_sd([s["mPAP"] for s in tr_s], [s["var"] for s in tr_s], V.mPAP.values[tr]); sdd.append(sd_d)
                for j in te:
                    g = V.group.iloc[j]; Rj = R[g]                                  # reference of the patient's pattern
                    s = summarise(Rj, posterior(Rj, V.iloc[j], use, M, prev, PW[g] if PW else None), extra_sd=sd_d)
                    est[r, j], pph[r, j], lo[r, j], hi[r, j], lor[r, j], hir[r, j] = s["mPAP"], s["pPH"], s["lo"], s["hi"], s["lo_ref"], s["hi_ref"]
                    pph20[r, j], pphr[r, j], pphr20[r, j] = s["pPH20"], s["pPH_ref"], s["pPH20_ref"]
                trc = tr[cc[tr]]; tec = te[cc[te]]
                if len(tec) and len(np.unique(y[trc])) == 2:
                    lr = make_pipeline(StandardScaler(), LogisticRegression(max_iter=1000)).fit(V.iloc[trc][["FVC", "DLCO"] + use], y[trc])
                    plr[r, tec] = lr.predict_proba(V.iloc[tec][["FVC", "DLCO"] + use])[:, 1]
        m = V.mPAP.values
        def auc_safe(y_, sc):                                              # NaN where a score is missing or one class is absent
            ok = np.isfinite(sc); return roc_auc_score(y_[ok], sc[ok]) if ok.any() and 0 < y_[ok].sum() < ok.sum() else np.nan
        auc = [roc_auc_score(y, pph20[r]) for r in range(n_rep)]          # the outcome is mPAP > 20 mmHg
        auc_cc = [auc_safe(y[cc], pph20[r][cc]) for r in range(n_rep)]
        auc_lr = [auc_safe(y[cc], plr[r][cc]) for r in range(n_rep)]
        # pre-capillary PH needs the wedge pressure and the resistance in the reference outcome (patients who have both)
        nan = pd.Series(np.nan, index=V.index)                             # a file without wedge pressure or resistance has no such outcome
        wedge, pvr = (V["PAWP"] if "PAWP" in V else nan), (V["PVR"] if "PVR" in V else nan)
        hemo = (wedge.notna() & pvr.notna()).values
        pre25 = ((V.mPAP >= 25) & (wedge <= 15) & (pvr > 3)).values; pre20 = ((V.mPAP > 20) & (wedge <= 15) & (pvr > 2)).values
        def auc_of(y_, score):
            ok = hemo & np.isfinite(score[0]); two = ok.any() and 0 < y_[ok].sum() < ok.sum()
            return float(np.mean([roc_auc_score(y_[ok], sc[ok]) for sc in score])) if two else np.nan
        res.append(dict(inputs=name, n=len(V), AUC_LuPNet=np.mean(auc), AUC_min=np.min(auc), AUC_max=np.max(auc),
                        AUC_reference_only=np.mean([roc_auc_score(y, pphr20[r]) for r in range(n_rep)]), n_without_PH=int((~y).sum()),
                        AUC_25=np.mean([roc_auc_score(y25, pph[r]) for r in range(n_rep)]), n_below_25=int((~y25).sum()),
                        n_haemodynamics=int(hemo.sum()), n_precapillary_25=int(pre25[hemo].sum()), AUC_precapillary_25=auc_of(pre25, pph),
                        n_precapillary_20=int(pre20[hemo].sum()), AUC_precapillary_20=auc_of(pre20, pph20),
                        MAE_mPAP=np.mean(np.abs(est - m)), bias=np.mean(est - m), coverage90=np.mean((m >= lo) & (m <= hi)),
                        coverage90_reference_only=np.mean((m >= lor) & (m <= hir)), discrepancy_sd=np.mean(sdd), interval_width=np.mean(hi - lo),
                        n_complete=int(cc.sum()), AUC_LuPNet_complete=np.nanmean(auc_cc), AUC_logistic_complete=np.nanmean(auc_lr)))
        per[name] = pd.DataFrame(dict(ID=V.ID, group=V.group, mPAP=m, est=est.mean(0), lo=lo.mean(0), hi=hi.mean(0), pPH=pph20.mean(0), pPH25=pph.mean(0)))      # pPH: probability of mPAP > 20 mmHg
    return pd.DataFrame(res), per, V


def compare_inputs(per, reference="FVC + DLCO", n_boot=2000, seed=0):
    """Paired comparison of every set of inputs with the reference set: same patients, same partitions. Difference in
    area under the ROC curve (mPAP > 20 mmHg) and in absolute error of mPAP, with 95% intervals and two-sided P from a
    bootstrap of patients. Two identical configurations give a difference of exactly 0."""
    from sklearn.metrics import roc_auc_score
    A = per[reference]; y = (A.mPAP.values > PH_MMHG).astype(int); m = A.mPAP.values; rng = np.random.default_rng(seed); rows = []
    idx = [i for i in (rng.integers(0, len(y), len(y)) for _ in range(n_boot)) if 0 < y[i].sum() < len(i)]
    for name, B in per.items():
        if name == reference:
            continue
        d_auc = roc_auc_score(y, B.pPH.values) - roc_auc_score(y, A.pPH.values); ea, eb = np.abs(A.est.values - m), np.abs(B.est.values - m)
        ba = np.array([roc_auc_score(y[i], B.pPH.values[i]) - roc_auc_score(y[i], A.pPH.values[i]) for i in idx]); bm = np.array([np.mean(eb[i] - ea[i]) for i in idx])
        pv = lambda b: 1.0 if np.all(b == 0) else float(min(1.0, 2 * min(np.mean(b <= 0), np.mean(b >= 0))))
        rows.append(dict(inputs=name, against=reference, n=len(y), dAUC=d_auc, dAUC_lo=np.percentile(ba, 2.5), dAUC_hi=np.percentile(ba, 97.5), P_AUC=pv(ba),
                         dMAE=float(np.mean(eb - ea)), dMAE_lo=np.percentile(bm, 2.5), dMAE_hi=np.percentile(bm, 97.5), P_MAE=pv(bm)))
    return pd.DataFrame(rows)


SETS = {"FVC + DLCO": [], "+ echo sPAP": ["sPAP_echo"], "+ PA diameter": ["PA_diam"], "+ BNP": ["logBNP"], "+ RV FAC": ["RV_FAC"],
        "+ PA diameter + BNP": ["PA_diam", "logBNP"], "+ all optional": OPTIONAL, "+ S' wave": ["S_wave"], "+ RV mid diameter": ["RV_mid"],
        "compact (+ PA diameter, BNP, S' wave, RV mid diameter)": COMPACT}

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--clinical", required=True); ap.add_argument("--reps", type=int, default=20)
    ap.add_argument("--reference", default="pattern", choices=["pattern", "calibrated"],
                    help="pattern: UIP and NSIP patients use the cohort of their pattern; calibrated: every patient uses the manuscript cohorts")
    ap.add_argument("--prior", default="severity", choices=["severity", "prevalence"],
                    help="severity: the reference takes the mPAP distribution of the catheterised population (training folds); "
                         "prevalence: only the share of visits with PH is matched")
    ap.add_argument("--severe", action="store_true", help="add the severe-lesion cohorts (sev2, sev2_uip, sev2_nsip) to the reference; needs --prior severity")
    a = ap.parse_args()
    if a.severe and a.prior != "severity":
        sys.exit("--severe needs --prior severity: the severe-lesion cohorts do not carry the prevalence of the disease")
    suf = ("" if a.reference == "pattern" else "_calibrated") + ("" if a.prior == "severity" else "_prevalence") + ("_severe" if a.severe else "")
    T = trajectory_points()
    if a.severe and not T.tag.isin([t for v in SEVERE_TAGS.values() for t in v]).any():
        sys.exit("--severe: no severe-lesion cohort found; generate them with WHAT=severe bash scripts/cohorts_local.sh")
    RP = references_by_pattern(T, a.severe) if a.reference == "pattern" else {g: reference(T, tags=REFERENCE_TAGS["other"] + (SEVERE_TAGS["other"] if a.severe else ())) for g in REFERENCE_TAGS}
    have = set(T.tag.unique())
    FP = {g: surface(T[T.tag.isin([t for t in tags if t in have] + (["hom"] if g == "other" else []))])
          for g, tags in REFERENCE_TAGS.items() if any(t in have for t in tags)}
    for g in RP:
        print(f"reference {g}: {len(RP[g])} simulated visits of {RP[g].case.nunique()} cases" + (f"; surface R2 {FP[g][1]:.3f}" if g in FP else ""))
    P = load_clinical(a.clinical); OUT = output_dir(P)
    if is_synthetic(P):
        print("synthetic clinical file: outputs go to results/synthetic/ and are not results")
    S, per, V = cross_validate(P, RP, SETS, n_rep=a.reps, prior=a.prior)
    S.round(3).to_csv(os.path.join(OUT, f"TableS22_noninvasive_tool_cv{suf}.tsv"), sep="\t", index=False); print(S.round(2).to_string(index=False))
    CMP = compare_inputs(per); CMP.round(3).to_csv(os.path.join(OUT, f"TableS22_paired_comparison{suf}.tsv"), sep="\t", index=False)
    print("paired comparison with FVC + DLCO (same patients and partitions):"); print(CMP.round(3).to_string(index=False))
    M = fit_obs(V)
    pd.DataFrame([dict(input=k, intercept=v[0], slope_per_mmHg=v[1], sd=v[2]) for k, v in M.items()]).round(3).to_csv(os.path.join(OUT, "TableS23_measurement_models.tsv"), sep="\t", index=False)
    rep = []; named = (("", OPTIONAL), ("_minimum", MINIMUM), ("_compact", COMPACT))    # every optional input, and the two sets of the report
    for j, row in V.iterrows():
        g = row.group; F = FP.get(g, FP["other"])[0]; rest = V.drop(index=j)          # models and prior without this patient
        Mj = fit_obs(rest); prevj = float((rest.mPAP > PH_MMHG).mean())
        pw = severity_weights(RP[g], rest.mPAP.values) if a.prior == "severity" else None
        PWr = {q: severity_weights(RP[q], rest.mPAP.values) for q in RP} if a.prior == "severity" else None
        out = dict(ID=row.ID, group=g, FVC=row.FVC, DLCO=row.DLCO, mPAP_RHC=row.mPAP, PVR_RHC=row.PVR)
        for tag, use in named:
            rs = [summarise(RP[x.group], posterior(RP[x.group], x, use, Mj, prevj, PWr[x.group] if PWr else None)) for _, x in rest.iterrows()]
            sd_d = discrepancy_sd([q["mPAP"] for q in rs], [q["var"] for q in rs], rest.mPAP.values)
            s = summarise(RP[g], posterior(RP[g], row, use, Mj, prevj, pw), F, extra_sd=sd_d)
            if tag:                                                      # the two sets: estimate, 90% interval, probabilities and the inputs the patient has
                out.update({k + tag: s[k] for k in ("mPAP", "lo", "hi", "pPH", "pPH20")}); out["inputs" + tag] = int(sum(np.isfinite(float(row[k])) for k in use))
            else:
                out.update(s)
        rep.append(out)
    pd.DataFrame(rep).round(2).to_csv(os.path.join(OUT, f"TableS24_individual_report{suf}.tsv"), sep="\t", index=False)
    for name, df in per.items():
        df.round(2).to_csv(os.path.join(OUT, f"cv{suf}_" + name.replace("+", "plus").replace(" ", "_") + ".tsv"), sep="\t", index=False)
    print(f"tables S22-S24 written to {os.path.relpath(OUT, ROOT)}/")
