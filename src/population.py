#!/usr/bin/env python3
"""From simulated lungs to populations of patients.

A simulated case has a known loss of lung, a lesion and a left atrial pressure. A published cohort reports what was measured
in patients who differ in more than that. This module adds the differences that the first cohorts left out:

  - left atrial pressure: one value per patient (8 mmHg in every case before);
  - FVC reflects the extent of fibrosis only in part: correlation of -0.60 between fibrosis on CT and FVC (`fvc_fibrosis_r`),
    which leaves a spread of 13 points that fibrosis does not explain, the same in every cohort;
  - DLCO varies between patients for reasons other than fibrosis and the lesion (level, spread and correlation with the
    rest of FVC, fitted to the trial of 488 patients);
  - measurement error of catheterisation, 2.5 mmHg for mPAP and wedge pressure.

    python3 src/population.py fit                     # lesion and measurement parameters by location (--boot 40: ranges, table S36)
    python3 src/population.py check                   # full simulations of results/population against the published cohorts (table S34)
    python3 src/population.py check --clinical FILE   # the same with the patients of this study (aggregate values)
    python3 src/population.py findings                # paired effects of fibrosis, lesion and location (table S35)
    python3 src/population.py export                  # results/population_export.tar.gz: the columns needed for the article

PH is mPAP > 20 mmHg (`gt20`). `fit` uses only the trial (`use: calibration`); the other cohorts are predictions. The cohorts of results/population
(WHAT=population of scripts/cohorts_local.sh) draw the lesion from a wide design; `fit` works on surfaces fitted to them, and `check`
and `findings` score the simulated cases themselves, weighted from the design to the calibrated lesion.
"""
import argparse, functools, io, json, os, sys, tarfile
import numpy as np, pandas as pd
from scipy.optimize import brentq, fsolve, minimize
from scipy.stats import norm, spearmanr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cohort_io import cases, effective_lesion, last_visit, usable
from ph_stats import SD_MPAP
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); COHORTS = os.path.join(ROOT, "results", "ph_cohorts")
POP = os.environ.get("LUPNET_POPULATION") or os.path.join(ROOT, "results", "population"); FIG = os.path.join(ROOT, "results", "figures")
PUBLISHED = json.load(open(os.path.join(ROOT, "data", "published_cohorts.json"))); R_FIB = PUBLISHED["fvc_fibrosis_r"]["value"]; SD_REST = np.sqrt(1 - R_FIB ** 2) * PUBLISHED["fvc_fibrosis_r"]["sd_FVC"]      # FVC not explained by fibrosis
CALIBRATION = os.path.join(ROOT, "data", "population_calibration.json"); NEW = os.path.join(POP, "population_calibration.json")      # NEW: fitted to results/population, used when it exists
TRAIN = {"diffuse": ("big2", "adv2", "hom", "het", "pv0.85"), "mixed": ("big2_mix50", "adv2_mix50"), "field": ("big2_field", "adv2_field")}
SCALE = {"diffuse": 1.0, "mixed": 2.0, "field": 5.8, "scar": 1.0, "none": 0.0}      # a_scale of each location
PRED = ("raghu", "unos", "shorr", "zisman", "furukawa"); LAP_REF, LAP_MIN, SE = 8.0, 1.0, SD_MPAP
PH = 20.0; LAP_SLOPE = {"grad": -0.011, "DLCO": 0.016}      # relative change per mmHg of LAP; measured in pop_lap4 and pop_lap16 when they exist


# ------------------------------------------------------------------ what is measured in a patient
def source(c):
    """Mean and SD of FVC before the entry criterion of the cohort, so that the patients admitted have the published values."""
    (m, s), a = c["FVC"], c.get("FVC_min")
    if a is None: return m, s
    def gap(v):
        k = (a - v[0]) / v[1]; h = norm.pdf(k) / norm.sf(k); return [v[0] + v[1] * h - m, v[1] * np.sqrt(max(1 + k * h - h * h, 1e-9)) - s]
    return tuple(fsolve(gap, [m - 5, s + 4]))


def explained(sd):
    """SD of the FVC explained by the extent of fibrosis in a cohort."""
    return np.sqrt(max(sd ** 2 - SD_REST ** 2, 25.0))


def observe(fvc, dlco, grad, lap, q, z):
    """Measured FVC, DLCO, mPAP and wedge pressure. fvc, dlco: % of the healthy lung of the same case; grad: mPAP - LAP;
    q: DLCO level, spread and correlation; z: four standard normal vectors."""
    f = fvc + SD_REST * z[0]; s, r = q["dlco_sd"], q["dlco_rho"]
    d = dlco * q["dlco_level"] * np.exp(s * (r * z[0] + np.sqrt(1 - r ** 2) * z[1]) - s ** 2 / 2)
    return pd.DataFrame(dict(FVC=f, DLCO=d, mPAP=lap + grad + SE * z[2], wedge=lap + SE * z[3]))


def score(P, thr, w=None):
    """The quantities that the cohorts report."""
    w = np.ones(len(P)) if w is None else np.asarray(w, float); w = w / w.sum(); m, f, d = P.mPAP.values, P.FVC.values, P.DLCO.values; R = np.minimum(f / d, 8)
    av = lambda x, s=slice(None): (w[s] * x[s]).sum() / w[s].sum() if w[s].sum() > 0 else np.nan
    def r(x, y): a, b = x - av(x), y - av(y); return av(a * b) / np.sqrt(av(a * a) * av(b * b))
    pc = lambda s: 100 * w[s].sum(); h, sev = m >= thr, m > 40
    return dict(lt20=pc(m < 20), b20_25=pc((m >= 20) & (m < 25)), ge25=pc(m >= 25), ge35=pc(m >= 35), gt40=pc(sev), gt20=pc(m > 20), ge20=pc(m >= 20), ge_threshold=pc(h), mean=av(m), sd=np.sqrt(av((m - av(m)) ** 2)),
                r_DLCO=r(d, m), r_FVC=r(f, m), r_ratio=r(R, m), r_FVC_DLCO=r(f, d), dFVC=av(f, h) - av(f, ~h), DLCO_ratio=av(d, h) / av(d, ~h), DLCO_noPH=av(d, ~h), sd_DLCO=np.sqrt(av((d - av(d)) ** 2)),
                ratio_PH=av(R, h), ratio_noPH=av(R, ~h), wedge15_PH=100 * av((P.wedge.values > 15) * 1.0, h), wedge15=pc(P.wedge.values > 15), wedge_noPH=av(P.wedge.values, ~h), wedge_PH=av(P.wedge.values, h))


def plausible(P, c):
    """Range of the measurements and entry criteria of the cohort."""
    return (((P.DLCO > 8) | c.get("no_DLCO", False)) & (P.FVC > c.get("FVC_min", 15)) & (P.FVC < 130) & (P.wedge <= c.get("wedge_max", 99))).values


# ------------------------------------------------------------------ surfaces, for the fit
def basis(L, A):
    a = np.log1p(A); return np.stack([L ** i * a ** j for i in range(6) for j in range(6) if i + j <= 7], 1)


class Surface:
    """mPAP - LAP and DLCO as functions of lung lost and effective lesion, from every visit of the cohorts of one location."""
    def __init__(self, where):
        T = []; new = n_cases(f"pop_{where}") >= MIN_FIT and n_cases("pop_none") >= MIN_FIT; folder = POP if new else COHORTS; k_lap = lap_slope()
        for tag in (("pop_none", f"pop_{where}") if new else TRAIN[where]):
            for _, d in cases(folder, tag):
                r0 = d.iloc[0]; ok = usable(d).values.copy(); ok[0] = False; lap = float(d.LAP.iloc[0]) if "LAP" in d else LAP_REF; k = {q: np.exp(-v * (lap - LAP_REF)) for q, v in k_lap.items()}
                T.append(pd.DataFrame(dict(lost=1 - d.healthy, A=effective_lesion(d), grad=(d.mPAP - lap) * k["grad"], FVC=100 * d.FVC / r0.FVC, DLCO=100 * d.DLCO / r0.DLCO * k["DLCO"], years=d.years))[ok])
        T = pd.concat(T, ignore_index=True); T = T[T.grad < 70].reset_index(drop=True); X = basis(T.lost.values, T.A.values); self.where, self.Amax, self.k_lap = where, T.A.max(), k_lap
        self.c = {k: np.linalg.lstsq(X, np.log(T[k].values), rcond=None)[0] for k in ("grad", "DLCO")}
        self.lim = {k: (np.log(T[k].min()), np.log(T[k].max())) for k in self.c}      # no extrapolation beyond the simulated values
        self.r2 = {k: 1 - ((T[k] - np.exp(X @ c)) ** 2).sum() / ((T[k] - T[k].mean()) ** 2).sum() for k, c in self.c.items()}
        g = np.linspace(0.02, 0.88, 300); f = np.polyval(np.polyfit(T.lost, T.FVC, 4), g); o = np.argsort(f); self.f, self.g = f[o], g[o]
        T = T[T.lost.between(0.03, 0.88)]; b = np.clip((T.lost.values * 40).astype(int), 0, 39)            # years to reach each loss of lung
        self.years = np.array([np.quantile(T.years.values[b == j] if (b == j).sum() > 3 else T.years.values, np.linspace(0, 1, 21)) for j in range(40)])

    def at(self, k, X):
        return np.clip(X @ self.c[k], *self.lim[k])

    def draw(self, x, cohort, U):
        """A population of len(U) patients with parameters x and the FVC of a published cohort."""
        mu, sd = source(PUBLISHED[cohort]); s = explained(sd); a, b = norm.cdf([(self.f[0] - mu) / s, (self.f[-1] - mu) / s])
        f = mu + s * norm.ppf(np.clip(a + U["u"] * (b - a), 1e-9, 1 - 1e-9)); L = np.interp(f, self.f, self.g)
        y = self.years[np.clip((L * 40).astype(int), 0, 39), U["k"]]
        A = np.where(U["p"] < x["p_vasc"], x["a_med"] * np.exp(x["a_sig"] * U["z"]), 0) * SCALE[self.where] * (1 - np.exp(-(y + 10 * U["t"]) / 2.0)); X = basis(L, np.minimum(A, self.Amax))
        wm, ws = PUBLISHED[cohort].get("wedge", (x["lap_mean"], np.hypot(x["lap_sd"], SE))); lap = np.maximum(wm + np.sqrt(max(ws ** 2 - SE ** 2, 1)) * U["w"], LAP_MIN)
        P = observe(f, np.exp(self.at("DLCO", X) + self.k_lap["DLCO"] * (lap - LAP_REF)), np.exp(self.at("grad", X) + self.k_lap["grad"] * (lap - LAP_REF)), lap, x, U["e"]); return P[plausible(P, PUBLISHED[cohort])]


def uniforms(n=40000, seed=1):
    g = np.random.default_rng(seed); return dict(u=g.random(n), p=g.random(n), z=g.normal(size=n), t=g.random(n), k=g.integers(0, 21, n), w=g.normal(size=n), e=g.normal(size=(4, n)))


# standard errors of the trial (n = 488); wedge of patients without PH in the registry (8.3 mmHg) as the prior of the mean
SE_TRIAL = dict(lt20=2.3, b20_25=2.1, ge25=1.8, ge35=1.0, mean=0.33, sd=0.45, r_DLCO=0.045, r_FVC=0.045, r_FVC_DLCO=0.037, DLCO_noPH=1.5, sd_DLCO=0.45, wedge15_PH=4.6, wedge15=1.3)
NAMES = ("p_vasc", "a_med", "a_sig", "dlco_sd", "dlco_level", "dlco_rho", "lap_mean", "lap_sd")


def unpack(v):
    return dict(zip(NAMES, (1 / (1 + np.exp(-v[0])), np.exp(v[1]), min(np.exp(v[2]), 1.5), np.exp(v[3]), np.exp(v[4]), np.tanh(v[5]), v[6], np.exp(v[7]))))


def calibration():
    return json.load(open(NEW if os.path.exists(NEW) else CALIBRATION))


def fit_one(S, obs, U, starts, maxiter):
    def cost(v):
        x = unpack(v); s = score(S.draw(x, "raghu", U), 25)
        return sum(((s[k] - obs[k]) / e) ** 2 for k, e in SE_TRIAL.items()) + ((x["lap_mean"] - 8.3) / 0.8) ** 2 + 10 * max(0, np.exp(v[2]) - 1.5) ** 2
    R = [minimize(cost, v0, method="Nelder-Mead", options=dict(maxiter=maxiter, xatol=0.005, fatol=0.02, initial_simplex=np.vstack([v0] + [np.array(v0) + 0.35 * np.eye(8)[i] for i in range(8)]))) for v0 in starts]
    return min(R, key=lambda r: r.fun)


def severity_factor(S, x, cohort, U):
    """Factor on the median lesion that gives a published cohort its mean mPAP (its percentage with mPAP >= 25 mmHg if the mean is not published)."""
    o = PUBLISHED[cohort]["observed"]; q = "mean" if "mean" in o else "ge25"
    g = lambda k: score(S.draw({**x, "a_med": x["a_med"] * np.exp(k)}, cohort, U), PUBLISHED[cohort]["threshold"])[q] - o[q]
    return float(np.exp(brentq(g, -3, 4, xtol=0.01))) if g(-3) * g(4) < 0 else np.nan


def cmd_fit(a):
    """Best parameters, their range when the trial is resampled (--boot) and the predictions with both."""
    U, obs, out, rows = uniforms(), PUBLISHED["raghu"]["observed"], {}, []; Ub = uniforms(16000, 5); g = np.random.default_rng(11)
    for where in TRAIN:
        S = Surface(where); best = fit_one(S, obs, U, ([0.8, 0.2, 0.1, -1.3, -0.2, 0.2, 8.3, 1.3], [0.2, 0.8, -0.1, -1.4, -0.2, 0.2, 8.3, 1.3]), 900)
        x = unpack(best.x); out[where] = {**{k: round(float(v), 3) for k, v in x.items()}, "a_scale": SCALE[where], "chi2": round(float(best.fun), 1)}
        X = [unpack(fit_one(S, {k: obs[k] + g.normal(0, SE_TRIAL[k]) if k in SE_TRIAL else v for k, v in obs.items()}, Ub, [best.x], 250).x) for _ in range(a.boot)]
        ci = lambda v: f" [{np.nanquantile(v, .025):.2f}, {np.nanquantile(v, .975):.2f}]" if np.isfinite(v).any() else ""
        print(f"\n{where}: {out[where]} | R2 {S.r2['grad']:.3f} (pressure), {S.r2['DLCO']:.3f} (DLCO)")
        for k in NAMES: rows.append(dict(location=where, cohort="parameters", quantity=k, observed="", fitted=round(float(x[k]), 3), range=ci([b[k] for b in X])))
        for c in PRED:
            t = PUBLISHED[c]["threshold"]; s = score(S.draw(x, c, U), t); B = [score(S.draw(b, c, Ub), t) for b in X]
            for k, v in {"gt20": "", **PUBLISHED[c]["observed"]}.items(): rows.append(dict(location=where, cohort=c, quantity=k, observed=v, fitted=round(float(s[k]), 2), range=ci([b[k] for b in B])))
            if c in ("unos", "shorr", "zisman"): rows.append(dict(location=where, cohort=c, quantity="factor on the median lesion that the cohort needs", observed="", fitted=round(severity_factor(S, x, c, U), 2), range=ci([severity_factor(S, b, c, Ub) for b in X])))
    f = NEW if cases_exist("pop_none") else CALIBRATION; json.dump(out, open(f, "w"), indent=1); os.makedirs(FIG, exist_ok=True); D = pd.DataFrame(rows); D.to_csv(os.path.join(FIG, "TableS36_calibration.tsv"), sep="\t", index=False); print(D.to_string(index=False)); print("\nwritten:", os.path.relpath(f, ROOT))


# ------------------------------------------------------------------ full simulations
@functools.lru_cache(maxsize=None)
def _finals(tag):
    rows = []
    for i, d in cases(POP, tag):
        r0, x = last_visit(d); rows.append(dict(case=i, lost=1 - x.healthy, FVC=100 * x.FVC / r0.FVC, DLCO=100 * x.DLCO / r0.DLCO, LAP=float(d.LAP.iloc[0]), mPAP=x.mPAP, grad=x.mPAP - float(d.LAP.iloc[0]), PVR=x.PVR, raw=float(d.vasc_A.iloc[0]), design=tuple(float(d[q].iloc[0]) for q in ("p_vasc", "a_med", "a_sig")), A=float(effective_lesion(d)[d.index.get_loc(x.name)])))
    return pd.DataFrame(rows)


def lap_slope():
    """Relative change of mPAP - LAP and of DLCO per mmHg of left atrial pressure, from the pair of cohorts at 4 and 16 mmHg."""
    if not (cases_exist("pop_lap4") and cases_exist("pop_lap16")): return LAP_SLOPE
    J = finals("pop_lap4").set_index("case").join(finals("pop_lap16").set_index("case"), rsuffix="_16", how="inner")
    return {q: float(np.median(np.log(J[q + "_16"] / J[q])) / 12) for q in ("grad", "DLCO")}


def lesion_weight(T, x):
    """Weight of every simulated case: calibrated distribution of the lesion over the distribution it was drawn from."""
    w = np.zeros(len(T)); les = T.raw.values > 0
    for i, (a, (p, m, s)) in enumerate(zip(T.raw.values, T.design)):
        w[i] = (1 - x["p_vasc"]) / max(1 - p, 1e-9) if a <= 0 else x["p_vasc"] / p * norm.pdf(np.log(a), np.log(x["a_med"]), x["a_sig"]) / norm.pdf(np.log(a), np.log(m), s)
    for m, t in ((les, x["p_vasc"]), (~les, 1 - x["p_vasc"])):
        if m.any(): w[m] *= t / w[m].sum()
    return w * len(T)


def ess(w):
    return w.sum() ** 2 / (w ** 2).sum()


def finals(tag):
    return _finals(tag).copy()


def replicate(T, x, cohort, K=60, seed=2, spec=None):
    """K patients per simulated case, weighted so that the FVC explained by fibrosis follows the cohort."""
    c = spec or PUBLISHED[cohort]; mu, sd = source(c); s = explained(sd); b = np.digitize(T.FVC, np.arange(10, 101, 5)); e = np.arange(5, 111, 5); p = np.diff(norm.cdf(e, mu, s)); wl = lesion_weight(T, x); w = wl * p[b] / np.maximum(np.bincount(b, wl, minlength=len(p)), 1e-12)[b]
    g = np.random.default_rng(seed); n = len(T) * K; r = lambda k: np.repeat(T[k].values, K); wm, ws = c.get("wedge", (x["lap_mean"], np.hypot(x["lap_sd"], SE)))
    lap = np.maximum(wm + np.sqrt(max(ws ** 2 - SE ** 2, 1)) * g.normal(size=n), LAP_MIN)
    ks, d = lap_slope(), lap - r("LAP"); P = observe(r("FVC"), r("DLCO") * np.exp(ks["DLCO"] * d), r("grad") * np.exp(ks["grad"] * d), lap, x, g.normal(size=(4, n))); P["case"] = np.repeat(np.arange(len(T)), K); P["w"] = np.repeat(w, K); return P[plausible(P, c)]


def interval(P, thr, n=300, seed=3):
    g = np.random.default_rng(seed); m = int(P.case.max()) + 1; B = []
    for _ in range(n):
        k = np.bincount(g.integers(0, m, m), minlength=m)[P.case.values]; B.append(score(P, thr, P.w.values * k))
    return pd.DataFrame(B).quantile([0.025, 0.975])


def cmd_check(a):
    os.makedirs(FIG, exist_ok=True); C = calibration(); rows = []; spec = {c: PUBLISHED[c] for c in PRED}
    if a.clinical:
        import noninvasive_tool as nt
        V = nt.load_clinical(a.clinical); V = V[(V.FVC > 15) & V.mPAP.notna()]; V["wedge"] = V.PAWP; K = V.dropna(subset=["DLCO"]).reset_index(drop=True); s = score(K, PH + 1e-4); k2 = K.dropna(subset=["PVR"]); W = V.wedge.dropna()
        print(f"patients of this study: FVC/DLCO against PVR, r = {np.corrcoef(k2.FVC / k2.DLCO, k2.PVR)[0, 1]:.2f} (n = {len(k2)}); against mPAP, r = {s['r_ratio']:.2f} (n = {len(K)})")
        spec["patients"] = dict(threshold=PH + 1e-4, FVC=[float(K.FVC.mean()), float(K.FVC.std())], wedge=[float(W.mean()), float(W.std())], use="prediction", n=len(K), observed={k: round(float(s[k]), 2) for k in ("ge25", "gt40", "mean", "sd", "r_ratio", "r_DLCO", "r_FVC", "dFVC", "DLCO_ratio", "ratio_PH", "ratio_noPH")})
    done = [k for k in ("diffuse", "mixed", "field") if list(cases_exist(f"pop_{k}"))]
    if not done: sys.exit(f"no cohorts in {POP}: run WHAT=population bash scripts/cohorts_local.sh first")
    T = {k: finals(f"pop_{k}") for k in done}
    for c, sp in spec.items():
        for q, o in {"gt20": None, **sp["observed"]}.items():
            rows.append(dict(cohort=c, use=sp["use"], quantity=q, observed=o))
        for k in done:
            P = replicate(T[k], C[k], c, spec=sp); s, ci = score(P, sp["threshold"], P.w), interval(P, sp["threshold"])
            for r in rows:
                if r["cohort"] == c: q = r["quantity"]; r[k] = round(s[q], 2); r[k + "_ci"] = f"{ci[q].iloc[0]:.2f} to {ci[q].iloc[1]:.2f}"
    D = pd.DataFrame(rows); D.to_csv(os.path.join(FIG, "TableS34_population.tsv"), sep="\t", index=False); print({k: len(v) for k, v in T.items()}); print(D.to_string(index=False))


MIN_FIT = 40      # fewer simulated cases than this (a pilot) do not define a surface: the cohorts of results/ph_cohorts are used


def n_cases(tag):
    return len(finals(tag)) if cases_exist(tag) else 0


def cases_exist(tag):
    import glob
    return glob.glob(os.path.join(POP, f"{tag}.tsv.gz")) or [f for f in glob.glob(os.path.join(POP, f"{tag}_[0-9]*.tsv"))]


def cmd_findings(a):
    """Paired effects, with the lesion of the calibrated population (weights) and not of the design."""
    os.makedirs(FIG, exist_ok=True); C = calibration(); N = finals("pop_none").set_index("case"); rows = []; g = np.random.default_rng(4)
    def q(x, w=None):
        x = np.asarray(x, float); w = np.ones(len(x)) if w is None else np.asarray(w, float)
        if len(x) == 0: return ""
        o = np.argsort(x); c = (np.cumsum(w[o]) - w[o] / 2) / w.sum(); v = [np.interp(p, c, x[o]) for p in (.5, .25, .75)]; return f"{v[0]:.2f} ({v[1]:.2f} to {v[2]:.2f}), max {x.max():.1f}"
    add = lambda what, group, n, value: rows.append(dict(finding=what, group=group, n=n, value=value)); pct = lambda m, w: f"{100 * np.average(np.asarray(m, float), weights=w):.0f}"
    def alone(X, group):
        for lab, m in (("FVC >= 50%", X.FVC >= 50), ("FVC < 50%", X.FVC < 50)):
            Y = X[m]
            if len(Y) == 0: continue
            add("fibrosis alone, mPAP - LAP, mmHg", f"{group}, {lab}", len(Y), q(Y.grad)); add("fibrosis alone, mPAP > 20 mmHg with LAP of 8 mmHg, %", f"{group}, {lab}", len(Y), pct(Y.grad + LAP_REF > PH, None)); add("fibrosis alone, mPAP > 20 mmHg with the LAP of each case, %", f"{group}, {lab}", len(Y), pct(Y.mPAP > PH, None))
    alone(N, "main")
    if cases_exist("pop_aged"): alone(finals("pop_aged"), "vessels aged 0.3 and 0.3")
    for k in ("scar", "field", "mixed", "diffuse", "uip", "nsip", "aged_diffuse"):
        if not cases_exist(f"pop_{k}"): continue
        T = finals(f"pop_{k}"); T["w"] = lesion_weight(T, C[k if k in C else "diffuse"]); T = T.set_index("case"); add("effective number of cases after weighting", k, len(T), f"{ess(T.w.values):.0f}"); Z = N if k != "aged_diffuse" else finals("pop_aged").set_index("case") if cases_exist("pop_aged") else None
        if k not in ("uip", "nsip") and Z is not None:
            J = T.join(Z[["mPAP", "lost"]].add_suffix("_0"), how="inner"); J = J[(J.raw > 0) & ((J.lost - J.lost_0).abs() < 0.02)]; d = J.mPAP - J.mPAP_0; hi = J.FVC >= 50
            add("pressure added by the lesion, mmHg", k, len(J), q(d, J.w)); add("  FVC >= 50% / < 50%", k, len(J), f"{q(d[hi], J.w[hi])} / {q(d[~hi], J.w[~hi])}")
            if d.min() > 0:
                X = np.c_[np.ones(len(J)), np.log(J.A), J.FVC / 10]; W = np.sqrt(J.w.values)[:, None]; b = np.linalg.lstsq(X * W, np.log(d).values * W[:, 0], rcond=None)[0]; add("  added pressure per 10 points of FVC lost, same severity, %", k, len(J), f"{100 * (np.exp(-b[2]) - 1):.1f}")
        m = T[(T.FVC >= 50) & (T.FVC <= 90)]
        if len(m) < 3: continue
        i = g.choice(len(m), 20000, p=m.w / m.w.sum()); add("rank correlation of mPAP with FVC / severity / LAP, FVC 50-90%", k, len(m), " / ".join(f"{spearmanr(m[c].values[i], m.mPAP.values[i])[0]:.2f}" for c in ("FVC", "A", "LAP"))); add("mPAP > 20 mmHg, FVC 50-90%, %", k, len(m), pct(m.mPAP > PH, m.w))
    if cases_exist("pop_lap4") and cases_exist("pop_lap16"):
        J = finals("pop_lap4").set_index("case").join(finals("pop_lap16").set_index("case"), rsuffix="_16", how="inner"); add("change of mPAP per mmHg of LAP (4 to 16 mmHg)", "diffuse", len(J), q((J.mPAP_16 - J.mPAP) / 12)); add("relative change per mmHg of LAP, mPAP - LAP and DLCO", "diffuse", len(J), " / ".join(f"{v:.4f}" for v in lap_slope().values()))
    D = pd.DataFrame(rows); D.to_csv(os.path.join(FIG, "TableS35_population_findings.tsv"), sep="\t", index=False); print(D.to_string(index=False))


KEEP = ["case", "healthy", "fibrotic", "honeycomb", "years", "t", "FVC", "DLCO", "SaO2", "PaO2", "mPAP", "PVR", "Q", "gas_ok", "converged", "lost_base", "lost_apex", "lost_sub", "lost_core", "vasc_A", "t_vasc0", "tau", "cap", "a_scale", "vmode", "where", "mix", "pattern",
        "LAP", "lap_mean", "lap_sd", "lap_cal", "kappa", "p_vasc", "a_med", "a_sig", "stop", "EDV_max", "age_M", "age_sigma", "seed", "pseed", "lo", "hi", "n", "lupnet_version"]


def cmd_export(a):
    import glob
    out = os.path.join(ROOT, "results", "population_export.tar.gz"); files = sorted(glob.glob(os.path.join(POP, "pop_*.tsv.gz")))
    if not files: sys.exit(f"no packed cohorts in {POP}")
    with tarfile.open(out, "w:gz") as tar:
        for f in files:
            D = pd.read_csv(f, sep="\t"); b = D[[c for c in KEEP if c in D]].to_csv(sep="\t", index=False, float_format="%.6g").encode(); t = tarfile.TarInfo(os.path.basename(f)[:-3]); t.size = len(b); tar.addfile(t, io.BytesIO(b)); print(t.name, D["case"].nunique(), "cases")
        for f in [NEW if os.path.exists(NEW) else CALIBRATION] + glob.glob(os.path.join(FIG, "TableS3[456]*")): tar.add(f, arcname=os.path.basename(f))
    print("written:", os.path.relpath(out, ROOT), f"({os.path.getsize(out) / 1e6:.1f} MB)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); s = ap.add_subparsers(dest="cmd", required=True)
    for n, f in (("fit", cmd_fit), ("check", cmd_check), ("findings", cmd_findings), ("export", cmd_export)):
        p = s.add_parser(n); p.set_defaults(f=f)
        if n == "fit": p.add_argument("--boot", type=int, default=0, help="refits with the trial resampled within its standard errors")
        if n == "check": p.add_argument("--clinical", default="", help="clinical file; only aggregate values are written")
    a = ap.parse_args(); a.f(a)
