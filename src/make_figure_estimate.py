#!/usr/bin/env python3
"""Figure of the estimate without catheterisation in patients (Figure 5 of the manuscript).

Needs the clinical file and the tables of `noninvasive_tool.py --clinical FILE` (S22 and S24).

    python3 src/make_figure_estimate.py --clinical patients.xlsx      # results/figures/Figure_estimate.png and .pdf
"""
import argparse, os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import pearsonr, spearmanr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import noninvasive_tool as nt
import schematics as sc

RED, BLUE, GREY, GREEN, DARK = "#D55E00", "#0072B2", "#8a8a8a", "#009E73", "#222222"
EXTRA_COLS = {"RV basal diameter": "VD DIAM BASAL", "TAPSE/sPAP": "TAPSE/PSAP_CALC", "TR velocity": "VRT", "TAPSE": "TAPSE", "6-min walk distance": "C6M (m)", "Walk nadir SpO$_2$": "C6M (nadir %)"}
NAMES = {"FVC": "FVC", "DLCO": "DLCO", "PA_diam": "PA diameter, CT", "sPAP_echo": "Echo sPAP", "logBNP": "BNP", "RV_FAC": "RV FAC", "RA_area": "RA area", "S_wave": "Tricuspid S′", "RV_mid": "RV mid-diameter"}


def ptxt(p):
    return "p < 0.001" if p < 0.001 else f"p = {p:.3f}" if p < 0.01 else f"p = {p:.2f}"


def main():
    a = argparse.ArgumentParser(); a.add_argument("--clinical", required=True); a = a.parse_args()
    P = nt.load_clinical(a.clinical); OUT = nt.output_dir(P); raw = pd.read_csv(a.clinical, sep="\t") if a.clinical.endswith("tsv") else pd.read_excel(a.clinical); raw.columns = [str(c).strip() for c in raw.columns]
    for k, c in EXTRA_COLS.items():
        if c in raw: P[k] = pd.to_numeric(raw[c], errors="coerce").values
    P["logPVR"] = np.log(P.PVR.where(P.PVR > 0)); keys = list(NAMES) + [k for k in EXTRA_COLS if k in P]; rows = []
    for k in keys:
        s, q = P[[k, "mPAP"]].dropna(), P[[k, "logPVR"]].dropna()
        if len(s) < 8: continue
        r, p = spearmanr(s[k], s.mPAP); r2, p2 = spearmanr(q[k], q.logPVR); rows.append((NAMES.get(k, k), len(s), r, p, len(q), r2, p2))
    U = pd.DataFrame(rows, columns=["measurement", "n_mPAP", "rho_mPAP", "P_mPAP", "n_PVR", "rho_PVR", "P_PVR"]); U = U.reindex(U.rho_mPAP.abs().sort_values().index).reset_index(drop=True)
    U.iloc[::-1].round(4).to_csv(os.path.join(OUT, "TableS30_measurement_correlations.tsv"), sep="\t", index=False)
    S = pd.read_csv(os.path.join(OUT, "TableS22_noninvasive_tool_cv.tsv"), sep="\t").set_index("inputs"); R = pd.read_csv(os.path.join(OUT, "TableS24_individual_report.tsv"), sep="\t"); m = R.mPAP_RHC.values; y = m > nt.PH_MMHG
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Liberation Sans", "Arial", "Helvetica", "DejaVu Sans"], "mathtext.fontset": "custom", "mathtext.rm": "sans", "mathtext.it": "sans:italic", "font.size": 7, "axes.labelsize": 7, "axes.titlesize": 8, "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.7, "xtick.direction": "out", "legend.frameon": False, "pdf.fonttype": 42})
    H = 6.35; fig = plt.figure(figsize=(7.2, H)); X = [0.155, 0.475, 0.80, 0.075, 0.405, 0.74]; W = [0.185] * 3 + [0.245] * 3; Y = [2.74 / H, 0.40 / H]; HH = 1.72 / H
    top = fig.add_axes([0, 1 - 1.56 / H, 1, 1.56 / H]); top.set(xlim=(0, 183), ylim=(0, 40)); top.set_axis_off(); sc.estimate_flow(top); fig.text(0.0, 1.0, "A", fontsize=9, fontweight="bold", va="top")
    ax = {l: fig.add_axes([X[i], Y[i // 3], W[i], HH]) for i, l in enumerate("ABCDEF")}; left = [0.0, 0.342, 0.682]
    for i, l in enumerate("ABCDEF"): fig.text(left[i % 3], Y[i // 3] + HH + 0.012, chr(ord(l) + 1), fontsize=9, fontweight="bold", va="bottom")
    A, B, C, D, E, F = (ax[l] for l in "ABCDEF")
    for i, r in U.iterrows():
        A.plot([r.rho_mPAP, r.rho_PVR], [i, i], color="#cccccc", lw=0.8, zorder=1); A.plot(r.rho_PVR, i, "s", ms=3.6, color=BLUE, mfc=BLUE if r.P_PVR < 0.05 else "white", zorder=2); A.plot(r.rho_mPAP, i, "o", ms=3.8, color=RED, mfc=RED if r.P_mPAP < 0.05 else "white", zorder=3)
    A.plot([0, 0], [-0.7, len(U) - 0.3], color="k", lw=0.6); A.set_yticks(range(len(U))); A.set_yticklabels(U.measurement.replace("DLCO", "$D_{\\mathrm{LCO}}$")); A.set_xlim(-0.75, 0.75); A.set_xticks([-0.5, 0, 0.5]); A.set_ylim(-0.7, len(U) + 1.6); A.set_xlabel("Spearman correlation")
    A.plot([], [], "o", color=RED, ms=3.8, label="mPAP"); A.plot([], [], "s", color=BLUE, ms=3.6, label="PVR"); A.legend(loc="upper center", ncol=2, fontsize=6.2, handletextpad=0.1, columnspacing=0.8, borderaxespad=0)
    comp = [i for i in S.index if i.startswith("compact")][0]; sets = [("+ all optional", "Five optional"), (comp, "Compact"), ("+ PA diameter", "Minimum"), ("FVC + DLCO", "FVC, $D_{\\mathrm{LCO}}$")]; ys = np.arange(4); g = lambda c: np.array([S.loc[k, c] for k, _ in sets])
    B.errorbar(g("AUC_LuPNet"), ys + 0.22, xerr=[g("AUC_LuPNet") - g("AUC_min"), g("AUC_max") - g("AUC_LuPNet")], fmt="o", ms=3.8, color=RED, elinewidth=0.7, label="mPAP > 20 mmHg"); B.plot(g("AUC_precapillary_20"), ys, "s", ms=3.6, color=GREEN, label="precapillary PH"); B.plot(g("AUC_25"), ys - 0.22, "D", ms=3.4, color=GREY, label="mPAP ≥ 25 mmHg")
    B.set_yticks(ys); B.set_yticklabels([l for _, l in sets]); B.set_xlim(0.65, 1.0); B.set_ylim(-0.6, 5.6); B.set_xlabel("Area under the ROC curve"); B.legend(loc="upper left", fontsize=6.2, handletextpad=0.1, borderaxespad=0, labelspacing=0.25)
    gen = np.random.default_rng(0)
    for j, (t, c) in enumerate((("_minimum", BLUE), ("_compact", RED))):
        for k, ph in enumerate((False, True)):
            v = R["pPH20" + t].values[y == ph]; x0 = j * 2.5 + k; C.plot(x0 + gen.uniform(-0.2, 0.2, len(v)), v, "o", ms=2.8, color=c, alpha=0.75, mew=0)
            if len(v): C.plot([x0 - 0.32, x0 + 0.32], [np.median(v)] * 2, color="k", lw=1.2)
    C.set_xticks([0, 1, 2.5, 3.5]); C.set_xticklabels(["≤ 20", "> 20", "≤ 20", "> 20"]); C.set_xlim(-0.6, 4.1); C.set_ylim(0.3, 1.14); C.set_yticks([0.4, 0.6, 0.8, 1.0]); C.set_xlabel("Measured mPAP (mmHg)"); C.set_ylabel("Estimated probability of PH")
    C.text(0.5, 1.1, "Minimum", ha="center", color=BLUE); C.text(3.0, 1.1, "Compact", ha="center", color=RED)
    for q, t, c, name in ((D, "_minimum", BLUE, "Minimum"), (E, "_compact", RED, "Compact")):
        e = R["mPAP" + t].values; r, p = pearsonr(e, m); sl, ic = np.polyfit(m, e, 1); xx = np.array([m.min(), m.max()])
        q.plot([8, 70], [8, 70], color="k", lw=0.6, ls=":"); q.vlines(m, R["lo" + t], R["hi" + t], color=c, lw=0.5, alpha=0.4); q.scatter(m, e, s=9, color=c, lw=0, zorder=3); q.plot(xx, ic + sl * xx, color="k", lw=1.0, zorder=4)
        q.set_xlim(8, 72); q.set_ylim(0, 106); q.set_yticks([0, 20, 40, 60, 80]); q.set_xlabel("Measured mPAP (mmHg)"); q.set_ylabel("Estimated mPAP (mmHg)"); q.text(0.03, 0.99, f"{name}\nr = {r:.2f}, {ptxt(p)}\nMAE {np.abs(e - m).mean():.1f} mmHg", transform=q.transAxes, va="top", fontsize=6.2)
    s = R.assign(err=R.mPAP_compact - R.mPAP_RHC)[["PVR_RHC", "err"]].dropna(); r, p = pearsonr(s.PVR_RHC, s.err); sl, ic = np.polyfit(s.PVR_RHC, s.err, 1); xx = np.array([s.PVR_RHC.min(), s.PVR_RHC.max()])
    F.axhline(0, color="k", lw=0.5); F.scatter(s.PVR_RHC, s.err, s=9, color=RED, lw=0, zorder=3); F.plot(xx, ic + sl * xx, color="k", lw=1.0); F.set_ylim(-46, 36); F.set_xlabel("Measured PVR (Wood units)"); F.set_ylabel("Estimate − measured (mmHg)"); F.text(0.98, 0.99, f"r = {r:.2f}, {ptxt(p)}\nn = {len(s)}".replace("r = -", "r = −"), transform=F.transAxes, ha="right", va="top", fontsize=6.2)
    for ext in ("png", "pdf"): fig.savefig(os.path.join(OUT, f"Figure_estimate.{ext}"), dpi=600, metadata={"CreationDate": None} if ext == "pdf" else None)
    print("Figure_estimate and table S30 written to", OUT); print(U.iloc[::-1].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
