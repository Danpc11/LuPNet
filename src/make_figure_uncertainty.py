#!/usr/bin/env python3
"""Supplementary Figure S2: paired cases and uncertainty of the lesion parameters.

Needs data/paired_lesion.tsv and the output of `parameter_uncertainty.py` (Table S27 and parameter_draws.tsv.gz).

    python3 src/make_figure_uncertainty.py      # results/figures/Figure_uncertainty.png and .pdf
"""
import os
import numpy as np, pandas as pd
from scipy.stats import pearsonr
from make_figures_story import Grid, ROOT, OUT, DARK, NEUTRAL, LIGHT, LESION, MODEL, ptxt


def main():
    T = pd.read_csv(os.path.join(ROOT, "data", "paired_lesion.tsv"), sep="\t"); L = T[T.lesion_A > 0]
    Dr = pd.read_csv(os.path.join(OUT, "parameter_draws.tsv.gz"), sep="\t"); U = pd.read_csv(os.path.join(OUT, "TableS27_parameter_uncertainty.tsv"), sep="\t").set_index("quantity")
    g = Grid(180, 112, heights=[1, 1], widths=[1, 1], gap=(5.0, 2.5)); pad = (12.5, 9.5, 2.5, 4)
    # A: the same cases without and with the lesion
    ax = g.cell(0, 0, "A", pad=pad)
    for _, r in T.iterrows():
        ax.plot([0, 1], [r.mPAP_none, r.mPAP_diffuse], color=LESION if r.lesion_A > 0 else NEUTRAL, lw=0.4, alpha=0.35 if r.lesion_A > 0 else 0.5)
    for v, ls in ((20, ":"), (25, "--")):
        ax.plot([-0.25, 1.12], [v, v], color=DARK, lw=0.5, ls=ls); ax.text(1.15, v, f"{v} mmHg", va="center", fontsize=5.8)
    ax.plot([], [], color=LESION, lw=1, label=f"With a lesion (n = {len(L)})"); ax.plot([], [], color=NEUTRAL, lw=1, label=f"Without (n = {len(T) - len(L)})"); ax.legend(loc="upper left", fontsize=5.8, handlelength=1.4)
    ax.set(xticks=[0, 1], xlim=(-0.25, 1.4), ylim=(14, 64), ylabel="mPAP (mmHg)"); ax.set_xticklabels(["No lesion", "Diffuse lesion"])
    # B: pressure added against FVC
    ax = g.cell(0, 1, "B", pad=pad)
    for col, c, lab, y0, va, ha, x0 in (("added_scar", NEUTRAL, "Scar only", 0.03, "bottom", "left", 0.03), ("added_diffuse", LESION, "Diffuse", 0.97, "top", "right", 0.97)):
        y = np.log10(L[col].values); r, p = pearsonr(L.FVC, y); b, a = np.polyfit(L.FVC, y, 1); xx = np.array([L.FVC.min(), L.FVC.max()])
        ax.plot(L.FVC, L[col], "o", ms=2.6, color=c, alpha=0.6, mew=0); ax.plot(xx, 10 ** (a + b * xx), color=c, lw=1.1)
        ax.text(x0, y0, f"{lab}: r = {r:.2f}, {ptxt(p)}".replace("-", "−"), transform=ax.transAxes, ha=ha, va=va, color=c, fontsize=5.8)
    ax.set_yscale("log"); ax.set_yticks([0.001, 0.01, 0.1, 1, 10, 100]); ax.set_yticklabels(["0.001", "0.01", "0.1", "1", "10", "100"]); ax.minorticks_off(); ax.set(ylim=(0.0004, 400), xlabel="FVC (% of baseline)", ylabel="Added mPAP (mmHg)")
    # C: parameters that agree with the published values
    ax = g.cell(1, 0, "C", pad=pad); S = Dr.iloc[np.random.default_rng(1).choice(len(Dr), 600, p=Dr.weight / Dr.weight.sum())]
    ax.plot(Dr.p_vasc[::6], Dr.a_med[::6], "o", ms=1.8, color=LIGHT, mew=0, label="Prior"); ax.plot(S.p_vasc, S.a_med, "o", ms=2.4, color=MODEL, alpha=0.5, mew=0, label="Weighted by agreement")
    r, p = pearsonr(S.p_vasc, np.log(S.a_med)); b, a = np.polyfit(S.p_vasc, np.log(S.a_med), 1); xx = np.array([S.p_vasc.min(), S.p_vasc.max()]); ax.plot(xx, np.exp(a + b * xx), color=MODEL, lw=1.1)
    ax.plot([0.7], [1.5], "*", ms=8, color=DARK, mew=0, label="Reference"); ax.text(0.97, 0.97, f"r = {r:.2f}, {ptxt(p)}".replace("-", "−"), transform=ax.transAxes, ha="right", va="top", color=MODEL, fontsize=5.8)
    ax.set_yscale("log"); ax.set_yticks([0.7, 1, 1.5, 2, 3]); ax.set_yticklabels(["0.7", "1", "1.5", "2", "3"]); ax.minorticks_off()
    ax.set(ylim=(0.62, 6.5), xlabel="Proportion of cases with a lesion", ylabel="Median severity"); ax.legend(loc="upper left", fontsize=5.8, handletextpad=0.3)
    # D: intervals of four predictions
    ax = g.cell(1, 1, "D", pad=(23, 9.5, 2.5, 4)); rows = [("ge25", "mPAP ≥ 25 mmHg,\nFVC 50–90%"), ("gt20", "mPAP > 20 mmHg,\nFVC 50–90%"), ("PH_FVC_lt50", "mPAP ≥ 25 mmHg,\nFVC < 50%"), ("mPAP_gt40_FVC_lt50", "mPAP > 40 mmHg,\nFVC < 50%")]
    for i, (k, _) in enumerate(rows):
        y = 3 - i; u = U.loc[k]
        ax.plot([u.fixed_lo, u.fixed_hi], [y + 0.15] * 2, color=DARK, lw=1.8, solid_capstyle="butt"); ax.plot([u.with_parameters_lo, u.with_parameters_hi], [y - 0.15] * 2, color=MODEL, lw=1.8, solid_capstyle="butt"); ax.plot(u.estimate, y, "o", color=DARK, ms=3)
        if np.isfinite(u.benchmark): ax.plot(u.benchmark, y, "D", mfc="none", mec=LESION, ms=4.2, mew=0.9)
    ax.plot([], [], color=DARK, lw=1.8, label="Parameters fixed"); ax.plot([], [], color=MODEL, lw=1.8, label="Parameters uncertain"); ax.plot([], [], "D", mfc="none", mec=LESION, ms=4.2, mew=0.9, label="Patients")
    ax.set_yticks(range(4)); ax.set_yticklabels([r[1] for r in rows][::-1], fontsize=5.8); ax.set(ylim=(-0.5, 4.3), xlim=(0, 70), xlabel="Simulated cases (%)"); ax.legend(loc="upper right", fontsize=5.8, handlelength=1.1, ncol=3, columnspacing=0.8, borderaxespad=0.1)
    g.save("Figure_uncertainty")


if __name__ == "__main__":
    main()
