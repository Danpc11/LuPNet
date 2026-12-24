#!/usr/bin/env python3
"""Technical diagram of the model (Figure S1 of the article): the network, the elements in series of one gas-exchange
unit, and the sequence of the calculation as in `lupnet.sim.run` and `Lung.equilibrate`. The factors of the states of a
unit are read from data/calibrated_ipf_params.json.

    python3 src/make_figure_model.py      # results/figures/Figure_model.png and .pdf
"""
import json, os
import numpy as np
from matplotlib.patches import FancyBboxPatch, Polygon, Rectangle
import schematics as sc
from make_figures_story import Grid, ROOT, DARK, NEUTRAL, LIGHT, LESION, MODEL

STATE = {"preserved": sc.UNIT, "fibrotic": "#A39C97", "honeycomb": "white"}; FS = 6.2


def unit(ax, x, y, w, h, kind):
    ax.add_patch(FancyBboxPatch((x, y - h / 2), w, h, boxstyle="round,pad=0,rounding_size=1.1", fc=STATE[kind], ec=DARK, lw=0.6, zorder=3))
    if kind == "honeycomb":
        n = 4 if w > 10 else 3
        for k in range(n): ax.add_patch(sc.Circle((x + w * (k + 0.5) / n, y), min(0.30 * h, 0.36 * w / n), fc=sc.CYST, ec=DARK, lw=0.4, zorder=4))


def network(ax):
    """Arterial tree, terminal elements, units and venous tree; eight units stand for the 256."""
    yl = np.linspace(4, 38, 8); ym = yl.mean(); x0, dx, xu, wu = 24, 11.5, 82, 17
    def branch(x, y, ys, s, lv, col):
        if lv == 3: return
        for sub in np.split(ys, 2):
            yc = sub.mean(); ax.plot([x, x + s * 0.35 * dx, x + s * dx], [y, yc, yc], color=col, lw=2.6 - 0.6 * lv, solid_capstyle="round", solid_joinstyle="round", zorder=2); branch(x + s * dx, yc, sub, s, lv + 1, col)
    branch(x0, ym, yl, 1, 0, sc.ART); ax.plot([x0 - 9, x0], [ym, ym], color=sc.ART, lw=3.4, solid_capstyle="round")
    xe = x0 + 3 * dx; xv = xu + wu + 5; xl = xv + 3 * dx
    branch(xl, ym, yl, -1, 0, sc.VEIN); ax.plot([xl, xl + 9], [ym, ym], color=sc.VEIN, lw=3.4, solid_capstyle="round")
    for y, k, les in zip(yl, ("preserved", "preserved", "fibrotic", "honeycomb", "preserved", "fibrotic", "preserved", "preserved"), (1, 0, 1, 0, 1, 0, 0, 1)):
        ax.add_patch(Polygon([[xe, y], [xe + 9, y + 1.6], [xe + 9, y - 1.6]], closed=True, fc="white", ec=sc.ART, lw=0.7, zorder=3))
        ax.plot([xe + 9, xu], [y, y], color=sc.ART, lw=0.8, zorder=2); ax.plot([xu + wu, xv], [y, y], color=sc.VEIN, lw=0.8, zorder=2)
        if les: ax.add_patch(Rectangle((xe + 11.2, y - 1.1), 3.4, 2.2, fc=LESION, ec="none", zorder=4))
        unit(ax, xu, y, wu, 3.3, k)
    T = dict(ha="center", va="bottom", fontsize=FS, linespacing=1.05)
    ax.text(x0 + 1.5 * dx, 41, "Arterial tree\n8 explicit generations", color=sc.ART, **T); ax.text(xe + 5, 41, "Sub-tree to\n10 μm radius", color=sc.ART, **T)
    ax.text(xu + wu / 2, 41, "256 gas-exchange\nunits", **T); ax.text(xv + 1.5 * dx, 41, "Venous tree\nmirror of the arterial", color=sc.VEIN, **T)
    ax.text(x0 - 10.5, ym, "Main\npulmonary\nartery\n(mPAP)", ha="right", va="center", fontsize=FS); ax.text(xl + 10.5, ym, "Left\natrium\n(8 mmHg)", ha="left", va="center", fontsize=FS)
    x = 160.5; y = 38
    for k, t in (("preserved", "Preserved"), ("fibrotic", "Fibrotic"), ("honeycomb", "Honeycomb")): unit(ax, x, y, 6, 2.8, k); ax.text(x + 7.5, y, t, va="center", fontsize=FS); y -= 4.4
    ax.add_patch(Rectangle((x + 1.3, y - 1.1), 3.4, 2.2, fc=LESION, ec="none")); ax.text(x + 7.5, y, "Vascular\nlesion", va="center", fontsize=FS, linespacing=1.0)


def resistor(ax, x0, x1, y, color):
    n = 6; t = np.linspace(x0, x1, 2 * n + 1); z = np.zeros(2 * n + 1); z[1::2] = [1.5 if k % 2 == 0 else -1.5 for k in range(n)]
    ax.plot(t, y + z, color=color, lw=1.1, solid_joinstyle="round", zorder=3)


def circuit(ax, p):
    """Elements in series of a unit, what changes each of them, and the factors of the three states."""
    y = 48; xs = [9, 26, 43, 60]; w = 11
    names = (("Arteriole", sc.ART, "shear rule,\nhypoxia"), ("Lesion", LESION, "severity $A$,\nlocation $w_i$"), ("Capillary sheet", DARK, "state, lesion,\ngravity"), ("Venule", sc.VEIN, "fixed"))
    ax.plot([2, xs[0]], [y, y], color=sc.ART, lw=1.1); ax.plot([xs[-1] + w, 79], [y, y], color=sc.VEIN, lw=1.1)
    for k, (x, (t, c, how)) in enumerate(zip(xs, names)):
        resistor(ax, x, x + w, y, c); ax.text(x + w / 2, y + 3, t, ha="center", va="bottom", fontsize=FS, color=c, fontweight="bold"); ax.text(x + w / 2, y - 3, how, ha="center", va="top", fontsize=5.6, color=DARK, linespacing=1.05)
        if k < 3: ax.plot([x + w, xs[k + 1]], [y, y], color=DARK, lw=1.1)
    for x, t, c in ((2, "from the\narterial tree", sc.ART), (79, "to the\nvenous tree", sc.VEIN)): ax.plot(x, y, "o", ms=3, color=c); ax.text(x, y + 7.5, t, ha="left" if x < 10 else "right", va="bottom", fontsize=5.6, color=c, linespacing=1.0)
    head = ("Preserved", "Fibrotic", "Honeycomb"); X = (42, 57, 72); y = 32
    rows = (("Compliance", 1, p["fib_C"], p["hc_C"]), ("Resting volume", 1, p["fib_V"], p["hc_V"]), ("Capillary bed", 1, p["fib_c"], p["hc_c"]), ("Membrane diffusion", 1, p["fib_D"], p["hc_D"]))
    ax.text(2, y, "Relative to normal", fontsize=FS, va="center", color=NEUTRAL)
    for x, t in zip(X, head): ax.text(x, y, t, ha="center", va="center", fontsize=FS, fontweight="bold")
    ax.plot([2, 79], [y - 2.7] * 2, color=DARK, lw=0.6)
    for r in rows:
        y -= 5.2; ax.text(2, y, r[0] + ("*" if r[0].startswith("Membrane") else ""), fontsize=FS, va="center")
        for x, v in zip(X, r[1:]): ax.text(x, y, f"{v:.2f}" if v not in (0, 1) else f"{v:.0f}", ha="center", va="center", fontsize=FS)
    ax.plot([2, 79], [y - 2.7] * 2, color=DARK, lw=0.6)


def box(ax, x, y, w, h, t, fc="white", ec=DARK, **kw):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=1.2", fc=fc, ec=ec, lw=0.7, zorder=3)); ax.text(x + w / 2, y + h / 2, t, ha="center", va="center", fontsize=FS, zorder=4, linespacing=1.1, **kw)


def sequence(ax):
    """One step of a simulated case."""
    A = dict(lw=0.9, ms=6)
    box(ax, 1, 46, 23, 10, "Healthy lung,\nthen vascular\nageing", fc="#F3F3F3"); box(ax, 1, 28, 23, 11, "Fibrosis spreads\nand surfactant\ndecays", fc="#E4E0DD"); box(ax, 1, 10, 23, 11, "Vascular lesion\nset by severity\nand location", fc="#FBE3D3", ec=LESION)
    sc.arrow(ax, (12.5, 46), (12.5, 39.4), **A); sc.arrow(ax, (12.5, 28), (12.5, 21.4), **A)
    ax.add_patch(FancyBboxPatch((30.5, 8), 34.5, 50, boxstyle="round,pad=0,rounding_size=1.6", fc="#F2F7FB", ec=MODEL, lw=0.8, zorder=1)); ax.text(48.5, 55.2, "Equilibrium", ha="center", va="center", fontsize=FS, fontweight="bold", color=MODEL)
    ys = [45.5, 37, 28.5, 20, 11.5]; tx = ["Ventilation", "Flow and pressure", "Gas exchange and\nhypoxic vasoconstriction", "Right ventricle: output", "Remodelling of calibre"]; hh = 6.2
    for y, t in zip(ys, tx): box(ax, 32.5, y, 26.5, hh, t)
    for a, b in zip(ys[:-1], ys[1:]): sc.arrow(ax, (46.5, a), (46.5, b + hh + 0.2), **A)
    ax.plot([59, 62, 62], [ys[-1] + hh / 2, ys[-1] + hh / 2, ys[1] + hh / 2], color=MODEL, lw=0.9, zorder=4); sc.arrow(ax, (62, ys[1] + hh / 2), (59.2, ys[1] + hh / 2), color=MODEL, **A)
    ax.text(63.6, 27, "until convergence", rotation=90, ha="center", va="center", fontsize=5.6, color=MODEL)
    ax.plot([24, 27.2, 27.2], [15.5, 15.5, ys[0] + hh / 2], color=DARK, lw=0.9); sc.arrow(ax, (27.2, ys[0] + hh / 2), (32.3, ys[0] + hh / 2), **A)
    box(ax, 69.5, 27, 17.5, 14, "mPAP, PVR,\nFVC, $D_{\\mathrm{LCO}}$", fc="#DDEBF6", ec=MODEL, fontweight="bold"); sc.arrow(ax, (65, 34), (69.3, 34), **A)
    ax.plot([79, 79, -1.5, -1.5], [27, 3.5, 3.5, 33.5], color=DARK, lw=0.9, ls=(0, (3, 1.5))); sc.arrow(ax, (-1.5, 33.5), (0.9, 33.5), **A)
    ax.text(40, 2.6, "next step, until the stage of the visit", ha="center", va="top", fontsize=5.6)


def main():
    p = json.load(open(os.path.join(ROOT, "data", "calibrated_ipf_params.json"))); g = Grid(180, 118, heights=[50, 63], widths=[84, 91], gap=(5, 5))
    for r, c, L, f, cs in ((0, 0, "A", network, 2), (1, 0, "B", lambda a: circuit(a, p), 1), (1, 1, "C", sequence, 1)):
        x0, y0, x1, y1 = g.box(r, c, 1, cs); ax = g.cell(r, c, L, cs=cs, pad=(0, 0, 0, 0), axis=False); ax.set(xlim=(0, x1 - x0) if L != "C" else (-3, x1 - x0 - 3), ylim=(0, y1 - y0)); f(ax)
    g.save("Figure_model")


if __name__ == "__main__":
    main()
