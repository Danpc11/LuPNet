"""Graphical abstract of the article: results/figures/Graphical_abstract.png and .pdf. The pressures are those of Figure 2A."""
import os, sys
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import schematics as sc
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "figures")
plt.rcParams.update({"font.family": ["Liberation Sans", "Arial", "Helvetica", "DejaVu Sans"], "pdf.fonttype": 42})
fig = plt.figure(figsize=(200 / 25.4, 122 / 25.4)); ax = fig.add_axes([0, 0, 1, 1]); ax.set(xlim=(0, 200), ylim=(0, 122)); ax.set_axis_off(); D, L = sc.DARK, sc.LESION
ax.text(100, 117, "What raises pulmonary artery pressure in fibrotic lung disease?", ha="center", va="top", fontsize=12.5, fontweight="bold")
for k, (share, les, val, a, b) in enumerate(((0.40, None, "18", "Fibrosis alone", "no PH while FVC is 50% or more"), (0.40, "scar", "18", "Vascular disease in the scar", "adds 0.2 mmHg (median)"), (0.40, "diffuse", "29", "Vascular disease throughout the lung", "adds 5 mmHg (median), 11 in this example"))):
    x = 28 + 65 * k; c = L if les == "diffuse" else sc.ART; sc.lungs(ax, x, 53, 22, share, les, scale_lw=1.0, d=0.125); sc.gauge(ax, x + 27.5, 58, 28, float(val), w=3.8); ax.text(x + 29.4, 88, val, ha="center", va="bottom", fontsize=10, fontweight="bold", color=c)
    ax.text(x + 29.4, 56, "mPAP\n(mmHg)", ha="center", va="top", fontsize=6.4); ax.text(x + 3, 104.5, a, ha="center", va="center", fontsize=8.6, fontweight="bold", color=L if les == "diffuse" else D); ax.text(x + 3, 47, b, ha="center", va="center", fontsize=8)
ax.plot([4, 196], [41.5, 41.5], color="#CFCAC5", lw=0.8); sub = fig.add_axes([0.04, 0.0, 0.92, 0.335]); sub.set(xlim=(0, 183), ylim=(0, 42)); sub.set_axis_off(); sc.estimate_flow(sub)
for e in ("png", "pdf"): fig.savefig(os.path.join(OUT, f"Graphical_abstract.{e}"), dpi=400, metadata={"CreationDate": None} if e == "pdf" else None)
