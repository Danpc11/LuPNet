"""Anatomical diagrams of the figures: lungs with their gas-exchange units and arterial tree, the three states of a
unit, the arteriole with and without the vascular lesion. Everything is drawn with matplotlib patches; the scar and
the lesion are placed by rule (subpleural and basal scar), they are drawings and not results."""
import numpy as np
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, PathPatch, Polygon, Wedge
from matplotlib.path import Path
from scipy.interpolate import splev, splprep

DARK, ART, VEIN, LESION, SCAR, CYST = "#222222", "#3B6FB6", "#B5473C", "#D55E00", "#6E6A67", "#EFEAE4"
PLEURA, TISSUE, UNIT = "#C98F86", "#FBEDEA", "#F3C9C1"
RIGHT = np.array([[-0.16, 1.60], [-0.42, 1.78], [-0.72, 1.62], [-0.98, 1.12], [-1.12, 0.52], [-1.13, 0.05], [-0.86, 0.12], [-0.52, 0.27], [-0.22, 0.22], [-0.16, 0.62], [-0.13, 1.05]])
LEFT = np.array([[0.16, 1.60], [0.42, 1.78], [0.72, 1.62], [0.97, 1.12], [1.10, 0.52], [1.10, 0.03], [0.84, 0.10], [0.56, 0.23], [0.44, 0.40], [0.36, 0.66], [0.20, 0.86], [0.13, 1.12]])


def smooth(P, n=160):
    tck, _ = splprep(np.r_[P, P[:1]].T, s=0.0, per=True); return np.array(splev(np.linspace(0, 1, n), tck)).T


OUT = {"R": smooth(RIGHT), "L": smooth(LEFT)}; HILUM = {"R": np.array([-0.20, 0.98]), "L": np.array([0.20, 1.02])}


def units(side, d=0.108):
    """Centres of the units: hexagonal lattice inside the pleura, and their distance to it."""
    o = OUT[side]; path = Path(o); xs = np.arange(o[:, 0].min(), o[:, 0].max(), d); P = []
    for j, y in enumerate(np.arange(o[:, 1].min(), o[:, 1].max(), d * 0.866)):
        P += [(x + (d / 2 if j % 2 else 0), y) for x in xs]
    P = np.array(P); dist = np.sqrt(((P[:, None] - o[None]) ** 2).sum(-1)).min(1); k = path.contains_points(P) & (dist > 0.46 * d); return P[k], dist[k]


def scar_mask(P, dist, side, share, seed=3):
    """Scar of the subpleural, basal kind covering `share` of the units."""
    outer = np.abs(P[:, 0]) / 1.1; s = 1.5 * np.exp(-dist / 0.13) * (0.35 + 0.65 * outer) + 0.95 * (1 - P[:, 1] / 1.75) + np.random.default_rng(seed).normal(0, 0.13, len(P)); n = int(round(share * len(P)))
    m = np.zeros(len(P), bool); m[np.argsort(-s)[:n]] = True; return m


def tree(ax, P, root, T, color, lw=2.6, level=0, zorder=2):
    """Arterial tree: the units are split in two along their longest axis until each branch serves a few of them."""
    if len(P) <= 3 or level > 5: return
    C = P - P.mean(0); axis = np.linalg.svd(C, full_matrices=False)[2][0]; k = C @ axis > 0
    for sub in (P[k], P[~k]):
        if len(sub) == 0: continue
        end = root + (sub.mean(0) - root) * (0.62 if level < 2 else 0.72); mid = (root + end) / 2 + 0.05 * (end - root)[::-1] * [1, -1]
        ax.add_patch(PathPatch(Path([T(root), T(mid), T(end)], [Path.MOVETO, Path.CURVE3, Path.CURVE3]), fc="none", ec=color, lw=max(lw * 0.72 ** level, 0.35), capstyle="round", zorder=zorder)); tree(ax, sub, end, T, color, lw, level + 1, zorder)


def lungs(ax, x, y, s, share=0.0, lesion=None, trunk=True, scale_lw=1.0, d=0.108):
    """Lungs with the midline base at (x, y) and scale s. lesion: None, 'scar', 'field', 'mix50' or 'diffuse'."""
    T = lambda p: (x + s * p[0], y + s * p[1])
    if trunk:
        for sg in (-1, 1): ax.add_patch(PathPatch(Path([T((0, 1.62)), T((0, 1.28)), T((sg * 0.20, 1.12))], [Path.MOVETO, Path.CURVE3, Path.CURVE3]), fc="none", ec="#CFCAC5", lw=4.2 * scale_lw, capstyle="round", zorder=1))
        ax.plot(*zip(T((0, 2.02)), T((0, 1.5))), color="#CFCAC5", lw=5.0 * scale_lw, solid_capstyle="round", zorder=1)
        ax.add_patch(PathPatch(Path([T((-0.02, 0.62)), T((0.0, 0.86)), T((0.0, 0.98))], [Path.MOVETO, Path.CURVE3, Path.CURVE3]), fc="none", ec=ART, lw=4.2 * scale_lw, capstyle="round", zorder=2))
        for sd in "RL": ax.plot(*zip(T((0.0, 0.97)), T(HILUM[sd])), color=ART, lw=3.2 * scale_lw, solid_capstyle="round", zorder=4)
    for sd in "RL":
        ax.add_patch(Polygon([T(p) for p in OUT[sd]], closed=True, fc=TISSUE, ec=PLEURA, lw=1.0 * scale_lw, zorder=1.5)); P, dist = units(sd, d); m = scar_mask(P, dist, sd, share)
        w = np.zeros(len(P))
        if lesion:
            near = np.array([np.mean(m[np.argsort(((P - p) ** 2).sum(1))[1:7]]) for p in P]) if share else np.zeros(len(P))
            w = {"scar": np.where(m, 1.0, 0.0), "field": np.where(m, 1.0, near), "mix50": np.where(m, 1.0, np.clip(0.5 + near, 0, 1)), "diffuse": np.ones(len(P))}[lesion]
        for p, q, v in zip(P, m, w):
            ax.add_patch(Circle(T(p), 0.41 * d * s, fc=SCAR if q else UNIT, ec="none", zorder=1.8))
        tree(ax, P[~m] if share else P, HILUM[sd], T, ART, 2.6 * scale_lw, zorder=2.5)
        for p, q, v in zip(P, m, w):
            if v > 0.12: ax.add_patch(Circle(T(p), (0.10 + 0.13 * v) * d * s, fc=LESION, ec="white", lw=0.25, zorder=3.5))


def acinus(ax, x, y, r, kind="preserved"):
    """A gas-exchange unit: alveoli around a duct with their arteriole (blue) and venule (red)."""
    ang = np.deg2rad(np.arange(-138, 139, 46)); lwv = {"preserved": 2.4, "fibrotic": 1.2, "honeycomb": 0.8}[kind]
    if kind == "honeycomb":
        ax.add_patch(Circle((x, y), 1.42 * r, fc=SCAR, ec="none", zorder=1))
        for a, b, c in ((-0.55, 0.45, 0.55), (0.6, 0.55, 0.5), (0.05, -0.62, 0.6), (-0.85, -0.45, 0.30), (0.88, -0.32, 0.34), (0.05, 0.95, 0.24)): ax.add_patch(Circle((x + a * r, y + b * r), c * r, fc=CYST, ec=DARK, lw=0.4, zorder=2))
    else:
        f = kind == "fibrotic"
        if f: ax.add_patch(Circle((x, y), 1.42 * r, fc="#B9B2AD", ec="none", zorder=1))
        for a in ang[:-1] if len(ang) > 8 else ang:
            c = (x + 0.92 * r * np.cos(a + np.pi / 2), y + 0.92 * r * np.sin(a + np.pi / 2)); ax.add_patch(Circle(c, (0.30 if f else 0.47) * r, fc="white", ec="#8E8781" if f else "#D99A90", lw=2.2 if f else 0.9, zorder=2))
            if not f:                                                                                     # capillaries on the outside of the alveolus
                for t0, col in ((-60, ART), (15, VEIN)): ax.add_patch(Wedge(c, 0.55 * r, np.rad2deg(a) + 90 + t0, np.rad2deg(a) + 90 + t0 + 50, width=0.05 * r, fc=col, ec="none", zorder=3))
        ax.add_patch(Circle((x, y), 0.5 * r, fc="white", ec="none", zorder=2.5))
    for sg, col in ((-1, ART), (1, VEIN)): ax.add_patch(PathPatch(Path([(x + sg * 0.55 * r, y - 2.15 * r), (x + sg * 0.62 * r, y - 1.6 * r), (x + sg * 1.0 * r, y - 1.05 * r)], [Path.MOVETO, Path.CURVE3, Path.CURVE3]), fc="none", ec=col, lw=lwv, capstyle="round", zorder=4))


def arteriole(ax, x, y, r, lesion=False):
    """Cross-section of an arteriole: adventitia, media, intima and lumen with red cells."""
    lum = 0.34 if lesion else 0.72
    ax.add_patch(Circle((x, y), r, fc="#EADFD6", ec="#A8998C", lw=0.5, zorder=2)); ax.add_patch(Circle((x, y), 0.90 * r, fc="#D98C82" if not lesion else "#C9695C", ec="none", zorder=3))
    if lesion: ax.add_patch(Circle((x, y), 0.60 * r, fc="#F0B27A", ec=LESION, lw=0.6, zorder=4))
    ax.add_patch(Circle((x, y), lum * r, fc="white", ec=ART, lw=0.9, zorder=5)); g = np.random.default_rng(2); n = 3 if lesion else 11
    for a, q in zip(np.linspace(0, 2 * np.pi, n, endpoint=False) + 0.3, g.uniform(0.25, 0.68, n)): ax.add_patch(Circle((x + q * lum * r * np.cos(a), y + q * lum * r * np.sin(a)), 0.085 * r, fc="#C0392B", ec="none", zorder=6))


def arrow(ax, p, q, color=DARK, lw=1.0, ms=8, rad=0.0, z=6):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle="-|>", mutation_scale=ms, color=color, lw=lw, connectionstyle=f"arc3,rad={rad}", shrinkA=0, shrinkB=0, zorder=z))


def gauge(ax, x, y, h, value, top=40.0, w=None, limit=20.0, label=None, fs=6):
    """Column with a mean pulmonary artery pressure; the line marks 20 mmHg."""
    w = w or 0.16 * h; c = LESION if value > limit else ART
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={0.3 * w}", fc="white", ec=DARK, lw=0.6, zorder=3)); ax.add_patch(FancyBboxPatch((x + 0.16 * w, y + 0.03 * h), 0.68 * w, 0.94 * h * value / top, boxstyle=f"round,pad=0,rounding_size={0.2 * w}", fc=c, ec="none", zorder=4))
    yl = y + 0.03 * h + 0.94 * h * limit / top; ax.plot([x - 0.25 * w, x + 1.25 * w], [yl, yl], color=DARK, lw=0.7, zorder=5)
    if label: ax.text(x + w / 2, y - 0.05 * h, label, ha="center", va="top", fontsize=fs, color=c, fontweight="bold")


def spirometry(ax, x, y, s):
    """Volume-time curve of a forced expiration."""
    t = np.linspace(0, 1, 50); ax.plot([x, x, x + s], [y + 0.8 * s, y, y], color=DARK, lw=0.8, solid_capstyle="round"); ax.plot(x + s * t, y + 0.68 * s * (1 - np.exp(-5 * t)), color="#0072B2", lw=1.5)


def transfer(ax, x, y, s):
    """Alveolus, membrane and capillary: transfer of carbon monoxide."""
    ax.add_patch(Circle((x + 0.42 * s, y + 0.52 * s), 0.34 * s, fc="white", ec="#D99A90", lw=1.2, zorder=2)); ax.add_patch(PathPatch(Path([(x, y + 0.02 * s), (x + 0.45 * s, y + 0.10 * s), (x + s, y - 0.02 * s)], [Path.MOVETO, Path.CURVE3, Path.CURVE3]), fc="none", ec=VEIN, lw=3.2, capstyle="round", zorder=1))
    ax.text(x + 0.42 * s, y + 0.62 * s, "CO", ha="center", va="center", fontsize=5.6, zorder=4); arrow(ax, (x + 0.42 * s, y + 0.46 * s), (x + 0.42 * s, y + 0.07 * s), lw=0.8, ms=6)


def ct_slice(ax, x, y, s):
    """Axial CT slice at the bifurcation of the pulmonary artery, with its calliper."""
    from matplotlib.patches import Ellipse
    cx, cy = x + 0.6 * s, y + 0.38 * s; ax.add_patch(Ellipse((cx, cy), 1.25 * s, 0.86 * s, fc="#BDB7B1", ec=DARK, lw=0.6, zorder=1))
    for sg in (-1, 1): ax.add_patch(Ellipse((cx + sg * 0.36 * s, cy), 0.42 * s, 0.64 * s, fc="#33302E", ec="none", zorder=2))
    ax.add_patch(Ellipse((cx - 0.03 * s, cy + 0.10 * s), 0.20 * s, 0.20 * s, fc="#F2EFEC", ec="none", zorder=3)); ax.add_patch(Ellipse((cx + 0.10 * s, cy + 0.14 * s), 0.24 * s, 0.22 * s, fc=ART, ec="white", lw=0.4, zorder=4)); ax.add_patch(Circle((cx, cy - 0.27 * s), 0.08 * s, fc="#F2EFEC", ec="none", zorder=3))
    ax.annotate("", xy=(cx + 0.24 * s, cy + 0.14 * s), xytext=(cx - 0.04 * s, cy + 0.14 * s), arrowprops=dict(arrowstyle="|-|,widthA=0.18,widthB=0.18", color=LESION, lw=0.9, shrinkA=0, shrinkB=0), zorder=6)


def estimate_flow(ax, minimum=True):
    """How the estimate of one patient is made. Units: mm, canvas of 183 x 40."""
    H = dict(ha="center", va="bottom", fontsize=7, fontweight="bold"); T = dict(ha="center", va="top", fontsize=6.2)
    ax.text(30, 36.5, "Tests of the patient", **H); spirometry(ax, 4, 17, 13); ax.text(10.5, 14.5, "FVC", **T); transfer(ax, 23.5, 17.5, 13); ax.text(29.5, 14.5, "$D_{\\mathrm{LCO}}$", **T); ct_slice(ax, 41.5, 17, 14.5); ax.text(50, 14.5, "Pulmonary artery\ndiameter", **T)
    ax.text(30, 5.2, "Compact set: also BNP, tricuspid S′ and RV mid-diameter", ha="center", va="top", fontsize=5.8, color="#555555"); arrow(ax, (63.5, 23), (70.5, 23), lw=1.2)
    ax.text(97, 36.5, "Simulated cases compatible with them", **H); k = 0
    for r in range(2):
        for c in range(4):
            on = k in (2, 5, 6); share = (0.1, 0.55, 0.35, 0.2, 0.6, 0.38, 0.30, 0.05)[k]; X, Y = 79.5 + 11.8 * c, 20.6 - 13.2 * r
            if on: ax.add_patch(FancyBboxPatch((X - 5.6, Y - 0.9), 11.2, 12.4, boxstyle="round,pad=0,rounding_size=1.2", fc="#E3F0F8", ec="#0072B2", lw=0.9, zorder=0.5))
            lungs(ax, X, Y + 0.3, 4.4, share, "diffuse" if k in (2, 4, 5, 6) else None, scale_lw=0.28, d=0.2); k += 1
    arrow(ax, (123.5, 23), (130.5, 23), lw=1.2)
    ax.text(157, 36.5, "Estimate for the patient", **H); gauge(ax, 137, 10.5, 21, 29, w=3.4); ax.plot([138.7] * 2, [16.5, 28.4], color=DARK, lw=0.9, zorder=8)
    ax.text(138.7, 8.8, "mPAP and\n90% interval", **T); ax.add_patch(Wedge((158, 21.5), 6.6, 90 - 0.82 * 360, 90, fc=LESION, ec="none")); ax.add_patch(Wedge((158, 21.5), 6.6, 90, 90 + 0.18 * 360, fc="#E6E2DE", ec="none")); ax.add_patch(Circle((158, 21.5), 3.9, fc="white", ec="none")); ax.text(158, 8.8, "Probability\nof PH", **T)
    for y0, h, c, t in ((10.5, 9, "#D9D9D9", "aged lung"), (19.5, 1.9, "#8C8C8C", "lung lost"), (21.4, 9, LESION, "vascular lesion")): ax.add_patch(Polygon([(169, y0), (172.5, y0), (172.5, y0 + h), (169, y0 + h)], closed=True, fc=c, ec="white", lw=0.4)); ax.text(173.2, y0 + h / 2, t.replace(" ", "\n") if t != "lung lost" else t, va="center", fontsize=5.2)
    ax.text(173, 8.8, "Parts of\nthe pressure", **T)
