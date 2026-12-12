#!/usr/bin/env python3
"""Pressure added by the lesion, case by case: every case of the calibrated cohort against its pair without lesion.

`big2_nolesion` (WHAT=paired bash scripts/cohorts_local.sh; not shipped) has the seeds of `big2`, so every case has the
fibrosis of its pair and no vascular lesion. The difference of the last-visit mPAP is what the lesion adds, for the
lesion confined to the scar (`big2_scar`), spreading from it (`big2_field`), mixed (`big2_mix50`) and in the whole
lung (`big2`). The pairs are written to data/paired_lesion.tsv, which is versioned; without the cohort the script
reads that table.

    python3 src/paired_lesion.py        # table S29
"""
import os, sys
import numpy as np, pandas as pd
from scipy.stats import wilcoxon
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cohort_io import final_visits, cases, last_visit

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); F = os.path.join(ROOT, "results", "ph_cohorts")
PAIRS = os.path.join(ROOT, "data", "paired_lesion.tsv"); OUT = os.path.join(ROOT, "results", "figures")
ARMS = (("scar", "big2_scar"), ("field", "big2_field"), ("mixed", "big2_mix50"), ("diffuse", "big2"))


def build():
    """One row per case. A case that ends earlier with the lesion (two of the spreading lesion do) is compared at
    that visit of its pair, so both members of a pair always have the same fibrosis."""
    none = dict(cases(F, "big2_nolesion")); N = final_visits(F, "big2_nolesion").set_index("case")
    T = pd.DataFrame({"FVC": N.FVC, "DLCO": N.DLCO, "mPAP_none": N.mPAP})
    for name, tag in ARMS:
        D = final_visits(F, tag).set_index("case").reindex(T.index); T["lesion_A"] = D.vasc_A; T[f"mPAP_{name}"] = D.mPAP; ref = []
        for i, d in cases(F, tag):
            x, n = last_visit(d)[1], none[i]; j = int(np.argmin(np.abs(n.t.values - x.t)))
            assert abs(n.t.values[j] - x.t) < 1e-9 and abs(n.healthy.values[j] - x.healthy) < 1e-9, f"{tag} case {i}: the fibrosis of the pair differs"
            ref.append((i, float(n.mPAP.values[j])))
        T[f"added_{name}"] = T[f"mPAP_{name}"] - pd.Series(dict(ref)).reindex(T.index)
    return T.reset_index()


def summary(T):
    rows = []
    for sub, m in (("with lesion", T.lesion_A > 0), ("without lesion (control)", T.lesion_A == 0)):
        x = T[m]
        for name, _ in ARMS:
            d, w = x[f"added_{name}"].values, x[f"mPAP_{name}"].values; o = w - d
            rows.append(dict(cases=sub, lesion=name, n=len(x), added_median=np.median(d), added_q25=np.percentile(d, 25), added_q75=np.percentile(d, 75), added_max=d.max(),
                             add_1_mmHg_or_more=int((d >= 1).sum()), add_5_mmHg_or_more=int((d >= 5).sum()),
                             gt20_without=int((o > 20).sum()), gt20_with=int((w > 20).sum()), cross_20=int(((o <= 20) & (w > 20)).sum()),
                             ge25_without=int((o >= 25).sum()), ge25_with=int((w >= 25).sum()), cross_25=int(((o < 25) & (w >= 25)).sum()),
                             P_wilcoxon=wilcoxon(d).pvalue if np.any(np.abs(d) > 1e-9) else np.nan))
    return pd.DataFrame(rows)


def main():
    have = os.path.exists(os.path.join(F, "big2_nolesion.tsv.gz")) or os.path.exists(os.path.join(F, "big2_nolesion_000.tsv"))
    if have:
        T = build(); T.round(4).to_csv(PAIRS, sep="\t", index=False)
    T = pd.read_csv(PAIRS, sep="\t"); S = summary(T); os.makedirs(OUT, exist_ok=True)
    S.round(3).to_csv(os.path.join(OUT, "TableS29_paired_lesion.tsv"), sep="\t", index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30); print(S.round(2).to_string(index=False))
    print(f"{len(T)} pairs; highest mPAP without lesion {T.mPAP_none.max():.1f} mmHg; table S29 written" + ("" if have else " from data/paired_lesion.tsv"))


if __name__ == "__main__":
    main()
