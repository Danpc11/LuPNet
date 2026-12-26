#!/usr/bin/env python3
"""Influence of the capillaries that survive in fibrotic units (fib_c, 0.25 in the cohorts) on a lesion confined to the scar.

The first 20 cases with a lesion of the reference cohort (--cases N for more) are simulated again with fib_c = 0.5 and 1.0, without
lesion, with the scar-only lesion, and with the scar-only lesion 5.8 times more severe. The final pressures are written to
data/scar_capillaries.tsv; without --run the script reads that table.

    python3 src/scar_capillaries.py [--run --jobs N --cases N]
"""
import argparse, os, sys
from multiprocessing import Pool
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cohort_io import DESIGN, MANUSCRIPT as MS, last_visit
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); OUT = os.path.join(ROOT, "data", "scar_capillaries.tsv")
TMP = os.path.join(ROOT, "results", "scar_capillaries"); LESION = {"none": 0.0, "scar": 1.0, "scar_x5.8": 5.8}


def one(job):
    i, fc, name = job; f = os.path.join(TMP, f"{i:03d}_{fc}_{name}.tsv")
    if not os.path.exists(f):
        from ph_cohort import draws, make_params
        from lupnet.sim import run
        D = DESIGN["big2"]; stop, A, t0, ypu = draws(D["n"], D["seed"], D["lo"], D["hi"], MS["p_vasc"], MS["a_med"], MS["a_sig"])
        p = make_params(D["pseed"] + i, 8, float(stop[i]), float(A[i]), float(t0[i]), float(ypu[i]), MS["tau"], MS["cap"], where="scar", a_scale=LESION[name])
        p.fib_c = fc; d = pd.DataFrame(run(p, do_exercise=False)[0]); r0, x = last_visit(d)
        pd.DataFrame([dict(case=i, fib_c=fc, lesion=name, lesion_A=A[i], FVC=100 * x.FVC / r0.FVC, mPAP=x.mPAP)]).to_csv(f, sep="\t", index=False)
    return pd.read_csv(f, sep="\t")


def main():
    a = argparse.ArgumentParser(); a.add_argument("--run", action="store_true"); a.add_argument("--jobs", type=int, default=2); a.add_argument("--cases", type=int, default=20); a = a.parse_args()
    if a.run:
        os.makedirs(TMP, exist_ok=True); S = pd.read_csv(os.path.join(ROOT, "data", "scar_severity.tsv"), sep="\t"); ids = S.index[S.lesion_A > 0][:a.cases]
        jobs = [(int(i), fc, n) for i in ids for fc in (1.0, 0.5) for n in LESION]
        with Pool(a.jobs) as P: R = pd.concat(P.imap_unordered(one, jobs, chunksize=1))
        W = R.pivot_table(index=["case", "lesion_A", "fib_c"], columns="lesion", values="mPAP").add_prefix("mPAP_").reset_index()
        W = W.merge(R[R.lesion == "none"][["case", "fib_c", "FVC"]]).sort_values(["fib_c", "case"]); W.round(4).to_csv(OUT, sep="\t", index=False)
    T = pd.read_csv(OUT, sep="\t")
    for fc, G in T.groupby("fib_c"):
        for k in ("mPAP_scar", "mPAP_scar_x5.8"):
            d = G[k] - G.mPAP_none
            print(f"fib_c {fc}: {k[5:]:9s} n {len(G)} | added median {d.median():.2f} (IQR {d.quantile(.25):.2f}-{d.quantile(.75):.2f}), max {d.max():.2f} mmHg | highest mPAP {G[k].max():.1f} | >= 25 mmHg: {(G[k] >= 25).sum()} | without lesion, highest {G.mPAP_none.max():.1f}")


if __name__ == "__main__":
    main()
