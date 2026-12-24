#!/usr/bin/env python3
"""Sensitivity of the pressures to the shear that the vessels sense and to the exponent of the target.

The first 20 cases of the calibrated cohort (big2) run again with two other laws, same fibrosis and lesion, nothing refitted:
  mean      mean shear only (w1 = 0) with its best morphometric exponent, b = 0.825
  systemic  pulsatile sensing with the exponent of systemic arteries, b = 0.74

    python3 src/sensing_sensitivity.py          # reads data/sensing_sensitivity.tsv
    python3 src/sensing_sensitivity.py --run    # simulates the 40 cases (about 20 min on one core) and rewrites it
"""
import argparse, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); TSV = os.path.join(ROOT, "data", "sensing_sensitivity.tsv")
LAWS = {"mean": (0.825, 0.0), "systemic": (0.74, 2.865)}
N = 20


def simulate(only=range(N), out=TSV):
    import ph_cohort as pc
    from cohort_io import cases, last_visit
    from lupnet.sim import run
    B, M = pc.DESIGN["big2"], pc.MS
    stop, A, t0, ypu = pc.draws(B["n"], B["seed"], B["lo"], B["hi"], M["p_vasc"], M["a_med"], M["a_sig"]); rows = []
    ref = {i: d for i, d in cases(os.path.join(ROOT, "results", "ph_cohorts"), "big2") if i < N}
    for i in only:
        x = last_visit(ref[i])[1]; r = dict(case=i, lesion_A=A[i], healthy_ref=x.healthy, mPAP_ref=x.mPAP, mPAP0_ref=ref[i].mPAP.iloc[0])
        for k, (b, w1) in LAWS.items():
            p = pc.make_params(B["pseed"] + i, 8, float(stop[i]), float(A[i]), float(t0[i]), float(ypu[i]), M["tau"], M["cap"]); p.b, p.w1 = b, w1
            d = pd.DataFrame(run(p, do_exercise=False)[0]); y = last_visit(d)[1]
            r.update({f"healthy_{k}": y.healthy, f"mPAP_{k}": y.mPAP, f"mPAP0_{k}": d.mPAP.iloc[0]})
        rows.append(r); print(i, flush=True)
    pd.DataFrame(rows).round(4).to_csv(out, sep="\t", index=False)


def main():
    a = argparse.ArgumentParser(); a.add_argument("--run", action="store_true")
    if a.parse_args().run: simulate()
    T = pd.read_csv(TSV, sep="\t")
    for k, (b, w1) in LAWS.items():
        s = (T[f"healthy_{k}"] - T.healthy_ref).abs() < 0.02; d = (T[f"mPAP_{k}"] - T.mPAP_ref)[s]      # cases that reach the same stage
        print(f"{k:8s} b = {b}, w1 = {w1}: healthy lung {T[f'mPAP0_{k}'].iloc[0]:.1f} mmHg (reference {T.mPAP0_ref.iloc[0]:.1f}); {s.sum()} of {len(T)} cases reach the stage of the reference; "
              f"final mPAP {d.median():+.1f} mmHg ({d.min():+.1f} to {d.max():+.1f}), r = {np.corrcoef(T[f'mPAP_{k}'][s], T.mPAP_ref[s])[0, 1]:.2f}, "
              f"above 20 mmHg {int((T[f'mPAP_{k}'][s] > 20).sum())} against {int((T.mPAP_ref[s] > 20).sum())}")


if __name__ == "__main__":
    main()
