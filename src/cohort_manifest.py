#!/usr/bin/env python3
"""Manifest of the simulated cohorts (data/cohorts_manifest.tsv): tag, cases, command, seeds, code version, md5.

    python3 src/cohort_manifest.py            # write the manifest
    python3 src/cohort_manifest.py --check    # verify that every shipped cohort matches its md5
Cohorts written before 0.4.0 do not store their generating parameters or the code version; the manifest records the
command, and `written_with` is "not recorded" for them. `reproduced_with` is the version with which every case was
simulated again and found identical (src/verify_cohorts.py, data/cohorts_verification.tsv).
"""
import argparse, hashlib, os, re, sys
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lupnet

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); F = os.path.join(ROOT, "results", "ph_cohorts")
OUT = os.path.join(ROOT, "data", "cohorts_manifest.tsv"); VER = os.path.join(ROOT, "data", "cohorts_verification.tsv")
from cohort_io import DESIGN
_args = lambda d: f"--n {d['n']} --seed {d['seed']} --pseed {d['pseed']} --lo {d['lo']} --hi {d['hi']}"
BIG, ADV, ALT = _args(DESIGN["big2"]), _args(DESIGN["adv2"]), f"--n {DESIGN['altF']['n']} --seed {DESIGN['altF']['seed']} --pseed {DESIGN['altF']['pseed']} --vmode fibrosis"
RUN = "ph_cohort.py run --tag {tag} "
SPEC = {  # tag: arguments
    "big2": BIG, "adv2": ADV, "altF": ALT,
    "hom": "fibrosis_only_cohorts.py --arm hom --n 60 (seeds 100 + case)", "het": "fibrosis_only_cohorts.py --arm het --n 38 (seeds 100 + case)",
    "big2_uip": BIG + " --pattern uip", "big2_nsip": BIG + " --pattern nsip",
    "adv2_uip": ADV + " --pattern uip", "adv2_nsip": ADV + " --pattern nsip",
    "big2_cdmx": BIG + " --PB 585", "adv2_cdmx": ADV + " --PB 585", "altF_cdmx": ALT + " --PB 585",
    "big2_scar": BIG + " --where scar", "big2_field": BIG + " --where field --a_scale 5.8", "adv2_field": ADV + " --where field --a_scale 5.8",
    "big2_mix50": BIG + " --where mixed --mix 0.25 --a_scale 2.0", "adv2_mix50": ADV + " --where mixed --mix 0.25 --a_scale 2.0",
    "tau1.0": BIG + " --tau 1.0", "tau3.0": BIG + " --tau 3.0", "pv0.50": BIG + " --p_vasc 0.50", "pv0.85": BIG + " --p_vasc 0.85",
}


# Cohorts that scripts/cohorts_local.sh can generate and that are not shipped: they may sit in results/ph_cohorts/ without
# being in the manifest. They enter SPEC, and the manifest, when they are added to the repository.
_VOL, _RV = " --geometry anatomical", " --edv_max 152"
_SEV = "--n 120 --seed 8000 --pseed 50000 --lo 0.15 --hi 0.85 --p_vasc 1.0 --a_med 15 --a_sig 0.6 --edv_max 152"
LOCAL = {
    "big2_vol": BIG + _VOL, "adv2_vol": ADV + _VOL, "big2_scar_vol": BIG + _VOL + " --where scar",
    "big2_field_vol": BIG + _VOL + " --where field --a_scale 5.8", "adv2_field_vol": ADV + _VOL + " --where field --a_scale 5.8",
    "big2_mix50_vol": BIG + _VOL + " --where mixed --mix 0.25 --a_scale 2.0", "adv2_mix50_vol": ADV + _VOL + " --where mixed --mix 0.25 --a_scale 2.0",
    "big2_rv": BIG + _RV, "adv2_rv": ADV + _RV, "big2_uip_rv": BIG + " --pattern uip" + _RV, "adv2_uip_rv": ADV + " --pattern uip" + _RV,
    "big2_nsip_rv": BIG + " --pattern nsip" + _RV, "adv2_nsip_rv": ADV + " --pattern nsip" + _RV,
    "big2_age0": BIG + " --p_vasc 0 --age_M 0 --age_sigma 0", "big2_age0_lesion": BIG + " --age_M 0 --age_sigma 0",
    "big2_age15": BIG + " --p_vasc 0 --age_M 0.15", "big2_age45": BIG + " --p_vasc 0 --age_M 0.45",
    "big2_nolesion": BIG + " --p_vasc 0", "big2_scar_x5.8": BIG + " --where scar --a_scale 5.8",
    "sev2": _SEV, "sev2_uip": _SEV + " --pattern uip", "sev2_nsip": _SEV + " --pattern nsip",
}


def is_local(tag):
    """A cohort that a script generates and the repository does not ship (pattern cohorts at another altitude included)."""
    return tag in LOCAL or re.fullmatch(r"(big2|adv2)_(uip|nsip)_pb\d+(\.\d+)?", tag) is not None


def packed():
    """Tags of the packed cohorts in results/ph_cohorts/."""
    return {f[:-7] for f in os.listdir(F) if f.endswith(".tsv.gz")}


def md5(path):
    return hashlib.md5(open(path, "rb").read()).hexdigest()


def build():
    rows = []
    V = pd.read_csv(VER, sep="\t").set_index("cohort") if os.path.exists(VER) else None
    for tag, args in SPEC.items():
        f = os.path.join(F, tag + ".tsv.gz"); d = pd.read_csv(f, sep="\t", low_memory=False)
        ver = str(d["lupnet_version"].iloc[0]) if "lupnet_version" in d else "not recorded"
        rep = lupnet.__version__ if V is not None and tag in V.index and V.loc[tag, "identical"] == V.loc[tag, "cases"] == d.case.nunique() else "not verified"
        rows.append(dict(cohort=tag, cases=int(d.case.nunique()), command=args if args.startswith("fibrosis_only") else RUN.format(tag=tag) + args,
                         lesion_priors="none" if tag in ("hom", "het") else "p_vasc 0.7, A lognormal(1.5, 1.1), t0 U(0, 10) y, tau 2 y, cap 0.05 unless the command says otherwise",
                         tree_units=256, written_with=ver, reproduced_with=rep, md5=md5(f)))
    return pd.DataFrame(rows)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--check", action="store_true"); a = ap.parse_args()
    if a.check:
        M = pd.read_csv(OUT, sep="\t"); bad = [r.cohort for r in M.itertuples() if os.path.exists(os.path.join(F, r.cohort + ".tsv.gz")) and md5(os.path.join(F, r.cohort + ".tsv.gz")) != r.md5]
        missing = sorted(set(M.cohort) - packed()); local = sorted(t for t in packed() - set(M.cohort) if is_local(t))
        extra = sorted(t for t in packed() - set(M.cohort) if not is_local(t))
        if bad or extra or missing:
            raise SystemExit(f"cohorts that differ from the manifest: {bad}; missing: {missing}; cohorts that no script generates: {extra}")
        print(f"{len(M)} cohorts match data/cohorts_manifest.tsv" + (f"; generated here and not shipped: {', '.join(local)}" if local else ""))
    else:
        build().to_csv(OUT, sep="\t", index=False); print(OUT, "written")
