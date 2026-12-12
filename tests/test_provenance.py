"""Provenance and the shared readers: cohorts match their manifest; one definition of the final visit and the lesion."""
import os, sys
import numpy as np, pandas as pd
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, os.path.join(ROOT, "src"))
import cohort_manifest
from cohort_io import last_visit, usable, applied_severity, effective_lesion, MANUSCRIPT


def test_cohorts_match_the_manifest():
    M = pd.read_csv(cohort_manifest.OUT, sep="\t")
    have = cohort_manifest.packed()
    # the shipped cohorts are all there; anything else is a cohort that scripts/cohorts_local.sh generates and that is not shipped
    assert set(M.cohort) == set(cohort_manifest.SPEC) <= have and all(cohort_manifest.is_local(t) for t in have - set(M.cohort))
    assert not set(cohort_manifest.SPEC) & set(cohort_manifest.LOCAL)
    for r in M.itertuples():
        assert cohort_manifest.md5(os.path.join(cohort_manifest.F, r.cohort + ".tsv.gz")) == r.md5, r.cohort


def test_last_visit_is_the_last_viable_one():
    d = pd.DataFrame(dict(mPAP=[14.0, 20.0, 30.0, 80.0], gas_ok=[True, True, True, False], Q=[5.0, 5.0, 4.0, 2.0], converged=[1, 1, 0, 1]))
    r0, x = last_visit(d)
    assert r0.mPAP == 14.0 and x.mPAP == 30.0
    assert usable(d).tolist() == [True, True, False, False]


def test_one_definition_of_the_lesion():
    d = pd.DataFrame(dict(vasc_A=[2.0, 2.0], t_vasc0=[1.0, 1.0], years=[0.0, 3.0], a_scale=[3.0, 3.0], tau=[4.0, 4.0]))
    assert applied_severity(d) == 6.0
    full = 6.0 * (1 - np.exp(-(np.array([0.0, 3.0]) + 1.0) / 4.0))
    assert np.allclose(effective_lesion(d), [0.0, full[1]])              # the first row is the baseline, simulated without lesion
    assert np.allclose(effective_lesion(d, years=np.array([0.0, 3.0])), full)
    f = d.assign(vmode="fibrosis", healthy=[1.0, 0.6])
    assert np.allclose(effective_lesion(f), [0.0, 6.0 * 0.4 / 0.5])       # lesion proportional to the extent of fibrosis
    assert MANUSCRIPT["tau"] == 2.0 and MANUSCRIPT["p_vasc"] == 0.7


def test_local_cohorts_are_those_of_the_script():
    """Every cohort of scripts/cohorts_local.sh is either shipped (SPEC) or declared as generated locally (LOCAL)."""
    import re
    sh = open(os.path.join(ROOT, "scripts", "cohorts_local.sh"), encoding="utf8").read()
    tags = {t.replace("$SUF", "") for t in re.findall(r'SPECS\+="([A-Za-z0-9_.$]+)"', sh)}
    assert tags and tags <= set(cohort_manifest.SPEC) | set(cohort_manifest.LOCAL), tags - set(cohort_manifest.SPEC) - set(cohort_manifest.LOCAL)
    assert cohort_manifest.is_local("big2_uip_pb585") and not cohort_manifest.is_local("anything_else")


def test_partial_verification_does_not_replace_the_record(tmp_path, monkeypatch):
    import verify_cohorts
    record = os.path.join(ROOT, "data", "cohorts_verification.tsv"); before = open(record, "rb").read()
    monkeypatch.setattr(verify_cohorts, "WORK", str(tmp_path))
    pd.DataFrame([dict(cohort="hom", case=0, visits_stored=5, visits_new=5, columns=70, max_rel_diff=0.0, column="", mPAP_stored=17.0, mPAP_new=17.0)]
                 ).to_csv(tmp_path / "hom__000.tsv", sep="\t", index=False)
    verify_cohorts.cmd_summary(None)
    assert open(record, "rb").read() == before and (tmp_path / "summary.tsv").exists()
    R = pd.read_csv(record, sep="\t"); M = pd.read_csv(cohort_manifest.OUT, sep="\t")
    assert len(R) == len(M) and (R.identical == R.cases).all() and R.cases.sum() == M.cases.sum()


def test_table_record(tmp_path):
    import table_checksums as tc
    R = pd.read_csv(tc.OUT, sep="\t")
    assert len(R) == 24 and set(R.table[R["how"] == "numeric"]) == set(os.listdir(tc.REF))
    ref = os.path.join(tc.REF, "TableS13_detection.tsv"); D = pd.read_csv(ref, sep="\t")
    num = [c for c in D.columns if pd.api.types.is_numeric_dtype(D[c])]
    a = D.copy(); a[num[-1]] = a[num[-1]] + 0.005; a.to_csv(tmp_path / "a.tsv", sep="\t", index=False)
    b = D.copy(); b[num[-1]] = b[num[-1]] + 0.2; b.to_csv(tmp_path / "b.tsv", sep="\t", index=False)
    assert tc.close(str(tmp_path / "a.tsv"), ref) and not tc.close(str(tmp_path / "b.tsv"), ref)


def test_resuming_refuses_other_parameters(tmp_path):
    """A case file written with one set of parameters is not taken as a case of another experiment."""
    import ph_cohort
    f = tmp_path / "x_000.tsv"
    pd.DataFrame([dict(mPAP=14.0, tau=2.0, p_vasc=0.7, vmode="independent", pattern="calibrated", EDV_max=180.0)]).to_csv(f, sep="\t", index=False)
    same = dict(tau=2.0, p_vasc=0.7, vmode="independent", pattern="calibrated", EDV_max=180.0, where="diffuse")     # 'where' is not stored: not compared
    assert ph_cohort.other_parameters(str(f), same) == []
    diff = ph_cohort.other_parameters(str(f), dict(same, tau=3.0, vmode="fibrosis", EDV_max=152.0))
    assert len(diff) == 3 and diff[0].startswith("tau")


def test_tool_inputs_and_weights():
    """A BNP of zero is not an observation; every simulated case has one vote; the calibrated interval is wider."""
    import noninvasive_tool as nt
    R = pd.DataFrame(dict(case=["a"] * 4 + ["b"], lost=[0.2] * 5, Aeff=[0.0, 0, 0, 0, 2], mPAP=[16.0, 17, 18, 19, 40], PVR=[2.0, 2, 2, 2, 7],
                          FVC=[70.0] * 5, DLCO=[50.0] * 5, tag=["big2"] * 5))
    R["cw"] = 1.0 / R.groupby("case")["case"].transform("size"); R["cw"] = R.cw / R.cw.mean()
    w = nt.posterior(R, dict(FVC=70.0, DLCO=50.0), [], {})
    assert np.isclose(w[:4].sum(), 0.5) and np.isclose(w[4], 0.5)
    tr = pd.DataFrame(dict(mPAP=np.linspace(15, 50, 12), logBNP=np.r_[-np.inf, np.linspace(3, 6, 11)], sPAP_echo=np.linspace(30, 80, 12),
                           PA_diam=np.nan, RV_FAC=np.nan, RA_area=np.nan))
    M = nt.fit_obs(tr); assert all(np.isfinite(v).all() for v in M.values()) and "logBNP" in M
    assert np.isfinite(nt.posterior(R, dict(FVC=70.0, DLCO=50.0, logBNP=-np.inf), ["logBNP"], M)).all()
    s0, s1 = nt.summarise(R, w), nt.summarise(R, w, extra_sd=8.0)
    assert s1["hi"] - s1["lo"] > s0["hi"] - s0["lo"] and (s1["lo_ref"], s1["hi_ref"]) == (s0["lo"], s0["hi"])
    assert nt.discrepancy_sd([20.0, 30.0], [4.0, 4.0], [20.0, 30.0]) == 0.0
    # interval and probability describe the same distribution: visits at 21 to 23 mmHg spread by 9 mmHg give PH a real chance
    Q = pd.DataFrame(dict(case=list("abc"), lost=0.2, Aeff=0.0, mPAP=[21.0, 22.0, 23.0], PVR=2.0, FVC=70.0, DLCO=50.0)); q = np.ones(3) / 3
    r0, r1 = nt.summarise(Q, q), nt.summarise(Q, q, extra_sd=9.0)
    assert r0["pPH"] == 0.0 and r1["pPH_ref"] == 0.0 and 0.3 < r1["pPH"] < 0.45 and r1["lo"] < 25 < r1["hi"] and r1["pPH20"] > r1["pPH"]


def test_a_cohort_verified_in_full_updates_its_row(tmp_path, monkeypatch):
    """Every case of one cohort, compared with the cohort file as it is now, replaces that row of the record and no other."""
    import verify_cohorts
    rec = tmp_path / "data" / "cohorts_verification.tsv"; (tmp_path / "data").mkdir(); (tmp_path / "work").mkdir(); (tmp_path / "results" / "ph_cohorts").mkdir(parents=True)
    pd.DataFrame(dict(cohort=["x", "y"], cases=[2, 3], identical=[2, 3], max_rel_diff=[0.0, 0.0], max_mPAP_diff=[0.0, 0.0])).to_csv(rec, sep="\t", index=False)
    pd.DataFrame(dict(cohort=["x", "y"], cases=[2, 3])).to_csv(tmp_path / "data" / "cohorts_manifest.tsv", sep="\t", index=False)
    (tmp_path / "results" / "ph_cohorts" / "x.tsv.gz").write_bytes(b"now")
    for k, v in dict(ROOT=str(tmp_path), WORK=str(tmp_path / "work"), MAN=str(tmp_path / "data" / "cohorts_manifest.tsv"), F=str(tmp_path / "results" / "ph_cohorts")).items():
        monkeypatch.setattr(verify_cohorts, k, v)
    row = lambda c, i, d, md5: pd.DataFrame([dict(cohort=c, case=i, visits_stored=5, visits_new=5, columns=70, max_rel_diff=d, column="", mPAP_stored=20.0, mPAP_new=20.0 + d, stored_md5=md5)])
    now = verify_cohorts.packed_md5("x")
    row("x", 0, 0.0, now).to_csv(tmp_path / "work" / "x__000.tsv", sep="\t", index=False); row("x", 1, 0.5, now).to_csv(tmp_path / "work" / "x__001.tsv", sep="\t", index=False)
    row("y", 0, 0.0, "another-file").to_csv(tmp_path / "work" / "y__000.tsv", sep="\t", index=False)
    verify_cohorts.cmd_summary(None); R = pd.read_csv(rec, sep="\t").set_index("cohort")
    assert R.loc["x", "identical"] == 1 and R.loc["x", "max_rel_diff"] == 0.5 and R.loc["y", "identical"] == 3
