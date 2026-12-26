"""Population layer: left atrial pressure per case, what is measured in a patient, and the calibration file."""
import json, os, sys
import numpy as np
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); sys.path.insert(0, os.path.join(ROOT, "src"))
import population as pop
from ph_cohort import draw_lap, make_params


def test_left_atrial_pressure_of_a_case():
    a, b = draw_lap(500, 9000, 8.5, 4.2), draw_lap(500, 9000, 8.5, 4.2)
    assert np.array_equal(a, b) and a.min() >= 1 and abs(a.mean() - 8.5) < 0.7
    assert make_params(1, 8, 0.5, 0, 0, 1, 2, 0.05).LAP == 8.0 and make_params(1, 8, 0.5, 0, 0, 1, 2, 0.05, lap=12.5).LAP == 12.5


def test_fvc_reflects_fibrosis_only_in_part():
    g = np.random.default_rng(0); n = 50000; f = 69 + 10 * g.normal(size=n)
    P = pop.observe(f, 0.6 * f, np.full(n, 10.0), np.full(n, 8.0), dict(dlco_sd=0.25, dlco_level=0.8, dlco_rho=0.2), g.normal(size=(4, n)))
    assert abs(np.corrcoef(f, P.FVC)[0, 1] - 10 / np.hypot(10, pop.SD_REST)) < 0.01 and abs(P.mPAP.std() - pop.SE) < 0.05


def test_calibration_reproduces_the_trial():
    C = json.load(open(pop.CALIBRATION)); assert set(C) == {"diffuse", "mixed", "field"} and C["field"]["chi2"] > C["mixed"]["chi2"] and pop.PH == 20
    s = pop.score(pop.Surface("diffuse").draw(C["diffuse"], "raghu", pop.uniforms()), 25); o = pop.PUBLISHED["raghu"]["observed"]
    assert all(abs(s[k] - o[k]) < 3 * e for k, e in pop.SE_TRIAL.items())


def test_entry_criterion_of_the_trial():
    m, s = pop.source(pop.PUBLISHED["raghu"]); x = np.random.default_rng(0).normal(m, s, 400000); x = x[x > 50]
    assert abs(x.mean() - 69.1) < 0.1 and abs(x.std() - 13.4) < 0.1 and pop.source(pop.PUBLISHED["shorr"]) == (49.3, 16.6)


def test_healthy_lung_does_not_depend_on_the_lap_of_the_patient():
    from lupnet.septal import make_lung
    a, b, c = (make_lung(make_params(1, 6, 0.5, 0, 0, 1, 2, 0.05, lap=l, lap_cal=k)) for l, k in ((8, 8), (16, 8), (8, None)))
    assert a.p.LAP == 8 and b.p.LAP == 16 and np.array_equal(a.ru_ta, b.ru_ta) and np.array_equal(a.ru_a, c.ru_a)
    d = b.equilibrate()["vs"]["PPA"] - a.equilibrate()["vs"]["PPA"]; assert 5 < d < 8


def test_design_weights_recover_the_calibrated_lesion():
    import pandas as pd
    g = np.random.default_rng(0); n = 40000; raw = np.exp(g.normal(0, 1.5, n)) * (g.random(n) < 0.85); T = pd.DataFrame(dict(raw=raw)); T["design"] = [(0.85, 1.0, 1.5)] * n
    x = dict(p_vasc=0.6, a_med=0.7, a_sig=1.0); w = pop.lesion_weight(T, x); les = raw > 0; l = np.log(raw[les]); m = np.average(l, weights=w[les])
    assert abs(w[les].sum() / w.sum() - 0.6) < 1e-9 and abs(m - np.log(0.7)) < 0.03 and abs(np.sqrt(np.average((l - m) ** 2, weights=w[les])) - 1.0) < 0.03
