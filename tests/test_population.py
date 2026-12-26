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
    g = np.random.default_rng(0); n = 50000; f = 69 + pop.R_FIB * 13.4 * g.normal(size=n)
    P = pop.observe(f, 0.6 * f, np.full(n, 10.0), np.full(n, 8.0), dict(dlco_sd=0.25, dlco_level=0.8, dlco_rho=0.2), g.normal(size=(4, n)), 13.4)
    assert abs(np.corrcoef(f, P.FVC)[0, 1] - 0.60) < 0.01 and abs(P.FVC.std() - 13.4) < 0.2 and abs(P.mPAP.std() - pop.SE) < 0.05


def test_calibration_reproduces_the_trial():
    C = json.load(open(pop.CALIBRATION)); assert set(C) == {"diffuse", "mixed", "field"} and C["field"]["chi2"] > 2 * C["mixed"]["chi2"]
    s = pop.score(pop.Surface("diffuse").draw(C["diffuse"], "raghu", pop.uniforms()), 25); o = pop.PUBLISHED["raghu"]["observed"]
    assert all(abs(s[k] - o[k]) < 2.5 * e for k, e in pop.SE_TRIAL.items())
