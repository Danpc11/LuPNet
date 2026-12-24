# Figures of the article

Files keep their own names; this is their place in the article.

| Article | File or table of the repository |
|---|---|
| Figures 1, 2, 3 | `Figure1`, `Figure2`, `Figure3` |
| Figure 4 | `Figure5` |
| Figure 5 | `Figure_estimate` |
| Figures S1, S2, S3 | `Figure_model`, `Figure_uncertainty`, `Figure4` |
| Not in the article | `Figure6` |
| Table 1; Table 3 | S25; S22 |
| Table S1; S2; S3 | S2; `data/cohorts_manifest.tsv`; THEORY.md 4.2 |
| Table S4; S5; S6; S7; S8 | S29; S31; S32; S27; S17 |
| Table S9 | `src/robustness_checks.py` and `results/ph_cohorts/` |
| Table S10; S11; S12; S13 | S16; S23; S22; S30 |

The headings below use the names of the files.

Built by `src/make_figures_story.py --clinical FILE` (Figures 1–6; the panels with patients need the clinical file, and Figures 5 and 6 the tables of `noninvasive_tool.py --clinical FILE`). Simulated cases are runs of the model; pulmonary hypertension is mPAP > 20 mmHg (2022 ESC/ERS), with 25, 35 and 40 mmHg kept as severity classes; patients are 47 adults with fibrosing interstitial lung disease and right heart catheterisation (43 with FVC, DLCO and mPAP).

Layout and colour. Every figure is a fixed grid of cells on a 180 mm canvas; the panel letter sits in the top-left corner of its cell, so letters are aligned and those of the first column are flush with the left edge. One colour-blind-safe palette (Okabe–Ito) is used throughout and a colour always means the same thing: grey, no lesion or the calibrated pattern; vermilion, a vascular lesion and the diffuse lesion; amber, a lesion spreading from the scar; pink, the mixed lesion; blue, the UIP pattern and the estimate of the model for a patient; green, the NSIP pattern; black, measurements in patients; tissue (preserved, fibrotic, honeycomb) in greys.

**Figure 1. One shear-stress rule builds the normal human pulmonary circulation.** A) The model: lung with its arterial tree, gas-exchange units (preserved, fibrotic, honeycomb), and the arteriole of a unit, normal and with the vascular lesion. B) Diameter by Strahler order of the human pulmonary arterial tree (circles), of the shared law fitted with one free scale and exponent b = 0.9 (solid) and with the systemic exponent (dashed). C) Predicted against measured diameter for arteries (fitted) and veins (not refitted); the factor is the geometric mean error. D) Diameter error against the exponent b, with pulsatile sensing and with mean shear only; dotted lines, the systemic exponent and Murray's law. E) mPAP of the healthy model lung with the per-vessel law and with the shared law; grey band, healthy adults (mean ± SD). F) Diameter by generation of the explicit tree of the model (scale fixed on the main pulmonary artery, b = 0.925) and the measured value at matched flow. G) Pressure drop per Strahler order of the arterial tree.

**Figure 2. In mild-to-moderate disease fibrosis alone does not produce pulmonary hypertension, and it multiplies the effect of a lesion.** A) The same lung healthy, with 40% of its units lost, and with 40% lost and a lesion of severity 4; bars, mPAP given by the model. B) mPAP against the fraction of lung lost in 60 simulated cases without lesion (grey, one line per case) and the fitted pressure surface (black). C) mPAP against FVC at the visit of the same 60 cases, with the linear fit. D) mPAP against FVC in 47 catheterised patients, with the linear fit. E) mPAP against lung lost for lesions of severity 0 to 8 (surface fitted to 11,022 simulated visits, R² = 0.998). F) mPAP added by a lesion of severity 2 and 4 at 5%, 30% and 60% of lung lost. G) Rise of mPAP per L/min between rest and a cardiac output of 10 L/min in 70 simulated cases; lines, medians. Dotted lines, 20 mmHg. Lesion severity is the resistance added to each terminal arteriole, in units of its normal resistance.

**Figure 3. The lesion that raises pressure sits in preserved lung.** A) Four locations of the same lesion: scar only; spreading from the scar; mixed (0.5 of the severity in every unit plus 1.5 times the severity spreading); diffuse. Dark units, scar; orange marks, lesion (size, severity). B) Median mPAP of the simulated cases carrying a lesion, by lung lost, for each location (same fibrosis and same lesion draws in the four cohorts; 140 cases each). C) Correlation between mPAP and FVC in mild-to-moderate disease (FVC 50–90%; n = 113–114). D) Cases with mPAP > 40 mmHg among those with FVC < 50% (n = 144–147; no advanced cohort for the scar-only lesion). E) Cases with mPAP > 20 mmHg among those with FVC ≥ 70% (n = 22 per cohort), and in the patients. Bars, estimate; error bars, 95% bootstrap interval; dashed lines, patients with IPF from the literature. Colours of B–E as the titles of A.

**Figure 4. The result holds for the UIP and the fibrotic NSIP pattern.** A) One simulated lung of each pattern with 40% of its units lost. B) Pressure categories in mild-to-moderate disease (FVC 50–90%) with the calibrated, UIP and NSIP patterns, and in patients with IPF (diamonds). C) Cases with mPAP ≥ 25 mmHg among those with FVC < 50%; dashed line, transplant candidates with IPF. D) mPAP against lung lost for lesions of severity 0, 2 and 4 with the UIP (solid) and NSIP (dashed) pattern. E) DLCO against FVC at the visit, with linear fits. F) Years from the healthy lung to the visit, one point per simulated case; bar, median. Error bars, 95% bootstrap interval.

**Figure 5. In catheterised patients, pressure does not follow lung function.** A, B) mPAP against FVC and DLCO by tomographic pattern, with the linear fit of all patients. C) Patients with mPAP > 20 mmHg by FVC, and the simulated cases with a lesion spreading from the scar and with a diffuse lesion. D) mPAP of each patient measured by catheterisation (circles) and the split of the model estimate into the aged lung, the lung lost and the vascular lesion (bars); patients ranked by measured mPAP. Dotted lines, 20 mmHg.

**Figure 6. Flow unmasks the lesion, and it can be identified without catheterisation.** A) mPAP at rest and at imposed cardiac outputs of 7.5 and 10 L/min in 70 simulated cases, one line per case; dotted line, 20 mmHg. B) mPAP/cardiac output slope between rest and 10 L/min of each case; dotted line, 3 mmHg per L/min. C) The estimate for a patient: FVC and DLCO, and any of the optional measurements, select the simulated visits compatible with them; their distribution gives the probability of PH, mPAP with its interval, and the parts due to the lung lost and to the lesion. D) Area under the ROC curve for mPAP > 20 mmHg in 43 patients, cross-validated, for the model-based estimate (range over repeats) and for logistic regression on the same inputs in the patients with complete data. E) Estimated probability of mPAP > 20 mmHg of each patient by measured mPAP, with FVC and DLCO and with every optional input; dotted lines, 0.3 and 0.7. F) Estimated against measured mPAP with every optional input, with the linear fit; bars, 90% interval; dotted line, identity.

**Figure_estimate** (`src/make_figure_estimate.py`). A) Procedure of the estimate. B) Correlation of the noninvasive tests with mPAP and PVR. C) Cross-validated area under the curve by set of inputs. D) Estimated probability of PH. E, F) Estimated against measured mPAP with the minimum and the compact set. G) Error against PVR.

**Figure_model** (`src/make_figure_model.py`). A) Network: arterial tree, sub-tree of each unit, units and venous tree; eight units stand for the 256. B) Elements in series of a unit and factors of its states (`data/calibrated_ipf_params.json`). C) Sequence of the calculation.

**Figure_uncertainty** (`src/make_figure_uncertainty.py`; needs the output of `src/parameter_uncertainty.py`). A) mPAP of the 200 reference cases without lesion and with the diffuse lesion. B) Pressure added by the lesion against FVC. C) Lesion parameters that agree with the published values. D) Intervals with fixed and uncertain parameters.

**Graphical_abstract** (`src/graphical_abstract.py`). Pressure of a lung with 40% of its units lost without lesion, with the lesion in the scar and with the diffuse lesion of severity 4; procedure of the estimate.
