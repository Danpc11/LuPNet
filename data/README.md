# Data

No patient data are stored in this repository.

| File | Content | Source |
|---|---|---|
| `huang1996_pulmonary_arteries.tsv` | Human pulmonary arterial tree by diameter-defined Strahler order: number of elements `N`, diameter `D_cm`, length `L_cm`, apparent blood viscosity `mu_cP` (not in Huang et al.; source to be confirmed, docs/AUDIT.md, open items). `N` is twice the count of the article, to represent both lungs. Orders 1 to 15; order 16 is the main pulmonary artery, added here. | Orders 1–15 transcribed from Huang W, Yen RT, McLaurine M, Bledsoe G. Morphometry of the human pulmonary vasculature. J Appl Physiol 1996;81:2123–2133 (tables 2 and 5; left lung of a 44-year-old man). Order 16: diameter 3.0 cm and length 9.05 cm from Singhal S, et al. Circ Res 1973;33:190–197 (lungs of a 32-year-old woman). |
| `huang1996_pulmonary_veins.tsv` | The same quantities for the 15 orders of the pulmonary venous tree. | Huang et al. 1996, as above (right lung of a 24-year-old man; `N` doubled). |
| `calibrated_ipf_params.json` | Parameters of the lung model for aged idiopathic pulmonary fibrosis used by every cohort; names are those of `src/lupnet/params.py`. Fields that are absent take the defaults of that file (for example `rf = False`). The cohort scripts set `law = "shared"`, `b = 0.925` and `G = 8` on top of it. | Calibrated in this work. |
| `virtual_ph_cohort.tsv` | Final visit of every simulated case of the calibrated and advanced cohorts (mPAP, FVC and DLCO in % of the case's own baseline, lesion). | Written by `src/fit_calculator.py` from `results/ph_cohorts/big2.tsv.gz` and `adv2.tsv.gz`. |
| `measurement_models.tsv` | Linear relation of four measurements with mPAP (intercept, slope, residual SD), used by the calculator. | Fitted in catheterised patients by `src/noninvasive_tool.py`; aggregate values of table S12 of the article. |
| `calculator_validation.tsv`, `calculator_validation_patients.tsv` | Scores of the calculator in held-out simulated cases and in 43 catheterised patients (aggregate values). | Written by `src/validate_calculator.py`, the second with `--clinical`. |

The transcribed morphometric tables keep the terms of their publishers; they are reproduced here as numerical data with attribution.
