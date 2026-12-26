# LuPNet
## Lung Perfusion Network model

### A physics-based model of the fibrotic lung and its pulmonary circulation

![Python](https://img.shields.io/badge/Python-3.9%2B%20%28locked%20versions%3A%203.11%2B%29-3776AB?logo=python&logoColor=white)
[![Tests](https://github.com/Danpc11/LuPNet/actions/workflows/tests.yml/badge.svg)](https://github.com/Danpc11/LuPNet/actions/workflows/tests.yml)
[![Calculator](https://img.shields.io/badge/Calculator-live-4285F4?logo=googlechrome&logoColor=white)](https://danpc11.github.io/LuPNet/)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23125038.svg)](https://doi.org/10.5281/zenodo.23125038)
[![License: PolyForm Noncommercial 1.0.0](https://img.shields.io/badge/license-PolyForm%20Noncommercial%201.0.0-lightgrey)](LICENSE)

---

## What this is

LuPNet treats the lung as two coupled networks, the alveolar units that exchange gas and the vascular tree that perfuses them, and follows idiopathic pulmonary fibrosis (IPF) as it removes units, stiffens tissue and remodels vessels. It asks one question about the pulmonary circulation: **why is pulmonary hypertension in IPF so loosely related to the extent of fibrosis?**

Four results answer it.

**1. One remodelling law sets the healthy pulmonary tree.** Every vessel remodels until the shear it senses, the mean plus the first harmonic of the pulse, equals a target that depends on its radius and length:

$$\tau^* = \tau_0\, r^{\,b-1}\,\ell^{\,(b-1)/2}, \qquad S=\bar\tau\,[1+w_1\,\varphi_1\,G(\alpha)]$$

The law is derived in [Vázquez-Victorio et al., bioRxiv 2026](https://doi.org/10.64898/2026.09.29.755319); the weight of the pulsatile term and the exponent of systemic arteries come from [InFlow](https://github.com/Danpc11/InFlow) (manuscript in revision).

Fitted to the human pulmonary arterial tree (Huang et al. 1996, 16 orders from 20 µm to 3 cm) with one free scale and exponent b = 0.90, the law predicts the diameters within 14%; applied to the venous tree without refitting, within 16% with a venous pulsatility φ₁ = 0.4 (27% and 32% with φ₁ = 0 and 0.8). In the lung model the scale is fixed on the main pulmonary artery and b = 0.925; the explicit arterial generations then match the measured ones within 6%, and, with the capillary and venular resistances of the reference calibration, the healthy mean pulmonary artery pressure is 14.8 mmHg with 1,024 units and default parameters (14.3 mmHg with the 256 units and calibrated parameters of the cohorts) (the law sets about half of the pressure drop; [THEORY.md](THEORY.md) §2.4).

**2. Fibrosis alone produces at most mild pulmonary hypertension, in advanced disease, and it amplifies the effect of a vascular lesion.** Without a lesion no case with FVC ≥ 50% exceeds 20 mmHg; 38 of 87 with lower FVC do, none reaches 25 mmHg, and none exceeds 20 without vascular ageing, which is an assumption (`src/ageing_sensitivity.py`). For the same severity, the pressure added by a lesion is about 10% higher for every 10 points of FVC lost, with and without ageing (`src/robustness_checks.py`). In in silico IPF cohorts, tissue loss alone keeps mPAP below about 19 mmHg in mild-to-moderate disease and ties it tightly to FVC (r = −0.92), unlike patients. Adding a lesion of the small arteries in 70% of the simulated cases, mostly mild, with an associated capillary loss, reproduces all seven targets of mild-to-moderate IPF inside their 95% intervals (200 simulated cases):

| | Model | 95% CI | Patients |
|---|---|---|---|
| mPAP < 20 mmHg | 54% | 45–63 | 51% |
| mPAP 20–25 | 27% | 19–35 | 30% |
| mPAP ≥ 25 | 19% | 12–26 | 19% |
| mPAP ≥ 35 | 5% | 2–10 | 4% |
| r(mPAP, DLCO) | −0.38 | −0.51 to −0.20 | ≈ −0.30 |
| r(mPAP, FVC) | −0.08 | −0.25 to 0.10 | ≈ 0 |
| DLCO, mPAP ≥ 25 / < 25 | 0.81 | 0.73–0.90 | 0.73 |

These seven numbers were fitted with five vasculopathy parameters. The DLCO ratio of 0.73 was published for a threshold of 21 mmHg; with it the simulated ratio is 0.84 (0.76–0.91). Not fitted: the transplant candidates of result 3.

**3. The lesion that matters reaches preserved lung.** Fibrosis thickens the vessels it surrounds, so the vasculopathy cannot be assumed independent of the fibrosis. LuPNet separates the possibilities by where the lesion sits (same fibrosis and same lesion draws in every cohort):

| Lesion | Benchmarks met | r(mPAP, FVC) | mPAP ≥ 25, FVC < 50% | mPAP > 40, FVC < 50% | mPAP ≥ 25, FVC ≥ 70% | mPAP ≥ 25, matched | mPAP > 40, matched |
|---|---|---|---|---|---|---|---|
| Diffuse (manuscript) | 7 of 7 | −0.08 | 48% | 8% | 23% | 33% | 5% |
| Mixed: diffuse at half severity plus spreading (0.5 A diffuse + 1.5 A × field weight) | 7 of 7 | −0.17 | 54% | 16% | 14% | 36% | 10% |
| Spreading from the scar into adjacent lung | 4 of 7 | −0.34 | 68% | 31% | 0% | 47% | 15% |
| Inside the scar only | 1 of 7 | −0.19 | 0% | 0% | 0% | 0% | 0% |
| Patients | | ≈ 0 | | | | 46% | 9% |

Matched: cases weighted to the FVC of 2,525 transplant candidates (49 ± 17% predicted; `src/transplant_candidates.py`, table S33), who were not used for fitting. No location reproduces both values. With the wedge pressures of the registry in place of the 8 mmHg of the model, the shares are 51% and 8% (diffuse) and 54% and 13% (mixed), so these data do not separate a diffuse lesion from one that is denser near the scar. In the matched cases FVC is 9 points lower with mPAP of 25–40 mmHg than below 25 mmHg, against 1 point in the candidates.

A lesion confined to the scar produces no mPAP ≥ 25 mmHg in 200 simulated cases (highest 23.9 mmHg; blood bypasses the scar). With the 2022 definition (mPAP > 20 mmHg) 51 of the 200 exceed the threshold, 41 of the 140 with the lesion and 10 of the 60 without it; against the same 200 cases simulated with the same fibrosis and no lesion (`src/paired_lesion.py`, table S29), the scar-only lesion adds a median of 0.19 mmHg (interquartile range 0.07 to 0.49; highest 2.24) and moves 13 of the 140 across 20 mmHg, all with FVC < 50%. Without any lesion no case reaches 25 mmHg (highest 22.5) and 38 of 200 exceed 20 mmHg, all with FVC < 50%; the diffuse lesion adds a median of 5.0 mmHg (2.0 to 9.1; highest 41.5), and every one of its 59 cases with mPAP ≥ 25 mmHg is below 25 without the lesion. A lesion that spreads from the scar produces PH that follows lung function and triples severe PH in advanced disease. With 50% or 100% of the capillaries of fibrotic units preserved instead of 25%, the scar-only lesion adds 0.20 and 0.25 mmHg in 20 cases (0.14 with 25%; `src/scar_capillaries.py`).

**4. The findings are preserved with the UIP and the fibrotic NSIP pattern, and at altitude.** With a subpleural, basal, honeycombing pattern (UIP) or a homogeneous one without honeycombing (NSIP), mPAP ≥ 25 mmHg in mild-to-moderate disease is 17% in both and the pressure of a given lesion differs by 1 mmHg or less. In advanced disease (FVC < 50%) it is less frequent: 40% with UIP and 32% with NSIP, against 48% with the calibrated pattern. At the barometric pressure of Mexico City (585 mmHg) pressures change by less than 1 mmHg; blood gases do change.

**Uncertainty of the lesion parameters.** The seven benchmarks constrain the three parameters of the lesion only loosely (`src/parameter_uncertainty.py`, tables S27–S28): the proportion of cases with a lesion is 0.57 to 0.94 (calibrated 0.70) and the median severity 0.73 to 2.26 (calibrated 1.5), with a correlation of −0.87 between them (fewer and more severe lesions fit as well as more and milder ones); the spread of the severity and the time constant of the lesion (1, 2 or 3 years: 33, 35 and 32% of the evidence) are not identified. With the parameters drawn from that distribution in every bootstrap resample, mPAP ≥ 25 mmHg in mild-to-moderate disease is 18.6% (95% interval 9.2 to 27.3; with fixed parameters 11.8 to 25.5), mPAP > 20 mmHg 46% (35 to 60), mPAP ≥ 25 mmHg with FVC < 50% 48% (37 to 59) and mPAP > 40 mmHg there 8% (2 to 16); the intervals are 1.0 to 1.6 times as wide and the seven benchmarks stay inside. What the cases without lesion show does not depend on these parameters. Not covered: the parameters of the fibrosis and the capillary cap; the ageing offset and the capillaries of the scar are tested apart (table S32, `data/scar_capillaries.tsv`).

The derivation, the model and all numbers are in **[THEORY.md](THEORY.md)**.

---

## Calculator

A browser-based research calculator is available at **https://danpc11.github.io/LuPNet/**. It runs locally in the browser and works on phones, tablets and desktops.

Enter FVC and DLCO (required) and, if available, pulmonary artery diameter, BNP, tricuspid S′, right ventricular mid-diameter, echocardiographic systolic pressure, the alveolar–arterial O₂ gradient and resting SpO₂. The calculator weights 5,036 simulated visits by how likely they are to produce the patient's data and returns

- the estimated mPAP with its 90% interval, against the mPAP expected from fibrosis alone,
- the probabilities of pulmonary hypertension (mPAP > 20 mmHg) and of relevant vasculopathy,
- the probability of the low-DLCO phenotype and the DLCO expected for that FVC (with realistic noise the phenotype is separable in only 8 of 20 replicates, table S21),

and places the patient on a map of the 260 simulated cases. It also reads a table of patients (`.csv`, `.tsv` or `.xlsx`), one row each. Column names are recognised with their usual variants in English and Spanish; the page shows which column was taken for each test, how many values are usable and which columns are not used, and lets the user correct the choice. The file is processed in the browser and is not sent anywhere.

| Column | Unit | Examples of names |
|---|---|---|
| FVC (required) | % predicted | `FVC (%)`, `FVC % pred`, `CVF (%)` |
| DLCO (required) | % predicted | `DLCO (%)`, `DLCO aj (%)`, `TLCO (%)` |
| Pulmonary artery diameter | mm | `PA_diam`, `mPAD`, `Diámetro AP (mm)` |
| BNP | pg/mL | `BNP` (not NT-proBNP) |
| Tricuspid S′ | cm/s | `S'`, `S wave`, `Onda S tricuspídea` |
| RV mid-diameter | cm | `RV_mid`, `VD diam medio` |
| Echocardiographic systolic pressure | mmHg | `sPAP`, `RVSP`, `PSAP` |
| A–a gradient, resting SpO₂ | mmHg, % | `A-a gradient`, `SpO2` |
| Measured mPAP (only to compare) | mmHg | `mPAP`, `PAPm` |

The area under the ROC curve for mPAP > 20 mmHg is 0.70 with FVC and DLCO and 0.85 with every input in held-out simulated cases, and 0.83 with FVC and DLCO and 0.91 with pulmonary artery diameter in 43 catheterised patients. In them mPAP is underestimated by 2 to 9 mmHg and the 90% interval contains the measured value in 53–70% (`src/validate_calculator.py`, `data/calculator_validation*.tsv`). These figures differ from those of the article (0.86 and 0.97), which come from `src/noninvasive_tool.py`: that estimate also uses the distribution of mPAP of the patients, their CT pattern and the discrepancy between model and patients. The calculator is a research tool and does not replace right heart catheterization.

---

## Non-invasive individual estimate

`src/noninvasive_tool.py` estimates mPAP and the probability of PH for one patient without right heart catheterisation. FVC and DLCO are required; echocardiographic systolic pressure, pulmonary artery diameter on CT, BNP, right ventricular fractional area change, right atrial area, tricuspid S' wave and mid diameter of the right ventricle are optional, in any combination. The simulated visits are the prior; catheterised patients are used only to fit how each measurement relates to pressure and to score the tool. In 43 catheterised patients with fibrosing interstitial lung disease (cross-validated), with PH defined as mPAP > 20 mmHg (2022 ESC/ERS), the area under the ROC curve is 0.86 with FVC and DLCO, 0.97 with the pulmonary artery diameter and 0.98 with the first five optional inputs; only 4 of the 43 have no PH, so these areas are imprecise (bootstrap interval of the second, 0.92 to 1.00) and the differences between sets of inputs cannot be told from chance (P = 0.25 to 1). Against pre-capillary PH (mPAP > 20 mmHg, wedge ≤ 15 mmHg, PVR > 2 WU; 35 of the 41 patients with both measurements) the areas are 0.91, 0.91 and 0.94. For mPAP ≥ 25 mmHg, kept as a severity class (31 of 43), they are 0.70, 0.82 and 0.86, where the pulmonary artery diameter adds 0.12 (95% CI 0.02 to 0.21). The estimate of mPAP has a mean error of 8.6 mmHg. Every set of inputs is scored on the same partitions of the patients (`TableS22_paired_comparison.tsv`). The 90% interval and the probabilities come from one distribution, the simulated visits spread by the discrepancy between the reference and catheterised patients (8.2 to 9.7 mmHg, estimated in the training folds; it holds what the model lacks and the error of the catheter measurement); the interval covers 85 to 91% of the held-out patients and is 35 to 42 mmHg wide, so the tool classifies and does not replace the measurement of the pressure. For every patient the report (table S24) also gives the estimate with two fixed sets of inputs: the minimum (FVC, DLCO and the pulmonary artery diameter, which a patient with a CT already has; area 0.97 for mPAP > 20 mmHg and 0.82 for ≥ 25 mmHg, mean error 8.9 mmHg) and the compact (plus BNP, tricuspid S' wave and mid diameter of the right ventricle; areas 0.96 and 0.84, mean error 8.2 mmHg, 1.7 mmHg less than with FVC and DLCO alone, 95% CI 0.1 to 3.5). The tool also returns the pressure of the aged lung, what the lost lung adds and what the lesion adds, from the surface mPAP = F(lung lost, lesion) of the simulations (R² 0.998). The clinical file is not part of the repository:

```bash
python src/noninvasive_tool.py --clinical patients.xlsx      # tables S22-S24
python src/lesion_location.py --clinical patients.xlsx       # tables S25-S26
```

It is a research tool, evaluated in one cohort. The model represents pre-capillary PH only: it has no left-heart disease, so a patient with a raised wedge pressure is outside what it can estimate (2 of the 29 patients with mPAP ≥ 25 mmHg). It does not use SpO₂ or blood gases.

## Quick start

```bash
conda env create -f environment.yml && conda activate lupnet      # or: pip install -r requirements.txt -r requirements-dev.txt
python -m pytest tests -q                       # fast checks
python src/pulmonary_shared_law.py              # the shared law against human arterial morphometry
python src/ph_cohort.py analyze --table data/virtual_ph_cohort.tsv --tag calibrated   # the shipped calibrated cohort
./run_all.sh                                    # every figure and table from the shipped simulations, about 6 minutes
```

```python
from lupnet import Params
from lupnet.lung import Lung
L = Lung(Params(law="shared", b=0.925))          # healthy lung, 1,024 units
print(L.base_state["vs"]["PPA"])                 # mean pulmonary artery pressure, mmHg
```

## Reproducing the manuscript

*LuPNet: a virtual lung model of pulmonary hypertension in interstitial lung disease* (in preparation). The cohorts used in the paper are included as `results/ph_cohorts/big2.tsv.gz` (calibrated, 200 cases), `adv2.tsv.gz` (advanced disease, 60) and `altF.tsv.gz` (vasculopathy linked to fibrosis, 100), together with the two cohorts without vasculopathy (`hom.tsv.gz`, 60 cases; `het.tsv.gz`, 38 cases with variable vascular responses), so figures and tables can be rebuilt without re-running the simulations. All cohorts use a 256-unit tree:

```bash
python src/make_figures_story.py      # Figure1-6 (add --clinical FILE for Figure5 and Figure6D-F; docs/FIGURES.md gives the number of each figure and table in the article)
python src/make_figures_erj.py        # figures 1-4 of manuscript v21 (V21_Figure1-4) and Table 1 -> results/figures/
python src/supplement_tables.py       # Supplementary tables S2, S4, S5 and the fibrosis-only cohorts -> results/figures/
python src/noninvasive.py             # V21_Figure5 and tables S13-S15 (echocardiography, blood gases, emulator)
python src/manuscript_numbers.py      # numbers quoted in the text and table S11
python src/validate_calculator.py     # calculator validation
python src/exercise_response.py analyze   # table S16 and V21_Figure6 (pressure-flow response of 70 cases; Figure6A-B)
python src/tree_size.py analyze           # table S6 (256 against 1,024 units, 12 cases)
python src/sensitivity.py --ref big2 --tags tau1.0 tau3.0 pv0.50 pv0.85 --labels 'T_les 1 y' 'T_les 3 y' '70% to 50%' '70% to 85%'   # table S17, figure S2
```

Tables keep the numbers of the full supplement of version 0.4.0; the article uses a shorter one, and docs/FIGURES.md gives the correspondence. Up to version 0.3.14 the repository used its own numbering; the correspondence is

| Content | Supplement and v0.4.0 | Up to v0.3.14 |
|---|---|---|
| Tree of 256 and 1,024 units | S6 | not in the repository |
| Variation of the healthy baseline | S8 | S6 |
| Wedge pressure | S9 | S8 |
| Low-DLCO phenotype without labels | S10 | S9 |
| PH by FVC range | S11 | S10 |
| Pressure categories with noise | S12 | S11 |
| Emulator | S15 | S13a |
| Pressure–flow response | S16 | not in the repository |
| Sensitivity to the lesion time constant and prevalence | S17 | S16 |
| Uncertainty and identifiability of the lesion parameters | S27–S28 | |
| Pressure added by the lesion, paired cases | S29 | |
| Comparison with transplant candidates | S33 | |
| Audit checks (pressure decomposition, aged lung, lesion saturation, phenotype under baseline spread) | S18–S21 | S17–S20 |
| Non-invasive tool (cross-validation, measurement models, individual report) | S22–S24 | S21–S23 |
| Location of the lesion | S25–S26 | S24–S25 |

The model has more options than the manuscript uses. The manuscript cohorts use the symmetric tree, the mirrored venous tree, the shared law, gravity, surfactant mechanics with the time-domain breath, the right ventricle and vessel ageing (`data/calibrated_ipf_params.json`). The septal venous tree, the anatomical tree, epithelial senescence (`epi_bio`), acute exacerbations (`ae`), traction, the per-vessel law and the unbounded lesion (`k_vasc`) run and converge but were not used for any published number.

Cohorts with the left atrial pressure of each case (5,640 cases, about 60 core-hours; resumable). The script also scores them against the published cohorts and writes `results/population_export.tar.gz`:

```bash
WHAT=population JOBS=96 bash scripts/cohorts_local.sh
```

To regenerate the manuscript cohorts from scratch (about 5 hours on one core, resumable):

```bash
python src/ph_cohort.py run --tag big2 --n 200 --seed 5000 --pseed 20000 --lo 0.25 --hi 0.85
python src/ph_cohort.py run --tag adv2 --n 60  --seed 6000 --pseed 30000 --lo 0.12 --hi 0.45
python src/ph_cohort.py run --tag altF --n 100 --seed 7000 --pseed 40000 --vmode fibrosis
python src/fibrosis_only_cohorts.py --arm hom --n 60
python src/fibrosis_only_cohorts.py --arm het --n 38
```

Each simulated case is an independent run of the model, not a real patient.

## Cohorts in `results/ph_cohorts/`

All cohorts use a 256-unit tree and, within a family, the same seeds, so a difference between two cohorts comes from the one setting that differs. `big2*`: 200 cases, visit at 25–85% of healthy tissue; `adv2*`: 60 cases, 12–45%; `altF*`: 100 cases.

| Cohort | What differs from the manuscript cohort | Extra arguments of `ph_cohort.py run` |
|---|---|---|
| `big2`, `adv2` | Manuscript: calibrated pattern, diffuse lesion, sea level | none |
| `altF` | Lesion severity scaled by the extent of fibrosis | `--vmode fibrosis` |
| `hom`, `het` | No vasculopathy; variable vascular responses | `fibrosis_only_cohorts.py` |
| `big2_uip`, `adv2_uip` | UIP pattern | `--pattern uip` |
| `big2_nsip`, `adv2_nsip` | Fibrotic NSIP pattern | `--pattern nsip` |
| `big2_cdmx`, `adv2_cdmx`, `altF_cdmx` | Barometric pressure of Mexico City | `--PB 585` |
| `big2_scar` | Lesion in fibrotic and honeycomb units only | `--where scar` |
| `big2_field`, `adv2_field` | Lesion in the scar and the healthy units next to it | `--where field --a_scale 5.8` |
| `big2_mix50`, `adv2_mix50` | Mixed lesion: 0.5 A in every unit plus 1.5 A × field weight | `--where mixed --mix 0.25 --a_scale 2.0` |
| `tau1.0`, `tau3.0` | Time constant of the lesion 1 and 3 years | `--tau 1.0`, `--tau 3.0` |
| `pv0.50`, `pv0.85` | Lesion in 50% and 85% of the cases | `--p_vasc 0.50`, `--p_vasc 0.85` |

Other cohorts of the article are not shipped; their final pressures are in `data/paired_lesion.tsv` (`WHAT=paired`), `data/scar_severity.tsv` (`LIMIT=60 WHAT=scar`) and `data/ageing_sensitivity.tsv` (`WHAT=ageing`).

`scripts/cohorts_local.sh` regenerates the last six families on the cores of one machine without a scheduler (`WHAT=patterns`, `advanced`, `altitude`, `location` or `sensitivity`; about 25 to 60 s of one core per case, resumable).

## Repository

| Path | Content |
|---|---|
| `src/lupnet/` | The model: parameters, lung network and vessels, breathing, septal mechanics, anatomical tree, simulation loop |
| `src/run_experiment.py` | One disease simulation from a parameter file |
| `src/pulmonary_shared_law.py`, `src/pulmonary_veins_shared_law.py` | Tests of the shared law against human morphometry |
| `src/ph_cohort.py` | In silico PH cohorts (run and analyse; `--vmode fibrosis` for the alternative mechanism) |
| `src/make_figures_erj.py`, `src/supplement_tables.py`, `src/make_supplement_figures.py` | Figures and tables of the manuscript and its supplement |
| `docs/AUDIT.md` | Reproducibility audit |
| `results/ph_cohorts/*.tsv.gz` | Simulated cohorts, one compressed file each (see "Cohorts") |
| `src/cohort_io.py` | Reads cohorts stored per case or packed per cohort |
| `src/manuscript_numbers.py` | Every number quoted in the text of the manuscript, and supplementary table S11 |
| `src/validate_calculator.py` | Validation of the calculator on held-out simulated cases |
| `src/noninvasive.py` | Emulator, identification of vasculopathy and PH with echocardiographic pressure and arterial blood gases, individual estimation (V21_Figure5, tables S13–S15) |
| `scripts/sensitivity_parallel.sh`, `scripts/sensitivity.slurm` | Generate the four sensitivity cohorts across several cores, or as a SLURM array, then build Table S17 and Figure S2 |
| `src/parameter_uncertainty.py` | Posterior of the lesion parameters given the seven benchmarks, by weighting the simulated cases, and intervals that include it (tables S27–S28) |
| `src/paired_lesion.py`, `data/paired_lesion.tsv` | Every case of the calibrated cohort against its pair without lesion (table S29); the cohort without lesion is generated with `WHAT=paired` and not shipped |
| `src/scar_severity.py`, `data/scar_severity.tsv` | Scar-only lesion with the severity factor of the spreading lesion, against its pair without lesion; the cohort is generated with `WHAT=scar` and not shipped |
| `src/schematics.py`, `src/graphical_abstract.py` | Drawings of the lung, the units and the arteriole used in the figures; graphical abstract |
| `src/extent_of_fibrosis.py` | Table S31: lung lost in simulated cases with and without PH |
| `src/population.py`, `data/published_cohorts.json`, `data/population_calibration.json` | Populations of patients from the simulated cases: left atrial pressure, FVC and DLCO that vary for reasons other than fibrosis, catheter error; fit to one trial and prediction of three cohorts |
| `src/transplant_candidates.py` | Table S33: simulated cases matched to the FVC of the transplant candidates |
| `src/scar_capillaries.py`, `data/scar_capillaries.tsv` | Scar-only lesion with more capillaries in fibrotic units; `--run` simulates the cases again |
| `src/table2_patients.py` | Table 2 of the article; needs the clinical file |
| `src/ageing_sensitivity.py` | Table S32: pressures without vascular ageing and with 0.5 and 1.5 times its effect |
| `src/sensing_sensitivity.py` | Pressures with mean shear only and with the exponent of systemic arteries, in 20 paired cases (`data/sensing_sensitivity.tsv`) |
| `src/robustness_checks.py` | Checks quoted in the article: amplification by fibrosis, patterns, interaction in the parts of the pressure, influence of each patient without PH |
| `src/make_figure_model.py` | Technical diagram of the model: network, elements of a unit and sequence of the calculation |
| `src/make_figure_uncertainty.py` | Figure of the paired cases and the uncertainty of the lesion parameters |
| `src/make_figure_estimate.py` | Figure of the individual estimate and table S30; needs the clinical file |
| `src/sensitivity.py` | Benchmarks recomputed across cohorts generated at other values of the lesion time constant and of the proportion of cases carrying a lesion (Table S17, Figure S2) |
| `src/noninvasive_tool.py` | Individual estimate of PH without catheterisation: prior from the simulated visits, measurement models from catheterised patients, cross-validation (tables S22–S24) |
| `src/exercise_response.py` | Pressure–flow response at imposed cardiac output (table S16, V21_Figure6); `results/figures/pressure_flow_cases.tsv` holds every case |
| `src/tree_size.py` | The same cases with 256 and 1,024 units (table S6); `results/figures/tree_size_cases.tsv` |
| `data/README.md`, `CITATION.cff` | Provenance of the morphometric tables and the parameter file; how to cite |
| `src/make_figures_story.py` | `Figure1`–`Figure6`, on one grid and one palette; legends in `docs/FIGURES.md`. Figure 5 and Figure 6D–F need `--clinical` |
| `src/cohort_manifest.py`, `data/cohorts_manifest.tsv` | Command, seeds, code version and md5 of every cohort; `--check` verifies them |
| `src/table_checksums.py`, `data/table_checksums.tsv`, `data/reference_tables/` | Record of the tables of `run_all.sh` in the locked environment; `--check` compares 25 exactly and five (S13–S15, S27, S28) within a tolerance |
| `src/verify_cohorts.py` | Simulates the cases again from the manifest and compares them with the stored cohorts (`data/cohorts_verification.tsv`) |
| `src/synthetic_clinical.py`, `data/synthetic_patients.tsv` | Synthetic file with the columns of the clinical file, to run and test the scripts that need one; its rows are not patients |
| `src/lesion_location.py` | Benchmarks by location of the lesion and PH by FVC band (tables S25–S26) |
| `scripts/cohorts_local.sh` | Pattern, altitude and lesion-location cohorts on the cores of one machine |
| `environment.yml` | Conda environment with the locked versions |
| `tests/` | Mathematical invariants of the model and a regression test of every number published in the manuscript |
| `src/audit_extra.py` | Checks of the 0.3.7 audit: where the healthy pressure drop comes from, the aged lung without fibrosis, lesion saturation at the visit, the low-DLCO phenotype under baseline spread (tables S18–S21) |
| `src/ph_stats.py` | The single statistics routine behind Table 1, the supplementary tables and `ph_cohort.py analyze` |
| `src/fibrosis_only_cohorts.py` | Cohorts without vasculopathy (fibrosis alone and variable vascular responses) |
| `src/fit_calculator.py`, `src/build_app.py`, `src/app_template.html`, `src/calculator_reader.js` | Calculator inputs, page and reader of uploaded tables (`node tests/reader_test.mjs`) |
| `data/calibrated_ipf_params.json` | Calibrated parameters of aged IPF |
| `data/huang1996_pulmonary_*.tsv` | Human pulmonary arterial and venous morphometry |
| `data/virtual_ph_cohort.tsv` | Final visit of every simulated case |
| `results/ph_calculator.json` | Coefficients used by the calculator |

## Data availability

The simulated cohorts, the code and every derived table are in this repository. The clinical data are not: tables S22–S24, Figure 5, Figure 6D–F and the patients row of table S26 need a clinical file passed with `--clinical` (columns in `noninvasive_tool.COLS`; `data/synthetic_patients.tsv` has the same layout with synthetic rows; what is computed from it goes to `results/synthetic/` and its figures carry a watermark). Tables S1 and S3 of the supplement are not produced by a script: S1 comes from the InFlow manuscript, in revision and S3 lists the parameters of `data/calibrated_ipf_params.json`. `TableS_fibrosis_only.tsv` holds the numbers of the cohorts without lesion quoted in the text.

Two sets of figures are produced. `Figure1`–`Figure6` (`make_figures_story.py`), `Figure_estimate`, `Figure_model` and `Figure_uncertainty` are those of the article (correspondence in `docs/FIGURES.md`). `V21_Figure1`–`V21_Figure6` are those of manuscript v21, kept because the regression test and the audit refer to them.

## Limitations

- The lesion is a resistance added to the arteriole, not a cellular mechanism; its parameters were chosen against the mild-to-moderate benchmarks. Advanced disease, the pressure–flow response and the patients are out of sample.
- Pre-capillary pulmonary hypertension only; alveolar ventilation is fixed, so blood gases are not used for the individual estimate.
- The arterial morphometry comes from the cast of the left lung of one man, doubled, and the venous from the right lung of another; the exponent b has no confidence interval. The pulsatility of the pulmonary artery is an effective value.
- The vessels of the calibrated lung are aged, by an offset without direct measurement: without fibrosis it sits at 16.5 mmHg, and without ageing no case with fibrosis alone exceeds 20 mmHg.
- The individual estimate was evaluated in one cohort, referred for suspected PH.

The full list is in [THEORY.md](THEORY.md), section 8.

## How to cite

Toscano-Marquez F, Cisneros J, Maldonado M, Saucedo-Pruneda AK, Buendía-Roldán I, Cervera A, Tovar H, Vázquez-Victorio G, Pardo A, Selman M, Pérez-Calixto D. *LuPNet: Lung Perfusion Network model of the fibrotic lung and its pulmonary circulation* (v0.5.0). Zenodo, 2026. https://doi.org/10.5281/zenodo.23125038

This DOI covers every version and resolves to the latest; the Zenodo page gives the DOI of each one.

## License

LuPNet is released under the [PolyForm Noncommercial License 1.0.0](https://polyformproject.org/licenses/noncommercial/1.0.0) (`LICENSE`): it may be used, modified and shared for noncommercial purposes, including academic research, teaching and personal use. **Commercial use requires a separate license from the authors**; contact Daniel Pérez-Calixto (dperez@inmegen.gob.mx). Transcribed morphometric tables keep the terms of their publishers. Versions up to 0.2.1 were released under the MIT License.
