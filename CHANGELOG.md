# Changelog

Table numbers are those of the online supplement.

## Unreleased

- Comparison with transplant candidates at matched FVC (`src/transplant_candidates.py`, table S33) in place of all cases with FVC < 50%: the data do not separate a diffuse from a mixed lesion. Figures 3D and 4C, tables S27 and the documentation follow.
- `src/scar_capillaries.py`, `data/scar_capillaries.tsv`: the scar-only lesion with 50% and 100% of the capillaries of fibrotic units.
- Figures 3E and 5C no longer compare simulated cases with the referred patients.
- `src/table2_patients.py`: Table 2 of the article.
- Left atrial pressure per case (`ph_cohort.py run --lap_mean --lap_sd`; 8 mmHg in every case before).
- `src/population.py`, `data/published_cohorts.json`, `data/population_calibration.json`: differences between patients that the first cohorts left out (left atrial pressure, FVC that reflects fibrosis only in part, DLCO, catheter error); fit to the trial of 488 patients and prediction of three other cohorts, with FVC/DLCO (tables S34 and S35).
- Healthy lung calibrated at one left atrial pressure (`--lap_cal 8`), not at that of each patient: mPAP rises 0.8 mmHg per mmHg of left atrial pressure, not 1.0.
- `--kappa 0.1`: the remodelling step no longer depends on its clipping (0.4 mmHg less in the first cohorts).
- The `population` cohorts have no ageing offset: the healthy lung already has the resistance of adults of 51 to 69 years (Kovacs 2012, 1.1 WU; 1.7 WU with the offset). `pop_aged` keeps it as a sensitivity analysis.
- The entry criterion of the trial (FVC of at least 50%) enters the calibration; the FVC that fibrosis does not explain has the same spread in every cohort.
- Lesions drawn from a wide design and weighted to the calibration afterwards; `population.py fit --boot` (table S36). UNOS 2005-2018 (8,991 patients with IPF) added as a prediction at mPAP > 20 mmHg.
- `converged` also requires the pressures and the hypoxic response to have settled.
- `WHAT=population scripts/cohorts_local.sh`: cohorts of the next version of the article, in `results/population`.

## 0.5.0 (2026-12)

- Pulmonary hypertension defined as mPAP > 20 mmHg (2022 ESC/ERS) in `make_figures_story.py` (`PH`); 25, 35 and 40 mmHg kept as severity classes. Figure 6B shows the mPAP/cardiac output slope against 3 mmHg per L/min.
- 3D lung (`geometry="anatomical"`): the terminal sub-tree starts at the flow of a unit (Q/N), not at the deepest leaf; neighbours are the 6 nearest units, made symmetric. The symmetric lung is unchanged.
- `ph_cohort.py run --geometry {symmetric,anatomical}`; `scripts/cohorts_local.sh` with `WHAT=3d`.
- `ph_cohort.py run --edv_max`: dilation ceiling of the right ventricle (180 mL in the manuscript cohorts; with 152 mL output falls above an mPAP of 40 mmHg, as in 47 catheterised patients). `scripts/cohorts_local.sh` with `WHAT=rv`. `LUPNET_COHORTS` sets the folder the cases are written to and read from.
- Severe-lesion cohorts for the reference of the individual estimate (`WHAT=severe`: `sev2`, `sev2_uip`, `sev2_nsip`; every case with a lesion, median severity 15); `noninvasive_tool.py --severe` adds them, with the severity prior only. In 43 patients the estimate does not improve with them.
- `cohort_manifest.py`: the cohorts that `scripts/cohorts_local.sh` generates and the repository does not ship (`LOCAL`) may sit in `results/ph_cohorts/`; the check and the test fail only on a changed or missing shipped cohort, or on one that no script generates.
- Third external review (docs/AUDIT.md, 36 to 38): lesion of `vmode="fibrosis"` follows the extent of fibrosis of the same step; `effective_lesion` is 0 at the baseline row; resuming a cohort stops on a case written with other parameters; the web calculator clears its outputs without valid FVC and DLCO, rejects values out of range and classifies PH before rounding; a BNP of 0 is a missing value; every simulated case has one vote in the reference; the 90% interval of the individual estimate includes the model-to-patient discrepancy. `WHAT=paired` generates `big2_nolesion`.
- Continuous integration runs on `ubuntu-24.04` (the `ubuntu-latest` image dropped Python 3.9) and adds Python 3.13.
- Fourth external review (docs/AUDIT.md, 39): `altF` and `altF_cdmx` generated again and verified; interval and probabilities of the individual estimate from one distribution; table S22 also scores pre-capillary PH (wedge pressure and resistance in the outcome); the figures of the web calculator are filled from `data/calculator_validation.tsv`; a cohort verified in full updates its own row of `data/cohorts_verification.tsv`.
- Fifth external review (docs/AUDIT.md, 40): `verify_cohorts.py` reports a missing value, a differing text column or another number of visits as a difference and simulates again a case whose stored result belongs to another cohort file; `noninvasive_tool.py` runs without wedge pressure or resistance, shares the partitions between input sets and writes `TableS22_paired_comparison.tsv`.
- `src/paired_lesion.py`, `data/paired_lesion.tsv` (table S29): every case of the calibrated cohort against its pair without lesion.
- `noninvasive_tool.py`: the outcome of the validation is mPAP > 20 mmHg (`PH_MMHG`; areas, prevalence prior, paired comparison, `pPH` of the `cv_*.tsv` files); mPAP ≥ 25 mmHg is kept as `AUC_25` and `pPH25`. Figure 6D–E labelled accordingly.
- `noninvasive_tool.py`: tricuspid S' wave and mid diameter of the right ventricle as inputs (`EXTRA`); table S24 gives two more estimates per patient, with the minimum set (FVC, DLCO, pulmonary artery diameter) and the compact set (plus BNP, S' wave, RV mid diameter); a set whose input is absent from the file is skipped. `data/synthetic_patients.tsv` regenerated with the two columns.
- `src/parameter_uncertainty.py` (tables S27–S28): posterior of the lesion parameters given the benchmarks and intervals that include it; both scripts in `run_all.sh`, the tables in the record.
- `src/scar_severity.py`, `data/scar_severity.tsv`: scar-only lesion with the severity factor of the spreading lesion (5.8), paired with the same cases without lesion; cohort `big2_scar_x5.8` with `WHAT=scar`.
- `src/make_figure_estimate.py`: figure of the individual estimate (correlation of each measurement, areas by set of inputs, estimate against measured pressure; table S30).
- `make_figures_story.py`: labels and legend of Figure 1 no longer overlap the drawing.
- `src/schematics.py`: anatomical drawings shared by Figures 1A, 2A, 3A, the figure of the estimate and `src/graphical_abstract.py`. The slope with flow is also Figure 2G; the map of the lesion is no longer in Figure 3.
- `src/extent_of_fibrosis.py` (table S31): lung lost in simulated cases with and without PH, by location of the lesion.
- `src/ageing_sensitivity.py` and `WHAT=ageing` (table S32, `data/ageing_sensitivity.tsv`): without vascular ageing no case without lesion exceeds 20 mmHg (0 of 87 with FVC < 50%; 38 with the reference value); the pressure added by the lesion does not change. `ph_cohort.py run` takes `--age_M` and `--age_sigma`.
- `src/make_figure_uncertainty.py`: supplementary figure of the paired cases and the lesion parameters.
- Figures: lower canvases, one typeface, no overlapping legends, p-values as in the text; the published correlation of mPAP with FVC in Figure 3C is 0.05 (it was drawn at 0). THEORY.md 4.2 gives the pressure surface of the pinned environment.
- README, THEORY.md 7.2 and docs/FIGURES.md follow the article: PH as mPAP > 20 mmHg in the validation of the individual estimate, results of fibrosis alone, patterns in advanced disease, place of every figure and table. Tables S31 and S32 are built by `run_all.sh` and checked.
- `src/make_figure_model.py`: technical diagram of the model.
- `src/robustness_checks.py`: amplification of the lesion by fibrosis with and without vascular ageing, paired differences between patterns, interaction in the parts of the pressure, and area under the curve without each patient without PH.
- Table S31: the rows of FVC 50-90% use the 200 cases, as table S25 (114 spreading cases, not 116).
- Systemic exponent updated from 0.675 to 0.74 (Figure 1B, 1D; THEORY.md). `src/sensing_sensitivity.py`, `data/sensing_sensitivity.tsv`: 20 paired cases with mean shear only and with the systemic exponent.
- Reference of the shear rule corrected: title and authors of the preprint 10.64898/2026.09.29.755319.
- README and THEORY.md: every proportion at 25 mmHg is labelled as such (PH is mPAP > 20 mmHg); mPAP ≥ 25 mmHg with FVC < 50% is 40% (UIP) and 32% (NSIP) in THEORY.md 5.2, as in the article; origin of the shear rule in the comments of the code.
- `src/robustness_checks.py`: correlation of mPAP with FVC in the same lungs without and with the diffuse lesion. docs/FIGURES.md: new order of the supplementary tables of the article.
- Morphometric tables checked against Huang et al. (1996) and Singhal et al. (1973): values unchanged; provenance completed in data/README.md, THEORY.md and docs/AUDIT.md.
- Web calculator: PH is mPAP > 20 mmHg; pulmonary artery diameter, BNP, tricuspid S′ and RV mid-diameter as inputs (`data/measurement_models.tsv`); the likelihood of FVC and DLCO includes the spread of the healthy baseline; upload of a table of patients (`.csv`, `.tsv`, `.xlsx`) with recognition and check of its columns (`src/calculator_reader.js`, `tests/reader_test.mjs`); `validate_calculator.py --clinical`.

## 0.4.0 (2026-11)

- `src/exercise_response.py`: pressure-flow response at imposed cardiac output (Figure 6, table S16); cases in `results/figures/pressure_flow_cases.tsv`.
- `src/tree_size.py`: 256 against 1,024 units (table S6); cases in `results/figures/tree_size_cases.tsv`.
- Sensitivity cohorts `tau1.0`, `tau3.0`, `pv0.50`, `pv0.85` (table S17, figure S2).
- `src/make_figures_story.py`: Figure1-Figure6 of the article on one grid and one palette; legends in `docs/FIGURES.md`. Figures of manuscript v21 saved as `V21_Figure1`-`V21_Figure6`.
- Figure 2g of v21 and its test measure the contributions from the healthy lung of the cohort (14.28 mmHg).
- `cohort_io.last_visit`, `usable`, `applied_severity`, `MANUSCRIPT`: one routine for the final visit, the usable visits, the effective lesion and the lesion priors; duplicated noise and benchmark code removed.
- `src/verify_cohorts.py`, `data/cohorts_verification.tsv`: every case of the 21 cohorts simulated again and identical.
- `verify_cohorts.py` writes `data/cohorts_verification.tsv` only for a complete run; partial runs go to `results/verify/summary.tsv`.
- `validate_calculator.py` reads the measurement errors from the calculator file.
- `src/table_checksums.py`, `data/table_checksums.tsv`, `data/reference_tables/`, checked in continuous integration: 21 tables exactly, the emulator tables S13-S15 within a tolerance.
- `ph_stats.SPREAD`, `cohort_io.DESIGN`; `ph_cohort.py` takes its defaults from `cohort_io`; `effective_lesion` used everywhere.
- Outputs of the synthetic clinical file in `results/synthetic/`, figures watermarked.
- Manifest: `written_with` from the cohort file, `reproduced_with` from the verification.
- Table S24 leaves the patient out of the measurement models and the prior.
- Web calculator: "no lesion" marker; text.
- `src/cohort_manifest.py`, `data/cohorts_manifest.tsv`; `requirements-lock.txt` as a full freeze.
- `src/synthetic_clinical.py`, `data/synthetic_patients.tsv`; the clinical loader reads Excel or delimited text.
- Continuous integration: `run_all.sh` on the locked environment with a check that derived files are unchanged; the clinical path on the synthetic file.
- Supplementary tables numbered as in the online supplement (correspondence in the README).
- Cohort files store their generating parameters, seeds and code version; `cohort_io.meta`, `lesion_tau`, `effective_lesion`.
- `cohort_io.cases` uses the packed cohort when the per-case files are incomplete.
- `scripts/cohorts_local.sh`: `WHAT=sensitivity`, `flow`, `tree`, `paper`.
- THEORY.md rewritten as one document: lesion and its location, pressure surface, benchmarks, sensitivity, pattern, altitude, pressure-flow, non-invasive estimate, limitations.
- `CITATION.cff`, `data/README.md`, `lupnet.__version__`, `openpyxl` in the requirements, Python 3.9 in the tests.
- Local virtual environment and logs removed from the repository; `.nojekyll`.

## 0.3.14 (2026-11)

- Cohorts `big2_scar`, `big2_field`, `big2_mix50`, `adv2_field`, `adv2_mix50`; `src/lesion_location.py` (tables S25-S26).
- `cohort_io.viable`, `final_visits`: last viable visit of a run; runs ending in a non-viable state counted as deaths.
- Visits record the lesion in place (`lesion_mean`, `lesion_healthy`); runs record `vasc_A_scaled`.

## 0.3.13 (2026-11)

- `ph_cohort.py run --where {diffuse,scar,field,mixed}`, `--mix`, `--a_scale`; `sim.lesion_weights`, `sim.apply_lesion`.

## 0.3.12 (2026-11)

- Cohorts `adv2_uip`, `adv2_nsip`.
- `noninvasive_tool.py --prior {severity,prevalence}`.

## 0.3.11 (2026-11)

- Cohorts `big2_uip`, `big2_nsip`, `big2_cdmx`, `adv2_cdmx`, `altF_cdmx`.
- `noninvasive_tool.py --reference {pattern,calibrated}`.
- Fix: `cohort_io.cases` reads only `tag_<digits>.tsv`.
- `ph_cohort.py analyze` handles cohorts without cases in the FVC 50-90% band.

## 0.3.10 (2026-11)

- `src/noninvasive_tool.py`: individual estimate of PH without catheterisation (tables S22-S24).
- Pressure surface mPAP = F(lung lost, lesion).

## 0.3.9 (2026-11)

- `ph_cohort.py run --pattern {calibrated,uip,nsip}`; parameter `sub_gain`, `sim.subpleural_factor`.
- `ph_cohort.py run --PB`; `scripts/cohorts_local.sh`.

## 0.3.8 (2026-11)

- Fix: Figure 2f computed the lesion clock without the years per model unit.
- Figure 2g shows the aged lung without fibrosis.
- `src/audit_extra.py` (tables S18-S21): pressure decomposition, aged baseline, lesion saturation, phenotype under baseline spread.
- `ph_cohort.py run --t_max`.
- `Params` fields altered by `Lung._baseline` and `sim.run` restored in `finally` blocks.
- THEORY.md, docs/AUDIT.md, README: product form of the unit diffusing capacity, free tau0 in the morphometric fits, fixed ventilation.

## 0.3.7 (2026-10)

- `ph_cohort.py run` takes `--i0` and `--i1`, so one cohort can be split across cores or cluster tasks. The draws depend only on `--n` and `--seed`, so a shard computes exactly the cases the whole run would have computed; a shard was checked to be identical, row by row, to the serial run of the same case.
- Each case is written atomically (`.tmp` then rename), so a task killed mid-write cannot leave a truncated file that the resume logic would accept as finished.
- `scripts/sensitivity_parallel.sh` runs the four sensitivity cohorts on every available core and then builds Table S16 and Figure S2; `scripts/sensitivity.slurm` does the same as a SLURM array. Both pin numpy to one thread per worker and are resumable.
- `sensitivity.py` reports a cohort with too few cases in the FVC 50-90% band instead of failing inside the statistics.
- The README citation gave v0.3.3 while the repository was at v0.3.4; it now gives the current version and the concept DOI.

## 0.3.6 (2026-10)

- `src/sensitivity.py`: the seven benchmarks recomputed across cohorts generated at other values of the lesion time constant (T_les) and of the proportion of cases that carry a lesion, with the generating commands in `run_all.sh`. Writes `TableS16_sensitivity.tsv` and `FigureS2`. Keeping the seeds fixed means a difference between rows comes from the parameter and not from a different draw of cases. The script reads cohorts and does not simulate; the four runs take about 5 h of one core.

## 0.3.5 (2026-10)

- Figure 2g: inside each FVC band the reference is now the cases of the same cohort that carry no lesion, instead of a fit to the fibrosis-only cohort. Those cases are the same fibrosis without vasculopathy, so the difference is what the lesion adds. The published values follow: fibrosis 3.5 to 2.1 mmHg, vasculopathy 6.1, 5.3 and 6.7 mmHg.
- `tests/test_manuscript_numbers.py`: the contributions of Figure 2g are now part of the regression test.
- The shear law is cited to its preprint (Pérez-Calixto et al., bioRxiv 2026, doi:10.64898/2026.09.29.755319; code at github.com/Danpc11/InFlow) in README, THEORY and `.zenodo.json`, instead of an unpublished manuscript.

## 0.3.4 (2026-10)

- `src/make_figures_erj.py`: Figure 2 gains panels f, g and h, the two clocks of fibrosis and vasculopathy. f) how far the lesion has run at each extent of fibrosis, along the trajectories of 14 simulated cases with an independent lesion and 14 with a lesion tied to fibrosis; g) what each process contributes to mPAP by FVC band, with the contribution of every case shown; h) mPAP against FVC in the alternative mechanism, with the pressure that fibrosis alone produces. The panel prints its own numbers so that the text can be checked against them.
- `mPAP_fibrosis_only()`: the pressure of the fibrosis-only cohort as a function of FVC, now the single baseline behind panels g and h.
- `tests/test_manuscript_numbers.py`: regression test of the published quantities (the seven calibration targets, the fibrosis-only and variable-response cohorts with their subset sizes, advanced disease out of sample, and the alternative mechanism). A change to the model that moves a number in the paper now fails the tests instead of passing unnoticed.
- `PANEL_UPPER` switches every panel letter to upper case for journals that require it.
- Tests run on Python 3.10 and 3.12; `requirements-dev.txt` and `requirements-lock.txt` added, the latter pinning the versions that produced the published numbers.
- `params.py`: comments on `vasc_tau` and `cap_frac` corrected; they described a time constant and a functional form the cohorts do not use.

## 0.3.3 (2026-10)

- Figure 5 and tables S13-S15 include resting SpO2; legends of Figure 5 placed below the panels; Figure 1a states the 70% prevalence of vasculopathy.
- `src/manuscript_numbers.py`: every number quoted in the text of the manuscript and supplementary table S10 (PH by FVC range), recomputed from the stored cohorts.
- `src/validate_calculator.py`: validation of the calculator on held-out simulated cases (the figures quoted in the calculator).
- README calculator section, THEORY and the audit aligned with the manuscript.

## 0.3.2 (2026-10)

- Calculator: resting SpO2 added as an optional input (with echocardiographic systolic pressure and the A-a gradient); responsive layout for phones, tablets and desktops; the pressure estimate is shown as a scale with its 90% interval and the pressure expected from fibrosis alone, and the probabilities as bars; the FVC-DLCO map is drawn as SVG at the size of the screen.

## 0.3.1 (2026-10)

- `src/noninvasive.py`: emulator of the simulator (gradient-boosted trees, ~4 µs per evaluation), identification of relevant vasculopathy and PH with echocardiographic systolic pressure and the alveolar-arterial O2 gradient, and individual Bayesian estimation of mPAP with 90% intervals (Figure 5, tables S13-S15).
- Calculator: FVC and DLCO required; echocardiographic systolic pressure and A-a gradient optional. Estimates weight 5,036 simulated visits by their likelihood given the patient's data and report the estimated mPAP with its 90% interval and the probabilities of PH and of relevant vasculopathy.

## 0.3.0 (2026-10)

- Honeycomb units keep 15% of normal compliance (`hc_C = 0.15`, previously 0.60), so FVC keeps falling as honeycombing extends; this removes an artificial FVC plateau near 42% and the overestimate of PH prevalence at low FVC.
- Vasculopathy prevalence recalibrated to 70% (`--p_vasc 0.7`); the other four vasculopathy parameters are unchanged. All seven mild-to-moderate targets are inside their 95% intervals; PH with FVC < 50% is 48% (transplant candidates 46%).
- All five cohorts re-simulated with the final parameters; figures, tables and the calculator rebuilt. Figure 3 covers FVC down to 20%.
- Supplementary table S10 is the prevalence of PH by FVC range.

## 0.2.3

- Mathematical invariants of the model as tests (`tests/test_invariants.py`): flow conservation, pressure identity, Wood-unit conversion, uniqueness of the shared-law radius, rest point and normalisation.
- Audit sensitivity analyses in `src/make_supplement_figures.py`: wedge pressure (table S8), low-DLCO phenotype without vasculopathy labels (S9), honeycomb compliance and the FVC plateau (S10), pressure categories with measurement noise (S11).
- `docs/AUDIT.md`: mathematical and methodological audit.

## 0.2.2 (2026-10)

- Fibrosis-only cohorts of the manuscript (`hom`, 60 cases; `het`, 38 cases) added to `results/ph_cohorts/` with `src/fibrosis_only_cohorts.py`, which regenerates them exactly.
- `src/ph_stats.py`: one statistics routine for Table 1, the supplementary tables and `ph_cohort.py analyze`, so identical quantities have identical intervals.
- Figure 4c reports the mean AUC over 1,000 realisations of measurement noise; Figure 2a y-axis renamed "Share (%)"; Figure 1a labels the sub-tree limit as a 10 µm radius.
- `pulmonary_shared_law.py` and `pulmonary_veins_shared_law.py` use the effective pulsatilities of the manuscript (φ₁ = 0.8 arteries, 0.4 veins).
- `run_all.sh` reproduces every figure and table from the shipped cohorts; `data/virtual_ph_cohort.tsv` keeps three decimals.
- THEORY.md numbers aligned with the manuscript; font fallback for systems without Liberation Sans.
- `src/make_supplement_figures.py`: figure S1 (FVC and DLCO along the trajectories and the window of the cross-sectional visit) and tables S6-S7 (inter-individual variation of the healthy baseline; lung function by stage).
- Figure 1: less empty space below the network schematic.
- `docs/AUDIT.md`: reproducibility audit (independent recomputation of every number in the manuscript).
- **License changed** from MIT to the PolyForm Noncommercial License 1.0.0: noncommercial use only; commercial use requires a separate license from the authors. Versions up to 0.2.1 remain under MIT.

## 0.2.1 (2026-10)

- Archival release for Zenodo; code, data and simulations are identical to 0.2.0.
- Manuscript status in the README updated to "in preparation".

## 0.2.0 (2026-10)

- Alternative vascular mechanism: `vasc_mode="fibrosis"` (lesion scaled by the extent of fibrosis), `--vmode` in `src/ph_cohort.py`.
- Figures and tables of the manuscript (`src/make_figures_erj.py`, `src/supplement_tables.py`), including the network schematic and the 2022 haemodynamic definitions.
- The simulations of the three cohorts used in the manuscript are included as `results/ph_cohorts/{big2,adv2,altF}.tsv.gz`; `src/cohort_io.py` reads cohorts stored per case or packed per cohort.
- Terminology: model output is described as "simulated cases" and "in silico cohorts"; "patients" is reserved for clinical data.

## 0.1.0 (2026-10)

- Lung network model (`src/lupnet`): parenchymal units with surfactant and collapse, gas exchange with Roughton–Forster
  membrane and capillary components, fibrosis progression with ageing, right-ventricular adaptation, exacerbations.
- Shared target law for the pulmonary vessels (`law="shared"`): one shear constant for every vessel, a target that depends on
  radius and segment length, exact Womersley sensing of the first harmonic. Validated against human arterial and venous
  morphometry (Huang et al. 1996).
- Structural vasculopathy independent of fibrosis (`vasc_A`, `vasc_tau`, `t_vasc0`, `cap_frac`) and virtual PH cohorts
  (`src/ph_cohort.py`).
- PH-IPF research calculator (`index.html`).
- Fix: the Womersley factor of the shared law was half its exact value; the effective pulsatilities (`phi1_a = 0.8`,
  `phi1_v = 0.4`) reproduce all published numbers exactly.
