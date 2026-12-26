# Reproducibility audit

Manuscript: *A vascular contribution to pulmonary hypertension in idiopathic pulmonary fibrosis* (in preparation; not part of this repository).
Code: this repository, version 0.4.0 (audit of 0.3.7 and of the additions up to 0.4.0; the numbers below are unchanged, except the pressure–flow response, finding 21).

## Method

1. The repository was cloned into a clean environment. The tests (16/16, including the regression test of the published numbers) and `run_all.sh` were run in full: arterial and venous morphometry, Figures 1–4 (Figure 2 including panels f–h), Table 1, supplementary tables, supplementary figure S1 and the analysis of the five cohorts.
2. An independent script, separate from the repository code, recomputed every number quoted in the manuscript from the stored simulations (`results/ph_cohorts/*.tsv.gz`).
3. Model physics and units were checked against the baseline values of individual simulated cases.

## Reproducibility

Every number in the manuscript is reproduced exactly from the stored simulations.

| Quantity | Manuscript | Recomputed |
|---|---|---|
| Calibrated cases / with FVC 50–90% | 200 / 113 | 200 / 113 |
| Realised prevalence of vasculopathy (calibrated / advanced / alternative) | 70% / – / 64% | 70% / 72% / 64% |
| mPAP < 20 mmHg | 54% (45–63) | 54.0% (45.1–62.8) |
| mPAP 20–25 mmHg | 27% (19–35) | 27.4% (19.5–35.4) |
| mPAP ≥ 25 mmHg | 19% (12–26) | 18.6% (11.5–25.7) |
| mPAP ≥ 35 mmHg | 5% (2–10) | 5.3% (1.8–9.7) |
| r(mPAP, DLCO) | −0.38 (−0.51 to −0.20) | −0.38 (−0.51 to −0.20) |
| r(mPAP, FVC) | −0.08 (−0.25 to 0.10) | −0.08 (−0.25 to 0.10) |
| DLCO ratio, PH / no PH | 0.81 (0.73–0.90) | 0.81 (0.73–0.90) |
| DLCO ratio at the 21 mmHg threshold | 0.84 (0.76–0.92) | 0.84 (0.76–0.92) |
| No vasculopathy: mPAP | 17.7 ± 0.6, max 19.2 | 17.7 ± 0.6, 19.2 |
| Vasculopathy: mPAP, % PH | 23.7 ± 5.8, 28% | 23.7 ± 5.8, 28% |
| PH with FVC < 50%, pooled (n = 147) | 48% (39–56) | 48% (39–56) |
| Severe PH (mPAP > 40 mmHg), pooled | 8% (4–13) | 8% (4–13) |
| FVC with / without PH, FVC < 50% | 35.7 / 39.1% | 35.7 / 39.1% |
| 2022 precapillary PH, mild-to-moderate | 46% (37–55) | 46% (37–55) |
| 2022 precapillary PH without vasculopathy | none | 0/39 |
| PVR > 5 WU | 7% (3–12), only with vasculopathy | 7%; 8 with / 0 without |
| ΔBIC, low-DLCO phenotype | 78.8 | 78.8 |
| Low-DLCO component | 50; all with vasculopathy; 84% PH | same |
| Sensitivity / specificity for PH | 71% / 94% | 71% (42/59) / 94% |
| Mean AUC (FVC/DLCO, DLCO, FVC) | 0.75 / 0.74 / 0.65 | 0.745 / 0.738 / 0.654 |
| Fibrosis alone | 17.6 ± 0.5; r −0.92 and −0.92 | same |
| Variable vascular responses | SD 0.8, max 20.3; Spearman 0.47 and −0.15 | same |
| Alternative mechanism | PH 4% (0–10); r(FVC) −0.27 (−0.50 to −0.02) | same |
| Tree size (1,024 − 256 units), mPAP | −0.08 ± 0.41 mmHg | same |
| Morphometry, arterial / venous error factor | 1.14 / 1.16 | 1.135 / 1.156 |
| Healthy mPAP | 14.8 mmHg | 14.78 |

## Non-invasive markers (figure 5 of manuscript v21)

| Quantity | Manuscript | Recomputed |
|---|---|---|
| AUC, relevant vasculopathy: FVC + DLCO / + SpO2 / + PaO2 / + A–a / + echo / + echo and A–a | 0.69 / 0.72 / 0.74 / 0.77 / 0.84 / 0.85 | 0.687 / 0.721 / 0.738 / 0.768 / 0.837 / 0.853 |
| AUC, PH (same order) | 0.78 / 0.84 / 0.87 / 0.87 / 0.92 / 0.94 | 0.776 / 0.836 / 0.869 / 0.874 / 0.917 / 0.937 |
| Partial r(PaO2, lesion severity given FVC and DLCO) | −0.38 | −0.38 |
| Individual mPAP error: FVC + DLCO / + A–a / + echo | 4.2 / 3.0 / 2.2 mmHg | 4.21 / 3.03 / 2.21 |
| Coverage of the 90% intervals | 89–92% | 89–92% |
| PH by FVC range, 34–66% (table S11) | 31% (25–38) | 31% (25–38) |

All figures and tables of manuscript v21 (figures 1–5, S1; Table 1; tables S2, S4–S12, S13–S15) regenerated from a clean clone are value-identical to those in the manuscript (Figure 2f and 2g differ visually since 0.3.8, findings 9 and 10 below); `src/manuscript_numbers.py` recomputes every other number quoted in the text.

## Model checks

- **Physiological baseline:** FVC 3.8 L, cardiac output 5 L/min, mPAP 14.3 mmHg, PVR 1.26 WU, PaO₂ 97.5 mmHg, SaO₂ 97%.
- **PVR units:** (mPAP − left atrial pressure) / cardiac output, in Wood units; (14.3 − 8) / 5 = 1.26.
- **Womersley factor:** 1 for α → 0 and 2.78 at α = 10, guarded by a test (it was half its exact value before version 0.1.0).
- **Remodelling law:** the healthy tree is a rest point of the rule (residual 3×10⁻⁶).
- **Determinism:** every cohort is reproduced case by case from its seeds (checked to four decimals).
- **Statistics:** one routine (`src/ph_stats.py`) produces Table 1, the supplementary tables and `ph_cohort.py analyze`; percentile bootstrap over simulated cases; correlations averaged over 1,000 realisations of measurement noise.

## Assumptions examined

**Range of lung function.** Each simulated case starts from a healthy lung (FVC and DLCO at 100% of its own baseline). The single cross-sectional visit is drawn between 25% and 85% of healthy tissue remaining, so the cohorts describe established disease: FVC 42–80% and DLCO 11–65% at the visit, whereas earlier points of the same trajectories reach values close to 100% (supplementary figure S1, table S7). DLCO falls faster than FVC, as in IPF.

**Baseline in % predicted.** Expressing lung function relative to each case's own baseline ignores the normal spread of predicted values between individuals. Adding that spread (SD 13% for FVC and 15% for DLCO, correlation 0.5; 20 replicates) widens lung function to clinical ranges and leaves all seven calibration targets within the intervals of Table 1 (supplementary table S8).

**Altitude.** The model assumes sea-level conditions (baseline PaO₂ 97.5 mmHg).

## Open items

- Confirm references 20 (conference abstract) and 11, and the DLCO AUC of Joseph et al. against the full text.
- Closed: the diameter (30.00 mm) and the length (90.5 mm) of the main pulmonary artery are those of Singhal et al. (1973), and orders 1–15 agree with tables 2 and 5 of Huang et al. (1996), all values checked against the articles.
- The apparent viscosities by order (2.5 to 4.0 cP) are not in Huang et al. (1996); their source is to be confirmed. With 3.5 cP in every order the best exponent is the same (0.90) and the diameter error is 1.18 instead of 1.14 (mean shear only: 0.80 and 1.17).

## Mathematical and methodological audit

### Invariants (now automated in `tests/test_invariants.py`)

| Check | Result |
|---|---|
| Flow conservation: unit flows add up to cardiac output; every bifurcation conserves flow | Pass (relative error < 1e-9) |
| mPAP = LAP + Q × equivalent resistance; PVR = (mPAP − LAP) / Q in Wood units | Pass |
| Poiseuille resistance and unit conversion to Wood units | Pass |
| Shared law: the mismatch between sensed shear and target decreases monotonically with radius, so the radius is unique | Pass |
| Healthy tree is a rest point of the remodelling rule; DLCO normalised to 1 at baseline | Pass |
| Womersley factor: 1 for α → 0, 2.78 at α = 10 | Pass (`tests/test_lupnet.py`) |

### Findings and their impact

1. **FVC plateau in advanced disease (resolved in 0.3.0).** FVC is computed from summed unit compliance. With honeycomb units at 60% of normal compliance, FVC could not fall much below 40% and PH prevalence at FVC < 50% was overestimated. Version 0.3.0 sets honeycomb compliance to that of fibrotic units (15%) and recalibrates the vasculopathy prevalence (70%); FVC now reaches 24% and PH prevalence at FVC < 50% is 48% (transplant candidates 46%).
2. **Phenotype definition used the vasculopathy labels (methodological).** The expected DLCO was fitted to cases without vasculopathy, information not available in patients. Fitting it to all cases (ordinary or trimmed least squares) keeps the mixture bimodal (ΔBIC 78–79) with sensitivity 70–73% and specificity 94% for PH (table S10). **Resolved:** the phenotype can be identified from FVC and DLCO alone.
3. **Fixed left atrial pressure (8 mmHg).** Varying wedge pressure leaves PH ≥ 25 mmHg, the correlations and the DLCO ratio essentially unchanged, but a 1 mmHg shift moves many cases across 20 mmHg, because one third of cases lie between 18 and 20 mmHg (table S9). Relevant for the 2022 definition.
4. **Measurement noise applied to correlations but not to pressure categories (methodological inconsistency).** Adding noise to mPAP moves the categories slightly closer to the benchmarks (table S12); conclusions unchanged.
5. **Diffusing capacity.** The cohorts use the product of membrane conductance and capillary volume (`rf = False`); the Roughton–Forster series form exists in the code (`rf = True`) but was not used. Capillary loss from the lesion (`cap_frac`) therefore enters DLCO linearly. θ does not depend on haemoglobin or inspired oxygen; altitude or anaemia would require θ(PO₂, Hb). (Corrected in 0.3.8: earlier versions of this audit described the cohorts as Roughton–Forster.)
6. **Vital capacity as summed compliance.** A linear simplification of the pressure–volume curve; it reproduces relative FVC decline but not absolute volumes in severe restriction.
7. **Calibration and validation.** The five vasculopathy parameters were chosen against the mild-to-moderate targets; bootstrap intervals reflect sampling of simulated cases, not parameter uncertainty.
8. **Morphometry.** Flow per order assumes equal division among elements (Q/N); supernumerary branches and the single-lung source are not represented. The morphometric fits use a free τ₀ (least squares over 16 orders, viscosity per order); the lung model fixes τ₀ on the main pulmonary artery with μ = 3.5 mPa s.

### Findings of the 0.3.7 audit (v0.3.8; `src/audit_extra.py`, tables S18–S21, `tests/test_audit_extra.py`)

9. **Figure 2f used the wrong clock (bug, fixed).** The lesion severity along the trajectories was computed from `t × ypu`, which omits the 6.71 years per model unit; the curves ran 6.7 times too slowly. The stored `years` column is now used. No number quoted in the text changes; the panel does: the independent lesion is within a few percent of its final value before 20% of the lung is scarred.
10. **Ageing inside the "fibrosis" contribution.** The calibrated parameters age the vessels after the healthy baseline (`age_M = 0.3`). The healthy lung of the cohorts (256 units, calibrated parameters) is at 14.28 mmHg and the aged lung with no fibrosis at 16.54 (table S19): ageing adds 2.26 mmHg. Figure 2g of manuscript v21 measured the contributions from 14.8 mmHg, the lung of 1,024 units with default parameters (3.5, 2.7, 2.2 mmHg). From the healthy lung of the cohort, fibrosis plus ageing add 4.0, 3.2 and 2.7 mmHg by FVC band, and fibrosis alone 1.8, 1.0 and 0.4 mmHg. The script and the regression test use the first visit of each case as reference since 0.4.0.
11. **Lesion saturated at the visit.** With τ = 2 years and t₀ ~ U(0, 10), the lesion is at its final severity in nearly all cases at the visit (table S20), so τ and t₀ are not identified by the cohorts; the sensitivity rows for τ (table S17) move little for this reason.
12. **Phenotype fragile to baseline spread.** The low-DLCO phenotype (ΔBIC 78.8, sensitivity 71%) depends on the model's DLCO–FVC correlation of 0.97. Under the baseline spread of table S8 plus measurement noise, ΔBIC has a median of 7, a second component is preferred in 40% of replicates, and sensitivity is 34% (table S21).
13. **Healthy pressure as output.** 47% of the healthy pressure drop is set by the law; the capillary and venular shares (3.5 of 6.6 mmHg) come from `dP0 × split` (table S18).
14. **Fixed ventilation.** VA = 4.2 L/min in every state; 49 of 200 calibrated cases have PaCO₂ > 45 mmHg at the visit. Relevant for PaO₂ and the A–a gradient of Figure 5.
15. **Runs ending before the drawn stage.** 7 of 60 cases of the advanced cohort reach `t_max = 3.0` before the drawn fraction of healthy tissue; `ph_cohort.py run` now reports such cases and takes `--t_max`.
16. **Shared `Params` object.** `Lung._baseline` and the exacerbation branch of `sim.run` alter fields of the `Params` instance and restore them; both restores are now in `finally` blocks.
17. **Tag prefixes (bug, fixed in 0.3.11).** `cohort_io.cases("big2")` matched `big2_*.tsv` and would have read the per-case files of `big2_uip` or `big2_cdmx` as the manuscript cohort. It now reads only `tag_<digits>.tsv`; guarded by `tests/test_cohort_io.py`.
18. **Non-viable visits (0.3.14).** Five runs of the field cohorts end with the oxygen demand not met (SaO₂ down to 0.27). `cohort_io.viable` and `final_visits` use the last viable visit and count the run as a death; the manuscript cohorts have none, so their numbers are unchanged.
19. **Severity as applied (0.3.14).** `vasc_A` is the drawn severity; with `--a_scale` the applied one is `vasc_A_scaled`, and each visit now records the lesion in place (`lesion_mean`, `lesion_healthy`). The tool uses the applied severity.
20. **Two-threshold rule of the tool.** With probabilities ≥ 0.7 and < 0.3 the tool classifies about two thirds of the 43 patients with about 90% correct, but the counts move between cross-validation partitions and references (25 of 27, 26 of 30). The rule is not stable at this sample size and is not proposed for use.
21. **Pressure–flow response reported at the wrong output (error in the analysis of manuscript v21, corrected in 0.4.0).** Figure 6 and table S16 were described as a cardiac output of 10 L/min. The numbers of v21 (mPAP 21.3 against 18.1 mmHg without lesion, slope 0.63 mmHg per L/min) are reproduced only when 10 L/min are demanded of the resting right ventricle, which delivers about 7.3 L/min; the slope had been divided by 5 L/min. With the flow imposed (table S16), mPAP at 10 L/min is 24.8 mmHg (23.9–26.6) without lesion and 32.2 (29.4–38.4) with lesion, and the slope 1.33 (1.28–1.44) and 1.96 (1.72–2.53) mmHg per L/min. `src/exercise_response.py` imposes the flow, records 7.5 and 10 L/min, and keeps the earlier quantities (`mPAP_rv`, `Q_rv`) so that the difference can be traced. The sentences of the manuscript on the proportion of cases unmasked by flow and on the low absolute slope have to be rewritten from the new table.
22. **Results of the manuscript without code (closed in 0.4.0).** Figure 6, table S16 and table S6 (256 against 1,024 units) had no script in the repository; the supplement cited `src/exercise_response.py` and `results/figures/pressure_flow_cases.tsv`, which were not versioned. Both are now scripts with archived per-case results.
23. **Table numbers (closed in 0.4.0).** The repository numbered the supplementary tables on its own; they now carry the numbers of the supplement (correspondence in the README).
24. **Provenance of the cohorts (closed in 0.4.0).** Cohort files did not record how they were generated, and the lesion time constant was written by hand in five scripts. `ph_cohort.py run` now stores tau, cap, p_vasc, the lesion distribution, seeds and the code version in every file, and readers take the time constant from the file (`cohort_io.lesion_tau`; 2.0 for cohorts written before 0.4.0).
25. **Partial re-runs (closed in 0.4.0).** A single per-case file next to a packed cohort made `cohort_io.cases` read that one case as the whole cohort. It now uses the packed cohort unless the per-case files are at least as many, and warns.
26. **Web calculator.** `index.html` is the calculator of v0.3.2 (FVC, DLCO, echocardiographic pressure, A–a gradient, SpO₂; simulated visits as reference, validated on simulated cases only). It does not include the measurement models fitted on patients nor the pulmonary artery diameter, and its blood-gas inputs depend on the fixed ventilation of finding 14. The page states that it is a research tool; it has not been replaced. Later changed: PH at mPAP > 20 mmHg, spread of the healthy baseline, and the measurement models with pulmonary artery diameter are included.
27. **One routine for each quantity (0.4.0).** The final visit (`cohort_io.last_visit`, the last viable one), the effective lesion (`applied_severity`, `effective_lesion`, with `a_scale` and the time constant of the file), the usable visits (`usable`: viable and converged), the lesion priors (`cohort_io.MANUSCRIPT`) and the measurement noise and benchmarks (`ph_stats`) are defined once and used by every script; the duplicates were removed. Every table is identical before and after.
28. **Figure numbers.** `Figure1`–`Figure6` are the figures of the article (`make_figures_story.py`, `docs/FIGURES.md`); the figures of manuscript v21 are saved as `V21_Figure1`–`V21_Figure6`. "Figure 2f" and "figure 2g" in this audit are those of v21.
29. **Mixed lesion.** `mix50` is 0.5 A in every unit plus 1.5 A × field weight (`--mix 0.25 --a_scale 2.0`): the diffuse part has half the drawn severity; the field part is scaled so that PH in mild-to-moderate disease matches the diffuse cohort. It is named "mixed", not "half and half".
30. **Provenance.** `data/cohorts_manifest.tsv` records the command, seeds, code version and md5 of the 21 cohorts (`cohort_manifest.py --check`); `requirements-lock.txt` is the full environment.
31. **`lung.py` read in full.** Units, flow conservation, pressures, the sheet, gas exchange, the right ventricle and the remodelling rule are consistent. In the cohort configuration (gravity) `_calibrate_west` rescales the terminal arteriole, the sheet and the venule by one factor to the reference pressure drop: the terminal resistance is 0.94 of the value of the shared law, and the healthy pressure of the cohorts (14.28 mmHg) is calibrated, not predicted; the prediction of the law is that of the lung without gravity (14.6–14.8 mmHg). Minor: the solver of the vessels returns without warning if it does not converge (the visit is then marked not converged); the breath cycle runs two fixed iterations; end-systolic pressure is taken as mPAP.
32. **Re-simulation.** `src/verify_cohorts.py` simulates the cases again from the commands of the manifest and compares every numeric column of every visit with the stored cohorts. Nine cases of nine cohorts, including those written with 0.3.4, are identical to 4e-16; `data/cohorts_verification.tsv` holds the result of the full run.
33. **Individual report.** Table S24 fitted the measurement models and the prior on all patients, the patient included; it now leaves the patient out.
34. **Web calculator.** The logic matches `validate_calculator.py`. Its "fibrosis alone" marker is the pressure of the simulated cases without lesion, which includes ageing, and is now labelled "no lesion"; the phrase on the course of the lesion was removed. It uses the simulated reference only: measurement errors of 5 points and 8 mmHg, no baseline spread, no population prior, and blood-gas inputs that depend on the fixed ventilation. Later changed: PH at mPAP > 20 mmHg, spread of the healthy baseline, and the measurement models with pulmonary artery diameter are included.
35. **Second external review (0.4.0).** Measurement noise, baseline spread, lesion priors and cohort designs have one source each (`ph_stats.SD_MPAP`, `SD_PFT`, `SPREAD`; `cohort_io.MANUSCRIPT`, `DESIGN`), read by `ph_cohort.py`, which generates the cohorts, and by every other script; the effective lesion is computed only by `cohort_io.effective_lesion`. `data/table_checksums.tsv` records the checksum of the 24 tables that `run_all.sh` writes in the locked environment, and continuous integration checks them. The manifest gives the code version only where the cohort file records it and, for every cohort, the version with which all its cases were simulated again and found identical. Outputs obtained from the synthetic clinical file go to `results/synthetic/` and its figures carry a watermark. Tables S13–S15 use a gradient-boosted emulator whose sums depend on the processor, the number of threads and the scikit-learn version: in continuous integration their checksums matched in three runs and differed in one, on the same code. They are compared number by number against `data/reference_tables/` with a tolerance (0.02, or 3%); the other 21 tables are compared exactly. The recorded values are those of the locked environment.
36. **Third external review (after 0.4.0).** Confirmed and corrected: (a) with `vmode="fibrosis"` the lesion followed the extent of fibrosis of the previous step; in 8 cases simulated again the last-visit mPAP changes by +0.16 mmHg on average (largest 0.47). `altF` and `altF_cdmx` were generated with the lag and must be generated again before their record of re-simulation holds for this code. (b) `effective_lesion` gave the baseline row of a run the lesion of year 0, although the baseline is simulated before any lesion is applied (183 of 260 cases of `big2` and `adv2`, 99 of them labelled relevant); it is now 0. Only the emulator of `noninvasive.py` used those rows: table S15 changes by 0.001 in R2. (c) `ph_cohort.py run` kept any existing case file when resuming; it now stops if the file was written with other parameters, and `scripts/cohorts_local.sh` packs nothing in that case. (d) Web calculator: outputs are cleared when FVC or DLCO are missing or out of range, and an optional value out of range is not used and is marked. (e) The calculator classified PH on mPAP rounded to 0.1 mmHg (13 of 5,036 reference visits changed class); the class is now stored before rounding. (f) A BNP of 0 gave NaN coefficients in the measurement model; it is now a missing value.
37. **Threshold of each statement.** "A lesion confined to the scar produces no PH" holds for mPAP ≥ 25 mmHg (0 of 200; highest 23.9). For mPAP > 20 mmHg, 51 of 200 exceed it (41 of 140 with the lesion, 10 of 60 without). In 26 cases simulated again with the same fibrosis and no lesion (`WHAT=paired`), the scar-only lesion adds a median of 0.14 mmHg (0.02 to 2.24) and moves one case across 20 mmHg. THEORY.md and the README tables still use 25 mmHg and say so; the figures of the article use 20 mmHg.
38. **Individual estimate.** Every simulated case now has one vote in the reference (a case contributed 1 to 25 visits; 120 of 260 fewer than 25). The 90% interval of the reference alone covered 73 to 78% of the patients; the interval now adds the discrepancy between the reference and patients, estimated in the training folds (8.5 to 9.6 mmHg), and covers 84 to 93% (5 repeats). Cross-validation was already by patient, with the same folds for LuPNet and the logistic regression. Uncertainty of the lesion parameters and their identifiability: item 40.
39. **Fourth external review.** (a) `altF` and `altF_cdmx` were generated again with the corrected lesion timing (200 cases) and simulated once more against the new files; the mechanism still misses the same two benchmarks (mPAP ≥ 25 and r with FVC). (b) The 90% interval of the individual estimate had been widened by the model-to-patient discrepancy while the probability of PH still came from the reference alone; both now come from the same distribution, and the reference-only values are kept beside them (`pPH_ref`, `lo_ref`, `hi_ref`). The discrepancy holds what the model lacks and the error of the catheter measurement; the two are not separated. Areas under the ROC curve do not change (0.70, 0.82, 0.86). (c) The tool was scored against mPAP ≥ 25 mmHg alone; table S22 now also scores it against pre-capillary PH defined with wedge pressure and resistance (41 patients with both: AUC 0.79 to 0.91 for mPAP ≥ 25, wedge ≤ 15, PVR > 3; 0.91 to 0.95 for mPAP > 20, wedge ≤ 15, PVR > 2, with 6 patients without it). (d) The figures quoted in the web calculator were typed by hand and had drifted by 0.01 and 0.1 mmHg; `build_app.py` now fills them from `data/calculator_validation.tsv`, written by `validate_calculator.py`. (e) `verify_cohorts.py`: a cohort simulated again in full replaces its own row of the record; a result obtained against another version of the cohort file is ignored.
40. **Fifth external review, paired cases and parameter uncertainty.** (a) `verify_cohorts.py` compared with `nanmax` and took a missing value for a match; it now reports a value missing on one side, an unshared infinity, a text column that differs or another number of visits as different, and a stored result is kept only if it carries the checksum of the cohort file it is compared with (otherwise the case is simulated again). (b) `noninvasive_tool.py` failed without the wedge-pressure or resistance column; the pre-capillary scores are then empty. (c) Each set of inputs drew its own partitions, so two identical configurations scored differently; all sets now share the partitions of each repeat, identical configurations give identical scores, and `TableS22_paired_comparison.tsv` gives the paired difference of every set against FVC + DLCO with a bootstrap interval. With shared partitions the areas are 0.70, 0.82 and 0.86 and the error 8.6 mmHg, as before; the pulmonary artery diameter adds 0.12 (0.02 to 0.21) and every input 0.16 (0.03 to 0.29); echocardiographic pressure, BNP and RV FAC alone are not distinguishable from FVC + DLCO. (d) Paired cases: the calibrated cohort was simulated without lesion (`big2_nolesion`, 200 cases, same seeds; `data/paired_lesion.tsv`, table S29). Without lesion no case reaches 25 mmHg (highest 22.5) and 38 exceed 20 mmHg, all with FVC < 50%. The scar-only lesion adds a median of 0.19 mmHg (highest 2.24) and moves 13 of 140 across 20 mmHg; the diffuse lesion adds a median of 5.1 mmHg and accounts for all 59 cases with mPAP ≥ 25 mmHg. The 60 cases drawn without lesion are identical in the five cohorts. Two cases of the spreading lesion end earlier than their pair and are compared at that visit. (e) Parameter uncertainty and identifiability (`parameter_uncertainty.py`, tables S27–S28): the cases are weighted by the ratio of the densities of their lesion draw, which gives the cohort of any proportion, median and spread of the lesion without new simulations; against the cohorts simulated with a proportion of 0.50 and 0.85 the weighted benchmarks differ by 5.7 points at most, inside their sampling interval. Posterior given the seven benchmarks (flat prior, Gaussian errors of the cohort and of a clinical series of 488): proportion 0.57 to 0.94, median severity 0.73 to 2.26, spread not identified (92% of its prior range), correlation proportion–severity −0.87; 16% of the prior volume has the seven benchmarks inside; the time constants of 1, 2 and 3 years have 33, 35 and 32% of the evidence. Intervals with the parameters drawn in every resample are 1.0 to 1.6 times as wide and every benchmark stays inside. Not covered: parameters of the fibrosis, ageing offset and capillary cap, which need new cohorts.
41. **Sixth review, manuscript.** (a) Transplant candidates were compared with cases with FVC < 50% (mean 38%), while their mean FVC is 49%; matched, the diffuse lesion gives 33% and 5% against 46% and 9% (table S33). (b) Capillaries of the scar tested. (c) DLCO ratio at the published threshold of 21 mmHg: 0.84, against 0.73. (d) Cross-validated scores of the patients (tables S22 to S24) generated again with 0.5.0, identical.
