# Output map: `04_01_apriori_models_pipeline.R`

This map lists every output of
[`04_01_apriori_models_pipeline.R`](../../1_code/r/04_01_apriori_models_pipeline.R): what it
is, where it lives, which script section writes it, and how it is
intended to be used. All paths are relative to the repository root
and sit under `3_output/v2/`, which is gitignored.
Section 6c covers the companion script
[`03_02_methods_descriptives.R`](../../1_code/r/03_02_methods_descriptives.R).

> **Reporting status (final).** The accepted manuscript and its
> supplement read the **m3f** outputs only (Section 6b below,
> `tables/manuscript_m3f/` and `figures/manuscript_m3f/`). The m3
> and m3e outputs are intermediate steps that m3f is summarized
> from, or records for the response to reviewers. The "How it will
> be reported" columns of Sections 1-6 record the plan at the time
> each output was written; items marked "candidate (decision
> pending)" were not used in the final text unless Section 6b lists
> them.

## Naming

Files follow `<stem>_<tag>_<id>.<ext>`.

| Part | Values | Meaning |
|---|---|---|
| `tag` | `m3` | A priori candidate-set analysis (Sections 1–11) |
| | `m3e` | Extension: total-effect hypotheses, estimation models, Objective 3 (Sections 12–17) |
| | `m3f` | Manuscript outputs for the fixed curve model `H2_LC_VS_SP` (Section 19) |
| | `m2` | Regression check against the published `_m2` models |
| `id` | `2026-10-20` | m3 analysis date and bootstrap run id (`run_date`, `boot_run_id`) |
| | `2026-10-23` | m3e run date (`m3e_date`) |
| | `2026-10-24` | m3f run date (`m3f_date`) |
| | `timing_test` | 5-replicate timing test. These are **placeholders, not for reporting**; they duplicate several m3 files. |

`<resp>` is one of `richness`, `shan`, `FRic`, `FEve`, `FDiv`,
`FDis`. `<model>` is a candidate name such as `H2_LC_SP`.

**Run modes**

- `Rscript 1_code/r/04_01_apriori_models_pipeline.R` runs everything.
- Add `tables` to rebuild the m3 tables and figures from saved outputs.
- Add `m3e` to run only Sections 12–17, writing nothing with the m3 tag.
- Add `curvefig` to build only the Section 18 figure.
- Add `m3f` to run only Section 19 from saved m3 and m3e outputs (about 10 min, most of it CV).
- Add `test` for the timing test.

---

## 1. Manuscript items (m3)

Folders: `tables/manuscript/` and `figures/manuscript/`. Index:
`tables/manuscript/manuscript_outputs_index_m3_2026-10-20.md`.

| Output | File stem | Section | Description | How it will be reported |
|---|---|---|---|---|
| Figure 1 | `figures/manuscript/figure1_study_area_map` | 11.10 | Copy of `3_output/v2/maps/study_area_map.png` (no model input) | Current manuscript slot: Figure 1 (study area map) |
| Figure 2 | `figures/manuscript/figure2_nbr_workflow` | 11.10 | Copy of `4_writing/manuscript/static/NBR_workflow.pdf` (static) | Current manuscript slot: Figure 2 (`fig:4NBRworkflow`) |
| Table 3 | `tables/manuscript/table3_selected_models` | 11.2 | Selected model per response: hypothesis, covariate groups, fixed effects, R²m, R²c, lowest-AICc model, ΔAICc, bootstrap % for hypothesis and model | Current manuscript slot: Table 3 (`tab:4topModels`) |
| Best model per hypothesis | `tables/manuscript/table_best_by_hypothesis` | 11.2b | Lowest-AICc H3, H2 and H1 model per response (long format), with df, AICc, ΔAICc, weight, R², convergence and bootstrap % | New table; main text or supplement (decision pending) |
| Table 4 | `tables/manuscript/table4_first_crossing` | 11.7 | First baseline crossing by RΔNBR bin from the unconditional curves, with 95% bootstrap intervals and % of replicates selecting an intensity term | Current manuscript slot: Table 4 (`tab:firstCross`) |
| Table 5 | `tables/manuscript/table5_second_crossing` | 11.7 | Second baseline crossing, same layout | Current manuscript slot: Table 5 (`tab:secondCross`) |
| Figure 3 | `figures/manuscript/figure3_recovery_taxonomic` | 11.7 | Unconditional recovery curves, richness and Shannon | Current manuscript slot: Figure 3 (`fig:recovTax`) |
| Figure 4 | `figures/manuscript/figure4_recovery_functional` | 11.7 | Unconditional recovery curves, FRic, FEve, FDiv, FDis | Current manuscript slot: Figure 4 (`fig:recovFunc`) |
| CV table | `tables/manuscript/table_cv_performance` | 11.6 | Grouped 10-fold CV of the selected models: n, Spearman, RMSE, out-of-sample R² | Current manuscript slot: `tab:cvPerf` |
| Table S1 | `tables/manuscript/tableS1_candidate_sets` | 11.3 | All 25 candidates per response: df, logLik, AICc, ΔAICc, weight, R²m, R²c, convergence, selected | Current manuscript slot: Table S1 (`tab:S1aic`) |
| Table S2 | `tables/manuscript/tableS2_coefficients` | 11.4 | Selected-model coefficients: estimate, SE, statistic, p, Wald and bootstrap 95% CIs, semi-partial R² (term level) | Current manuscript slot: Table S2 (`tab:S2coef`) |
| Semi-partial R² | `tables/manuscript/table_semi_partial_r2` | 11.4 | `r2glmm::r2beta` (sgv) per model term, with confidence limits | Values quoted in the Results text |
| Hypothesis tests | `tables/manuscript/table_hypothesis_tests` | 11.5 | Retention (H3 vs H2), intensity (vs H1) and group-drop LRTs, ΔAICc and ΔR²m for each selected model | New table; main text or supplement (decision pending) |

All tables are `.csv` + `.md`; figures are `.png` (Figure 2 is `.pdf`).

## 2. Response-letter comparisons (m3)

Folder: `tables/comparison/`.

| Output | File stem | Section | Description | How it will be reported |
|---|---|---|---|---|
| m2 vs m3 crossings | `compare_crossings_m2_m3` | 11.8 | First and second crossings, m2 (pinned `boot_ci_m2_2026-07-20`) vs m3, with differences and flags (> 2 yr, or crossing appears or disappears) | Response to reviewers |
| m2 vs m3 models | `compare_models_m2_m3` | 11.9 | m2 and m3 formulas, m3 R², CV for both (m2 pinned `cv_results_m2_2026-07-07`) | Response to reviewers |

## 3. Model selection (m3)

Folder: `tables/` unless stated.

| Output | File stem | Section | Description | How it will be reported |
|---|---|---|---|---|
| Candidate fits | `models/cand_<resp>_m3` (.rds) | 4.1 | Fitted 25 candidates + null model per response, with diagnostics | Intermediate (reused by later sections) |
| m3 formula registry | `models/m3_formulas_2026-10-20.rds` | 4.4 | Selected formula per response | Intermediate |
| Selection tables | `selection_<resp>_m3`, `selection_all_m3` | 4.2 | Full ranking per response, including warnings and errors | Source for Table S1 |
| Selection rule log | `selection_rule_log_m3` | 4.3 | AICc-best vs selected model and the reason they differ | Internal check; Methods support |
| Hypothesis tests | `hypothesis_tests_m3` | 5 | Raw version of the hypothesis-test table | Source for the manuscript table |
| Regression check | `regression_check_m2` | 6.1 | Refit of m2 formulas vs published m2 objects. 5 of 6 match; the richness mismatch is explained by the published model having been fitted on the shan subset. | Internal check; response letter (richness Table 3 correction) |
| Checkpoint summary | `checkpoint_summary_m3` (.md) | 6.2 | Phase 3 checkpoint: selection, m2 vs m3 formulas, tests, stop flags | Internal record |
| CV results | `cv_results_m3` | 10 | Raw grouped-CV metrics | Source for the CV table |

## 4. Selection-inside-bootstrap (m3)

| Output | File stem | Section | Description | How it will be reported |
|---|---|---|---|---|
| Bootstrap chunks | `validation/boot_sel_<resp>_reps<a>-<b>_m3` (.rds) | 7 | 500 replicates per response in chunks of 100. Each replicate stores stats, coefficients, curves and convergence years for all 25 candidates. | Intermediate (all bootstrap results derive from these) |
| Bootstrap summary | `validation/boot_sel_summary_m3` (.rds) | 8 | All summaries below in one object | Intermediate |
| Selection frequencies | `boot_selection_freq_m3` | 8 | Per model: share of replicates selected, convergence-warning, error and singular rates | Supplement or response letter (selection stability) |
| Hypothesis frequencies | `boot_hypothesis_freq_m3` | 8 | Share of replicates won by H1, H2, H3 and M0 | Feeds Tables 3 and 4 columns; supplement or response letter |
| Unconditional crossings | `boot_uncond_conv_m3` | 8 | Crossing-year summaries from each replicate's selected model | Source for Tables 4 and 5 |
| Per-equation crossings | `boot_equation_conv_m3` | 8 | Crossing-year summaries for every equation | Supplement or internal |
| Per-equation coefficients | `boot_equation_coefs_m3` | 8 | Bootstrap median and 95% interval of every coefficient in every equation | Source for Table S2 bootstrap CIs |

## 5. Recovery figures (m3, not in the manuscript folder)

| Output | File stem | Section | Description | How it will be reported |
|---|---|---|---|---|
| Unconditional, per response | `figures/recovery_uncond_<resp>_m3` | 9.1 | Single-response version of Figures 3 and 4 | Internal; panels of Figures 3 and 4 |
| H1/H2/H3 panels | `figures/recovery_hypotheses_<resp>_m3` | 9.2 | H1, H2 and H3 curves for the selected covariate groups | Supplement candidate (decision pending) |
| Per-equation curves | `figures/per_equation/recovery_<resp>_<model>_m3` | 9.3 | 150 figures, one per equation | Internal check only |

## 6. Extension outputs (m3e)

Folder: `tables/` and `figures/`, tag `m3e`, id `2026-10-23`.

### 6.1 Convergence (Section 12)

| Output | File stem | Description | How it will be reported |
|---|---|---|---|
| allFit results | `models/allfit_flagged_m3e` (.rds) | Five-optimizer refits of the 18 flagged full-data models | Intermediate (cache) |
| Verdicts | `models/convergence_verdicts_m3e` (.rds) | Per-optimizer comparison and the nAGQ = 0 refit | Intermediate (cache) |
| Convergence check | `convergence_check_m3e` | Per model × optimizer: logLik, max relative fixed-effect difference, verdict, message | Supplement or response letter (decision pending) |
| Selection, verdicts applied | `selection_all_m3e`, `selection_rule_log_m3e` | Rankings with verdicts and the total/mediated `set` label | Source for m3e tables |

### 6.2 Hypothesis weights (Section 13)

| Output | File stem | Description | How it will be reported |
|---|---|---|---|
| Total set | `hypothesis_weights_total_m3e` (.csv + .md) | 13 models without VS: best model, ΔAICc, summed weight, R²m, ER_intensity, within-set selected model | Candidate (decision pending) |
| Mediated set | `hypothesis_weights_mediated_m3e` (.csv + .md) | Same for the 12 models with VS | Candidate (decision pending) |
| Total-set bootstrap frequency | `hypothesis_freq_total_m3e` | Share of replicates won by each hypothesis within the total set | Candidate (decision pending) |

### 6.3 Estimation, sensitivity and bootstrap curves (Section 14)

| Output | File stem | Description | How it will be reported |
|---|---|---|---|
| Best total-set H2 | `bestH2_total_selected_m3e` | Full-data choice among `H2_none`, `H2_LC`, `H2_SP`, `H2_LC_SP` | Methods or supplement (decision pending) |
| H2 variant frequency | `bestH2_variant_freq_m3e` | Bootstrap frequency of each H2 variant | Supplement (decision pending) |
| Bootstrap failure rates | `bootstrap_failure_rates_m3e` | Fit-error, replicate-error and convergence-warning rates for the models used | Internal check; Methods support |
| Recovery years | `recovery_years_estimation_m3e`, `_H3_m3e`, `_unconditional_m3e`, `_bestH2_total_m3e` | First and second crossings, 95% CIs, share with no recovery, baseline, per approach | Sources for manuscript_m3e tables |
| Approach comparison | `compare_recovery_models_m3e` (.csv + .md) | First crossing by response × bin × approach, difference from `H2_LC_SP`, CI overlap, flag | Candidate (decision pending) |
| Intensity effect | `intensity_effect_m3e` | `H2_LC_SP` RΔNBR β (Wald and bootstrap CIs), % change per 10 points, R²m, R²c | Candidate (decision pending) |
| Mediation | `mediation_VS_m3e` | β with and without VS, attenuation (full data and bootstrap interval), ΔAICc and ΔR²m from adding VS | Candidate (decision pending) |
| Estimation curves | `figures/recovery_<resp>_estimation_m3e` | `H2_LC_SP` curves, unconditional curves dashed | Internal; panels of the manuscript_m3e figures |
| H3 curves | `figures/recovery_<resp>_H3_m3e` | `H3_LC_SP` curves | Internal; panels of the manuscript_m3e figures |
| Check plots | `figures/check_bestH2/recovery_check_<resp>_m3e` (.png) and `recovery_check_all_m3e` (.pdf) | Panel A overlay, B by bin, C crossing years for four approaches | **Visual check only; not for the manuscript** |

### 6.4 Objective 3 (Section 15)

| Output | File stem | Description | How it will be reported |
|---|---|---|---|
| Comparison | `obj3_nbr_vs_categorical_m3e` (.csv + .md) | `H1_LC_SP`, `H2_LC_SP` and `H2cat_LC_SP` (CAS-FRI class) on identical rows: df, AICc, ΔAICc, weight, R², convergence | Candidate (decision pending) |
| Class counts | `obj3_class_counts_m3e` | Rows and harvest areas per class and response | Supplement or Methods (decision pending) |
| Feasibility report | `obj3_feasibility_m3e` (.md) | Data source, subset share (about 83%), counts, classes with < 10 areas (1–25%), convergence | Internal; supports Methods text |

### 6.5 Candidate manuscript items (Section 16)

Folders: `tables/manuscript_m3e/` (.csv + .md) and
`figures/manuscript_m3e/` (.png + .pdf).

| Output | File stem | Description | How it will be reported |
|---|---|---|---|
| Hypothesis support, total | `hypothesis_weights_total` | Formatted version of 6.2 | Candidate (decision pending) |
| Hypothesis support, mediated | `hypothesis_weights_mediated` | Formatted version of 6.2 | Candidate (decision pending) |
| Estimation model summary | `estimation_model_summary` | `H2_LC_SP` RΔNBR β with bootstrap CI, % change per 10 points, R²m, R²c | Candidate (decision pending) |
| Recovery years, main | `recovery_years_main` | First and second crossing by bin from `H2_LC_SP` | Candidate replacement for Tables 4 and 5 (decision pending) |
| Recovery years, all approaches | `recovery_years_all_models` | Crossings from `H2_LC_SP`, `H3_LC_SP`, best total-set H2 and unconditional curves | Candidate (decision pending) |
| Mediation | `mediation_VS` | Formatted version of 6.3 | Candidate (decision pending) |
| Candidate sets | `candidate_sets_all` | All 25 candidates labelled total or mediated, with convergence verdicts | Candidate replacement for Table S1 (decision pending) |
| Coefficients | `coefficients_estimation` | Full coefficients for `H2_LC_SP` and `H3_LC_SP`, Table 2 names, Wald and bootstrap CIs | Candidate replacement for Table S2 (decision pending) |
| Objective 3 | `obj3_comparison` | Formatted version of 6.4 | Candidate (decision pending) |
| Recovery figures | `recovery_curves_taxonomic`, `recovery_curves_functional` | `H2_LC_SP` curves with unconditional curves dashed; Figure 3 and 4 layout | Candidate replacement for Figures 3 and 4 (decision pending) |
| Recovery figures, H3 | `recovery_curves_taxonomic_H3`, `recovery_curves_functional_H3` | Same layout from `H3_LC_SP` | Candidate (decision pending) |

### 6.6 Review packet (Section 17)

| Output | File stem | Description | How it will be reported |
|---|---|---|---|
| Review packet | `tables/review_packet_m3e` (.md) | Numbers from Sections 12–16 (convergence, hypothesis support, intensity effect, mediation, recovery comparison, Objective 3) and links to every m3e output | Internal decision document |

## 6b. Fixed curve-model outputs (m3f, Section 19)

Tag `m3f`, id `2026-10-24`. Curve model `H2_LC_VS_SP`; sensitivity
models `H3_LC_VS_SP` and `H2_LC_SP` (no VS), plus unconditional
selection over all 25 models. Inputs: `selection_all_m3e` (verdicts
applied), the m3 bootstrap chunks, saved candidate fits, and the m3e
Objective 3 and convergence tables. Only the CV refits models.

These are the sources the revised manuscript (`4_writing/manuscript/manuscript.md`)
reads or quotes. The appendix reads `tables/manuscript_m3f/` directly.

| Output | File stem | Description | How it will be reported |
|---|---|---|---|
| Hypothesis weights, full | `tables/hypothesis_weights_full` (.csv + .md) | Summed weights per hypothesis over all 25 models, ER_intensity, support label (ER > e supported; ≥ 1 weak) | Main text, Table `hypSupport` |
| Interaction check | `tables/interaction_check` (.csv + .md) | AICc(H2) − AICc(H3) for each covariate subset; `curve_groups` marks LC_VS_SP | Results text |
| Bootstrap failure rates | `tables/bootstrap_failure_rates` | Fit errors and convergence warnings for the three fixed models | Results caveat (FRic) |
| Unconditional hypothesis frequency | `tables/hypothesis_freq_unconditional` | Hypothesis selected per replicate over all 25 models | Response letter |
| Recovery years, raw | `tables/recovery_years_all` | Crossings for `main`, `H3`, `noVS`, `unconditional` | Source for the tables below |
| Coefficients, raw | `tables/coefficients_all` | Wald and bootstrap coefficients for the three fixed models | Source for S2 and Results text |
| Intensity with/without VS, raw | `tables/intensity_effect_with_without_VS` | β of RΔNBR with and without VS, % per 10 points, ΔAICc and ΔR²m from adding VS | Source for S4 and the Discussion limitation |
| CV, raw | `tables/cv_estimation` | Grouped 10-fold CV of `H2_LC_VS_SP`, Section 10 seeds | Source for Table `cvPerf` |
| Hypothesis support | `tables/manuscript_m3f/hypothesis_weights_full`, `_total` | Formatted versions | Main text; Table S5 |
| Recovery years, main | `tables/manuscript_m3f/recovery_years_main` | First and second crossing and % of replicates with no crossing, by class | Tables `firstCross` and `secondCross` |
| Recovery years, sensitivity | `tables/manuscript_m3f/recovery_years_sensitivity` | All four approaches | Table S3 |
| Coefficients | `tables/manuscript_m3f/coefficients_estimation` | `H2_LC_VS_SP` and `H3_LC_VS_SP` | Table S2 |
| Intensity with/without VS | `tables/manuscript_m3f/intensity_effect_with_without_VS` | Formatted | Table S4 |
| Candidate sets | `tables/manuscript_m3f/candidate_sets_all` | All 25 candidates per response | Table S1 |
| Objective 3 | `tables/manuscript_m3f/obj3_comparison` | Copy of the m3e comparison (`H2_LC_SP` covariates) | Table S6 |
| Convergence | `tables/manuscript_m3f/convergence_check` | Copy of the m3e allFit check, without messages | Table S7 |
| CV | `tables/manuscript_m3f/cv_estimation` | Formatted | Table `cvPerf` |
| Recovery figures | `figures/manuscript_m3f/recovery_curves_{taxonomic,functional,all}_H2_LC_VS_SP` | Curve model, plain | Figures 3 and 4 |
| Recovery figures, overlay | `..._H2_LC_VS_SP_overlay` | Same, with unconditional curves dashed | Figures 3 and 4 if the overlay is chosen (D2) |
| Sensitivity figures | `recovery_curves_all_H3_LC_VS_SP`, `recovery_curves_all_total_H2_LC_SP` | Six-panel H3 and no-VS curves | Figures S1 and S2 |
| Index | `tables/manuscript_m3f/manuscript_outputs_index_m3f` (.md) | Every m3f file | Internal |

## 6c. Methods descriptives (`03_02_methods_descriptives.R`)

Run with `Rscript 1_code/r/03_02_methods_descriptives.R`
(under a minute). It reads the modelling data, station locations
and Natural Regions layer, and uses the same rows as the v2 models
and design table: `n_count <= 5`, non-missing harvest area, and
stations wholly inside the Boreal or Foothills (2,964 of 3,054
station-years). Written to `tables/`, without a tag or date.

| Output | File stem | Description | How it will be reported |
|---|---|---|---|
| Methods descriptives | `tables/methods_descriptives` (.csv + .md) | One row per quantity: computed value, value printed in the manuscript, `matches_text` flag, definition | Methods text (Study area, Forest harvest data, Bird data, Model covariates, Model evaluation) |

Values as of 2026-11-10 (all match `4_writing/manuscript/manuscript.md`):

| Quantity | Value | Definition |
|---|---|---|
| Study area | 447,478 km² | Summed area of the Boreal and Foothills Natural Regions (EPSG:3400) |
| Harvest-area size | 2.2–677.6 ha; median 20.6; IQR 11.8–42.1 | One value per harvest area (HFI_ID), harvested rows |
| Survey years | 1993–2022 | Range of `survey_year` |
| Point counts | 8,494 | Sum of `n_count` over station-years |
| Survey locations | 1,604 (1,069 human, 535 ARU) | Distinct stations, by survey method |
| Harvest areas | 610 | Distinct HFI_ID among harvested rows |
| Years after harvest | 1–31 | Time since harvest, harvested rows |
| Visits per location per year | 1–5 (median 3) | `n_count` per station-year |
| Pre-disturbance NBR | 0.67 ± 0.04 | `dNBR / dNBR_perc / 1000`, one value per harvest area |
| Observed RΔNBR | 29.5–99.4% | Harvested rows |

The study area (previously 413,161 km²) and survey years
(previously 1995–2021) were corrected in the manuscript on
2026-11-10 because neither could be reproduced from the data.

## 7. Logs

Folder: `logs/`.

| Output | File | Description | How it will be reported |
|---|---|---|---|
| Pipeline logs | `apriori_pipeline_<date>_<HHMM>.log` | Console output of each run, timestamped (the 2026-10-20 log has no time stamp) | Internal record |
| Full run console | `full_run_console_2026-10-20.out` | 500-replicate bootstrap run, about 15 h | Internal record |
| m3e run console | `m3e_run_console_2026-10-23.out`, `_styled.out` | m3e runs before and after `styler` (identical results) | Internal record |

## 8. Known caveats to carry into reporting

- **Richness in the published Table 3 was fitted on the wrong rows.** The published `richness_m2_2023-04-25` used the shan subset (2,941 rows); m2 bootstrap and m3 use 3,054 rows (Section 6.1).
- **FRic fits are unstable.** In the bootstrap, 54% of FRic fits had convergence warnings. In the full data, optimizers disagree by up to 2.7× in relative fixed-effect terms and about 1 logLik unit (Section 12).
- **The `H2_LC_SP` Wald SE for FRic RΔNBR (0.00037) is far narrower than its bootstrap interval** (−0.17 to −0.01).
- **Mediation attenuation is unstable** wherever β without VS is near zero (richness, shan, FDis).
- **Crossing years from H1/M0 replicates** in the unconditional curves (Tables 4 and 5) reflect a curve crossing its own mean, not recovery from harvest. Handling is still undecided.
