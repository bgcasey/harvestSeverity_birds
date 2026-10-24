# Exploration after the m3e extension: recovery curves, baselines and the reference sites

**Created:** 2026-10-24
**Covers:** work done after running the m3e code plan ("Code plan: total-effect hypotheses, pre-specified estimation, and bootstrap curves") through `1_code/cjfm_revisions/apriori_models_pipeline.R`.
**Status:** exploratory only. None of the options below has been applied to the pipeline. All new figures and scripts are scratch files (see §9); m3 and m3e outputs in `3_output/cjfm_revisions/` are unchanged.
**Purpose:** record what was tried, what it showed, and what it implies for improving the analysis framework before the next pipeline run.

---

## 1. Summary

1. **The choice of model behind the recovery curves matters more than expected.** Ten ways of choosing it (Options 1–9, §4) give different curve shapes and recovery years, especially for richness, FEve and FRic.
2. **The original manuscript never tested the time × intensity interaction.** `dredge` kept it in every model by construction, and the `_m2` models were then edited by hand (§3).
3. **The current baseline is not a reference-site level.** It is the RΔNBR = 0 prediction averaged over 0–25 years since harvest, which is extrapolated almost everywhere (§5).
4. **Reference sites are coded as time = 0 and RΔNBR = 0.** All 958 reference rows sit at that single point, so the time and intensity terms partly model the contrast between reference and harvested sites (§5.2).
5. **With a reference indicator, the intensity effects disappear.** In quick checks of `H2_LC_SP` and `H2_LC_VS_SP`, every RΔNBR coefficient shrank to about zero once references had their own level. That includes FDiv and FEve, the only responses with clear intensity effects before (§6). This affects Objectives 1 and 2 and the m2 results alike.

The main framework improvement (§7) is to add a reference indicator and redefine the baseline before choosing a curve option, because the indicator changes which options are meaningful.

---

## 2. Decisions recorded from the writing plan (Step 1)

| Decision | Outcome | Notes |
|---|---|---|
| D1: framing of Objective 1 | **Per-response framing** | ER_intensity (total set): FDiv 31,700; FEve 79 (via H3); FRic 4.4 (unstable fits); richness 1.2; shan 0.47; FDis 0.42. No single framing fits a majority. |
| D2: main-text curves | **Pending** | Depends on §6–7; the options explored are in §4 |
| D3: Objective 3 | **Reword** | CAS-FRI classes are badly unbalanced: 96–100% makes up about 90% of harvested rows, and 1–25% has 4 harvest areas |
| D4: mediation | Supplement (by the plan's rule) | Attenuation > 50% and consistent was not met |
| D5: metric name | **Keep "RΔNBR"** | Use the corrected equation ΔNBR / NBR_pre (`dNBR_perc = dNBR / preDistMean`, `4_prepareData_for_GLMM.Rmd:83`), with a sentence noting it differs from Miller and Thode (2007) |

**Contradictions between the writing plan and the results:**
- The plan assumed H3 would have no support, and its disclosure sentence says so. In fact FEve's best total-set model is H3_SP (weight 0.73), and richness H3 is competitive (ΔAICc 0.51, weight 0.36).
- The plan's input gap remains: there is no CV for the estimation model.

---

## 3. How the original manuscript built its curves

- **Global model:** all covariates plus `poly(time, 2) × poly(RΔNBR, 2)`, with the effort offset.
- **`dredge`** ranked covariate subsets with `fixed = "poly(time, 2, raw = TRUE) * poly(dNBR_perc, 2, raw = TRUE)"` (`5_GLMMs.Rmd:240`), so **the interaction was in every candidate**.
- **Top model:** lowest AIC, ties broken by the highest pseudo-R². That gave `_m1`.
- **`_m2`:** each `_m1` was edited by hand. The offset was replaced by `scale(sampling_intensity)`, and the intensity terms were changed per response; the code doesn't record why.

| Response | `_m2` harvest terms | Closest a priori hypothesis |
|---|---|---|
| richness | `poly(time, 2) × RΔNBR` | H3 |
| FRic | `poly(time, 2) × RΔNBR` | H3 |
| FEve | `poly(time, 2):RΔNBR`, no main effects | H3-like |
| FDiv | `time × RΔNBR` (linear time) | H3 |
| shan | `poly(time, 2) + poly(RΔNBR, 2)` | H2, quadratic intensity |
| FDis | `poly(time, 2) + RΔNBR` | H2 |

**Curves:** each `_m2` model was bootstrapped 500 times with the formula fixed (`6_validation.R`). These are conditional curves.

**For the response letter:** the original analysis assumed the interaction rather than testing it. Also, the published `richness_m2_2023-04-25` was fitted on the shan subset (2,941 rows) rather than all 3,054 richness rows.

---

## 4. Recovery-curve options explored

All options reuse the m3 bootstrap chunks (500 block-resampled replicates, all 25 candidates stored per replicate), so none required refitting.

### 4.1 Terms used

- **Conditional curves:** one model, fixed in every replicate. The band reflects sampling uncertainty only.
- **Unconditional curves:** the model is re-chosen in each replicate. The band also reflects uncertainty about which model is right.
- **"Raw wins":** in each replicate, the model with the lowest AICc in the pool "wins"; the most frequent winner is chosen.
- **Total set:** the 13 candidates without vegetation structure (VS). **Mediated set:** the 12 candidates with VS.

### 4.2 Definitions and models chosen

| Option | Rule | Type | richness | shan | FRic ⚠ | FEve | FDiv | FDis |
|---|---|---|---|---|---|---|---|---|
| 1 | Most frequent winner, H1/H2/H3, VS allowed | Cond. | H3_LC_VS_SP (44%) | H1_LC_VS_SP (36%) | H3_LC_VS_SP (26%) | H3_VS_SP (29%) | H2_LC_VS_SP (58%) | H1_LC_VS_SP (48%) |
| 2 | As 1, but pick the H2/H3 model with most raw wins | Cond. | H3_LC_VS_SP (44%) | H3_LC_VS_SP (8%) | H3_LC_VS_SP (26%) | H3_VS_SP (29%) | H2_LC_VS_SP (58%) | H2_LC_VS_SP (13%) |
| 3 | H1 removed; H2/H3-only competition rerun | Cond. | H2_LC_VS_SP (50%) | H2_LC_VS_SP (36%) | H2_LC_VS_SP (31%) | H3_VS_SP (36%) | H2_LC_VS_SP (63%) | H2_LC_VS_SP (56%) |
| 4 | `H2_LC_SP` for all (pre-specified) | Cond. | H2_LC_SP | H2_LC_SP | H2_LC_SP | H2_LC_SP | H2_LC_SP | H2_LC_SP |
| 5 | Pre-specified rule re-applied per replicate, total set | Uncond. | H1 56 / H2 5 / H3 40% | 90 / 3 / 6% | 35 / 42 / 23% | 6 / 35 / 59% | 1 / 88 / 11% | 96 / 2 / 2% |
| 6 | Most frequent winner, H1/H2/H3, no VS | Cond. | H3_LC_SP (53%) | H1_LC_SP (63%) | H3_LC_SP (25%) | H3_SP (40%) | H2_LC_SP (46%) | H1_LC_SP (68%) |
| 7c | No VS; H2 covariates by the pre-specified rule; H3 (same covariates) only if ≥ 2 AICc better; full-data choice fixed | Cond. | H2_LC_SP | H2_LC_SP | H2_LC | **H3_SP** (+2.51) | H2_SP | H2_LC_SP |
| 7u | As 7c, re-applied per replicate | Uncond. | H3 in 46% of reps | 9% | 22% | 54% | 10% | 3% |
| 8 | `H2_LC_VS_SP` for all | Cond. | all `H2_LC_VS_SP` | | | | | |
| 9 | As 8; switch to `H3_LC_VS_SP` if ≥ 2 AICc better | Cond. | No response switched, so identical to 8 | | | | | |

In options 1–3 and 6, the percentage is the share of the 500 replicates won by the chosen model in its competition. In option 5 it is the share of replicates selecting each hypothesis. In option 7u it is the share of replicates switching to H3. ⚠ FRic fits are unstable across optimizers (§8).

**Within-hypothesis best models** (extra; the lowest-AICc variant within each hypothesis, VS allowed): LC_VS_SP for every response except FEve (VS_SP). These were stable, winning 47–99% of replicates.

### 4.3 Richness first-crossing years under each option

Years since harvest, from the 0–20% bin to the 80–100% bin. These use the current baseline (§5).

| Option | 0–20 | 20–40 | 40–60 | 60–80 | 80–100 |
|---|---|---|---|---|---|
| Original m2 | 8.5 | 11.5 | — | — | — |
| 1, 2 (H3_LC_VS_SP) | 8.0 | 10.0 | 14.0 | — | 22.0 |
| 3, 8, 9 (H2_LC_VS_SP) | 10.0 | 11.0 | 12.5 | 14.5 | — |
| 4, 7c (H2_LC_SP) | 9.0 | 9.5 | 10.0 | 10.0 | 10.5 |
| 5 | 8.5 | 9.0 | 9.5 | 11.0 | 12.0 |
| 6 (H3_LC_SP) | 7.0 | 9.0 | 12.5 | 19.0 | 20.0 |
| 7u | 8.5 | 9.0 | 10.5 | 13.5 | 15.5 |

### 4.4 Lessons about the selection rules

- **Plurality ("most raw wins") rules split votes between near-twin models.** For richness, H1 and H2 are close relatives and split the additive replicates (27% and 28%), so H3 wins the plurality with 44%. Remove H1 and H2 collects 113 of its 135 replicates, overtaking H3 (50% vs 49%). In the H1-won replicates, H2 was a median 1.5 AICc behind H1, and H3 3.3 behind.
- **Winners chosen by plurality are often unstable:** 26–58% for the overall winner. Within a hypothesis, the choice of covariates is stable.
- **Restricting the pool to H2/H3 can choose models that rarely win:** shan 8%, FDis 13%.
- **Pre-specified fixed models (4, 8) or explicit switching rules (7, 9)** are easier to defend. Option 9 never switched, because H3_LC_VS_SP was worse than H2_LC_VS_SP for every response (−0.56 to −3.66 AICc).
- **Unconditional curves** (5, 7u) show model uncertainty honestly but widen sharply, and include crossings from H1 replicates that aren't recovery (§5.1).

---

## 5. The baseline (reference line)

### 5.1 Current definition and its problems

`ref_baseline()` (copied from `6_validation.R`) works per replicate:
1. Predict at RΔNBR = 0 across the time grid 0–25 years, with effort and covariates at their scaled means.
2. Average those predictions.

The line is the median across replicates. Problems:
- **It depends on each model's extrapolation,** so it changes between options and panels.
- **It averages over the successional rise,** so it sits well above the reference-site level: richness 7.35 vs 6.09 observed.
- **In replicates where H1 wins,** the curve and the baseline are the same curve, so the "crossing" is the curve crossing its own mean.
- **The manuscript's description doesn't match.** It says "the mean modelled prediction at unharvested reference areas", which is not what's computed.

### 5.2 What the reference rows actually are

| | Rows | RΔNBR | Time since harvest |
|---|---|---|---|
| Reference sites | 958 | 0 for all | 0 for all |
| Harvested sites | 2,096 | 29.5–99.4% | 1–31 yr |

Consequences:
- **The time and intensity terms partly encode reference vs harvested.**
- **The 0–20% bin (midpoint 10%) and the 20–40% bin (midpoint 30%) are at or below the lowest harvested intensity,** so they are extrapolated.
- **Curves at time 0 are extrapolated;** harvested data start at 1 year.

### 5.3 Alternative baselines tested

Computed from the stored coefficients; rebuilding the current baseline this way reproduced it exactly. Figures are `option*_baselines.png` (§9).

| Baseline | Definition | Option 4 values: richness / shan / FRic / FEve / FDiv / FDis |
|---|---|---|
| Current | Time-averaged RΔNBR = 0 prediction | 7.35 / 1.72 / 0.0198 / 0.798 / 0.724 / 0.0900 |
| **A** | Prediction at RΔNBR = 0 and time = 0, covariates at means | 5.77 / 1.47 / 0.0124 / 0.788 / 0.748 / 0.0827 |
| B | Mean fixed-effect prediction over the observed reference rows (their own covariates) | 5.68 / 1.46 / 0.0128 / 0.790 / 0.755 / 0.0822 |
| C | Observed mean of the reference rows | 6.09 / 1.60 / 0.0181 / 0.805 / 0.763 / 0.0848 |

**A is recommended.** It's a like-for-like comparison: same covariates as the curves, and it sits where the reference data are. B is nearly identical but mixes in covariate differences between reference and harvested sites. C includes random-effect variation the curves don't have, which inflates it on the log link.

Under A, the richness, shan, FRic and FDis curves start at the reference level and rise above it within 1–3 years. That is the time-0 coding artefact from §5.2, and it led to §6.

---

## 6. Reference-indicator check

### 6.1 Design

- **Indicator:** `reference = as.numeric(harvest == "n")`, added as a fixed effect.
- **Fits:** full data, identical rows, with and without the indicator. No bootstrap; intervals come from 500 draws from each fit's fixed-effect covariance matrix.
- **What the indicator does:** references get their own level, so the time and intensity terms are estimated from harvested rows (1–31 yr, 29.5–99.4%). Covariates, effort and random effects still use all rows. It adds one parameter. It's equivalent to applying the time and intensity terms to harvested rows only, because the references have constant time and intensity.

### 6.2 Results: `H2_LC_SP`

| Response | ΔAICc (with − without) | `reference` (SE) | RΔNBR before (SE) | RΔNBR after (SE) |
|---|---|---|---|---|
| richness | +2.0 | 0.006 (0.080) | −0.008 (0.016) | −0.006 (0.031) |
| shan | −0.5 | 0.119 (0.075) | 0.004 (0.015) | 0.041 (0.028) |
| FRic ⚠ | −0.1 | 0.239 (0.0004) | −0.084 (0.0004) | −0.011 (0.0004) |
| FEve | **−4.5** | **0.087 (0.034)** | **−0.019 (0.007)** | 0.007 (0.013) |
| FDiv | **−4.1** | **−0.072 (0.029)** | **0.029 (0.006)** | 0.006 (0.011) |
| FDis | +1.9 | 0.018 (0.051) | 0.001 (0.011) | 0.006 (0.019) |

FRic failed to converge with and without the indicator, and FEve failed with it.

### 6.3 Results: `H2_LC_VS_SP` (all fits converged)

| Response | ΔAICc | `reference` (SE) | RΔNBR before (SE) | RΔNBR after (SE) |
|---|---|---|---|---|
| richness | +0.6 | 0.096 (0.080) | −0.034 (0.018) | −0.004 (0.031) |
| shan | **−2.1** | 0.153 (0.076) | 0.000 (0.017) | 0.046 (0.028) |
| FRic | −1.1 | 0.345 (0.195) | −0.075 (0.045) | 0.030 (0.074) |
| FEve | **−2.3** | **0.071 (0.034)** | −0.010 (0.008) | 0.011 (0.013) |
| FDiv | −0.9 | −0.050 (0.029) | **0.018 (0.007)** | 0.002 (0.011) |
| FDis | +1.4 | 0.040 (0.051) | −0.005 (0.012) | 0.007 (0.019) |

### 6.4 Findings

- **Among harvested sites, no response has a detectable intensity effect** once references have their own level. The largest is shan, at 0.041–0.046 with SE 0.028, and its direction reverses (higher intensity, slightly higher Shannon).
- **The intensity gradients for FDiv and FEve came from the reference contrast.** Those are the responses where the indicator improves AICc and has a significant coefficient.
- **The direct-effect gradients disappear too:** the richness gradient in Option 8 and the FDiv gradient.
- **R² barely changes** (< 0.02), and the time coefficients are stable.
- **Baseline A barely moves.** The original-method baseline does move, because it becomes the harvested curve extrapolated to 0% intensity, which is no longer a reference level.
- **Confidence: moderate to high** for these two models. It is untested across all 25 candidates and in the bootstrap.

**Implication:** the intensity conclusions in the m2 manuscript, and in the m3/m3e outputs, largely reflect "harvested vs reference" rather than "low vs high intensity among harvests". This bears directly on Objective 1, on the recovery-year tables (Objective 2), on ER_intensity, and on the mediation results.

---

## 7. Recommended improvements to the framework

In priority order.

1. **Add a reference indicator to every candidate** (all 25, M0 included, so M0 becomes "reference vs harvested"). Refit, then rerun the selection-inside-bootstrap. Expected cost: about 25 minutes for the fits and about 15 hours for 500 replicates.
   - Use a new run tag, for example `m4`, so m3 and m3e stay intact.
   - Re-evaluate the hypotheses as "does time or intensity matter **among harvested sites**?"
2. **Redefine the baseline as A,** the reference-level prediction: `reference = 1`, covariates at their means. Replace `ref_baseline()` and update the Methods text.
3. **Store baseline A per replicate in the chunks,** along with any other prediction targets. The chunks currently hold the curves and the time-averaged baseline only; A and B had to be rebuilt from the coefficients.
4. **Restrict or flag extrapolated regions:**
   - mark or drop the 0–20% bin (and the part of 20–40% below the 29.5% observed minimum);
   - start curves at 1 year, or shade 0–1 years;
   - consider bins based on the observed harvested range (for example quintiles of 29.5–99.4%).
5. **Recovery metric.** Once the indicator is in, report:
   - the first year the harvested curve reaches A;
   - if diversity overshoots (rises above A), the size and duration of the overshoot, and the return year.
6. **Choose the curve model with a pre-specified rule.** Prefer one structure fixed for all responses (Options 4 or 8 style), or an explicit switching rule (Option 7 or 9 style), over plurality rules (Options 1–3, 6), which split votes and pick unstable winners.
7. **Rerun the decision tables after step 1:** ER_intensity, the hypothesis weights for the total and mediated sets, mediation, and Objective 3. D1 and D2 may change.
8. **FRic stability:** rescale FRic (multiply by a constant before fitting), or check the fits with `allFit` before trusting the FRic rankings and SEs.
9. **Housekeeping:**
   - save summary objects for every curve approach to disk, not only in memory;
   - add CV for the estimation model (the writing plan's input gap);
   - in `ggplot`, never reference a loop variable inside `aes()` (it caused a wrong-baseline bug in one preview);
   - on Windows, write figures to new filenames when the old ones may be open (one write failed because a PNG was locked).

---

## 8. Caveats carried forward

- **FRic:** optimizers disagree by up to 2.7× in relative fixed-effect terms and about 1 logLik unit, and 54% of bootstrap FRic fits had convergence warnings. Wald SEs are implausibly small in some FRic fits.
- **All 18 flagged full-data models failed `allFit` agreement.** All converged with nAGQ = 0 and were kept in the weights under the m3e rule.
- **The CAS-FRI comparison is unbalanced** (D3).
- **Mediation attenuation is unstable** where the coefficient without VS is about zero (richness, shan, FDis).
- **The reference-indicator check covers two models on the full data only.**

---

## 9. Scratch files (temporary)

Scratchpad folder (session-specific; may be cleared):
`C:\Users\brendancasey\AppData\Local\Temp\claude\d--local-projects-active-harvestSeverity-birds\08635501-34d6-402e-a23b-fa1ce4144ece\scratchpad\`

Copy anything worth keeping into the project, for example `3_output/cjfm_revisions/figures/preview/`.

| Group | Files |
|---|---|
| Option panels (current baseline) | `option1_best_h1h2h3_raw_wins.png`, `option2_best_h2h3_raw_wins.png`, `option3_best_h2h3_wins_reassigned.png`, `option4_h2_lc_sp_fixed.png`, `option5_unconditional_total_set.png`, `option6_modal_no_vs.png`, `option7_h2_default_conditional.png`, `option7_h2_default_unconditional.png`, `option8_h2_lc_vs_sp_fixed.png`, `option9_h2_lc_vs_sp_h3_switch.png` |
| Option panels with baselines A, B, C | the same names with `_baselines.png`; values in `baselines_all_options.csv` |
| Extras | `extra_best_h1_within_hypothesis.png`, `extra_best_h2_within_hypothesis.png`, `extra_best_h3_within_hypothesis.png`, `extra_most_consistent_h2_all8.png` |
| Richness comparisons | `richness_conditional_vs_unconditional.png`, `richness_3panel_original_h2total_h2all.png`, `richness_4panel_plus_h3_lc_sp.png`, `richness_5panel_plus_best_h3.png` |
| Reference-indicator check, `H2_LC_SP` | `reference_indicator_check_panels_v2.png`, `reference_indicator_check_summary.csv`, `reference_indicator_check_crossings.csv` (`reference_indicator_check_panels.png` is the earlier version, without the original-method line on the right) |
| Reference-indicator check, `H2_LC_VS_SP` | `reference_indicator_check_panels_H2_LC_VS_SP.png`, `reference_indicator_check_summary_H2_LC_VS_SP.csv`, `reference_indicator_check_crossings_H2_LC_VS_SP.csv` |
| Superseded | `superseded_best_total_set_h2_baseline_bug.png` (wrong crossing-marker baseline) |
| Scripts | `mimic_original.R`, `unconditional_total.R`, `best_within_hyp.R`, `option4.R`, `option6.R`, `option7.R`, `option8_9.R`, `baselines_all.R`, `reference_indicator_check.R`, `reference_indicator_check_vs.R`, `ref_check.R`, `vote_split.R`, `trial_richness_3panel.R`, `side_by_side_richness.R`, `consistent_h2.R`, `best_h2_conditional.R` |

Related tracked files: `1_code/cjfm_revisions/outputs_map.md` (the m3/m3e output map) and the review packet `3_output/cjfm_revisions/tables/review_packet_m3e_2026-10-23.md`.
