# ---
# title: A priori candidate models for the CJFR revision
# author: Brendan Casey
# created: 2026-10-20
# inputs:
#   - 0_data/processed/for_models/
#     bd_cov_processed_scaled_filtered.rData
#   - 0_data/reference/m2/<resp>_m2_<date>.rData (published m2 fits,
#     read only, used by the regression check)
#   - 0_data/processed/spatial/bird/ss_xy.rData (station locations)
#   - 0_data/external/natural_regions_subregions_of_alberta/
#     natural_regions_subregions_of_alberta.shp (natural regions,
#     used to keep Boreal and Foothills stations only)
# outputs:
#   - v2 (Boreal and Foothills only): every output listed below is
#     written under 3_output/v2/. (The superseded v1 run, all
#     stations, is in the gitignored archive/.)
#   - 3_output/v2/models/cand_<resp>_m3_<date>.rds
#   - 3_output/v2/models/m3_formulas_<date>.rds
#   - 3_output/v2/tables/selection_<resp>_m3_<date>.csv
#   - 3_output/v2/tables/selection_all_m3_<date>.csv
#   - 3_output/v2/tables/
#     selection_rule_log_m3_<date>.csv
#   - 3_output/v2/tables/
#     hypothesis_tests_m3_<date>.csv
#   - 3_output/v2/tables/
#     regression_check_m2_<date>.csv
#   - 3_output/v2/tables/
#     checkpoint_summary_m3_<date>.md
#   - 3_output/v2/validation/
#     boot_sel_<resp>_reps<a>-<b>_m3_<run_id>.rds (bootstrap chunks)
#   - 3_output/v2/validation/
#     boot_sel_summary_m3_<run_id>.rds
#   - 3_output/v2/tables/boot_*_m3_<run_id>.csv
#   - 3_output/v2/figures/recovery_*_m3_<run_id>.png
#   - 3_output/v2/figures/per_equation/
#     recovery_<resp>_<model>_m3_<run_id>.png
#   - 3_output/v2/tables/cv_results_m3_<date>.csv
#   - 3_output/v2/tables/manuscript/: Tables 3, 4, 5,
#     S1, S2, CV and hypothesis-test tables (.csv + .md) and
#     manuscript_outputs_index_m3_<run_id>.md
#   - 3_output/v2/figures/manuscript/: Figures 1-4
#     (1 and 2 are copies of static files)
#   - 3_output/v2/tables/comparison/: m2 vs m3 tables
#   - 3_output/v2/logs/apriori_pipeline_<date>.log
#   - Reads (read only) the frozen m2 reference files
#     0_data/reference/m2/boot_ci_m2_2026-07-20.rData and
#     cv_results_m2_2026-07-07.rData, 3_output/v2/maps/
#     study_area_map.png and 4_writing/manuscript/static/
#     NBR_workflow.pdf
#   - m3e extension (Sections 12-17), all tagged _m3e_<m3e_date>:
#     - models/allfit_flagged_*.rds, convergence_verdicts_*.rds
#     - tables/: convergence_check, selection_all, selection_rule_log,
#       hypothesis_weights_total/_mediated (.csv + .md),
#       bestH2_total_selected, bestH2_variant_freq,
#       hypothesis_freq_total, bootstrap_failure_rates,
#       recovery_years_estimation/_H3/_unconditional/_bestH2_total,
#       compare_recovery_models (.csv + .md), mediation_VS,
#       intensity_effect, obj3_nbr_vs_categorical (.csv + .md),
#       obj3_class_counts, obj3_feasibility.md, review_packet.md
#     - figures/recovery_<resp>_estimation_*.png and _H3_*.png;
#       figures/check_bestH2/ (PNG per response + multipage PDF)
#     - tables/manuscript_m3e/ and figures/manuscript_m3e/
#   - Section 18: figures/manuscript_m3e/
#     recovery_curves_{taxonomic,functional,all}_<curve_model>_
#     m3e_<m3e_date> (.png and .pdf)
#   - Section 19 (m3f), all tagged _m3f_<m3f_date>:
#     - tables/: hypothesis_weights_full, interaction_check
#       (.csv + .md), bootstrap_failure_rates,
#       hypothesis_freq_unconditional, recovery_years_all,
#       coefficients_all, intensity_effect_with_without_VS,
#       cv_estimation
#     - tables/manuscript_m3f/: manuscript tables (.csv + .md) and
#       manuscript_outputs_index_m3f_<m3f_date>.md
#     - figures/manuscript_m3f/: recovery_curves_{taxonomic,
#       functional,all}_<curve_model>[_overlay], _all_H3_*,
#       _all_total_* (.png and .pdf)
#   - m3e also reads (read only) the CAS-FRI station table
#     0_data/processed/spatial/ss_xy_harvest_df.rData and sources
#     the function file 1_code/r/utils/casfri_rdnbr_blocks.R.
# notes:
#   - Replaces dredge-based selection of the published _m2 models
#     with an a priori candidate set (reviewer items 1, 7, 8, 10).
#     Data, filters, random effects, effort covariate (si_z) and
#     families are copied from the m2 script 6_validation.R
#     (archived) so m3 stays comparable with m2.
#   - Hypotheses: H1 succession only, H2 additive harvest intensity,
#     H3 intensity alters the recovery trajectory. Each is crossed
#     with every subset of three covariate groups (LC land cover,
#     VS vegetation structure, SP spatial), plus a base-only M0:
#     25 models per response, all fitted on identical rows.
#   - Selection: among eligible models with dAICc < 2, take the
#     fewest parameters; ties go to the lowest AICc. Eligible means
#     fitted; models with convergence warnings are kept but flagged
#     (include_flagged = TRUE, user decision 2026-10-20).
#   - Sections 7-9: selection-inside-bootstrap. Each replicate
#     resamples whole harvest blocks, refits all 25 candidates,
#     reruns the selection rule, and stores per-equation
#     coefficients, curves and convergence years. Summaries give
#     selection frequencies, unconditional curves (from each
#     replicate's selected model) and per-equation CIs from the same
#     fits. Chunks are saved as they finish so a run can resume.
#   - Run `Rscript <script> test` for a 5-replicate timing run
#     (run id "timing_test"), or `Rscript <script> tables` to
#     rebuild summaries, figures and tables from saved outputs.
#   - Section 10 cross-validates the selected models; Section 11
#     writes every manuscript table and figure plus m2 vs m3
#     comparisons. Nothing is written outside 3_output/v2/.
#   - v2 drops stations outside the Boreal and Foothills natural
#     regions (mainly Rocky Mountain) before any modelling, so every
#     model, bootstrap and table uses the same subset. Covariates
#     keep the scaling from the full data set (a linear shift that
#     changes intercepts, not fits); si_z is re-standardized on the
#     subset as before. Checks tied to the full data set are off
#     (full_data_checks = FALSE): the m2 regression check (Section
#     6) is skipped, since subset refits cannot reproduce the
#     published full-data m2 fits, and the Phase 0 row counts per
#     response (expected_rows) are not asserted. The checkpoint
#     summary reports the regression check as not applicable, and
#     no regression_check_m2 table is written.
#   - Sections 12-17 (m3e): allFit convergence check of flagged
#     fits; hypothesis weights within the total set (no vegetation
#     structure, VS) and the mediated set (with VS); recovery curves
#     from the pre-specified estimation model (H2_LC_SP), its H3
#     alternative, the best H2 without VS (re-selected in each
#     replicate) and unconditional total-set curves, all from the
#     saved bootstrap chunks; mediation of the RdNBR effect by VS;
#     an Objective 3 comparison with CAS-FRI classes; candidate
#     manuscript items and a review packet. `Rscript <script> m3e`
#     runs these from saved m3 outputs without rewriting them.
#   - Section 18 draws recovery curves from one model fixed for every
#     response (`curve_model`, default H2_LC_VS_SP). A fixed,
#     pre-specified model is easier to defend than each response's
#     bootstrap winner, whose choice changed curve shapes and
#     recovery years. H2_LC_VS_SP won the H2/H3-only competition for
#     5 of 6 responses, and H3_LC_VS_SP was never >= 2 AICc better
#     (-0.56 to -3.66). `Rscript <script> curvefig` builds only this
#     figure.
#   - Section 19 (m3f) writes the manuscript outputs for the fixed
#     curve model: hypothesis weights over all 25 models, the
#     interaction check, recovery years from the curve model and
#     three sensitivity approaches (its H3 form, H2_LC_SP without
#     VS, and unconditional selection over all 25 models),
#     coefficients, the intensity effect with and without VS,
#     grouped CV of the curve model, and the supplementary tables.
#     All are summarized from saved outputs; only the CV refits.
#     `Rscript <script> m3f` runs only this section.
#   - m3e assumptions: allFit agreement uses relative differences
#     with a 0.01 denominator floor; bootstrap failure means a fit
#     error, with convergence warnings reported separately; the
#     nAGQ = 0 refit only decides whether a flagged model stays in
#     the weights (its likelihood is not used).
#   - Run from the project root: Rscript
#     1_code/r/04_01_apriori_models_pipeline.R
# ---

# Helper: section banner ----
# Print section start and end timestamps (as in 6_validation.R).
n_sections <- 20L
section_msg <- function(n, title, phase = c("START", "DONE")) {
  phase <- match.arg(phase)
  cat(sprintf(
    "\n===== [%d/%d] %s :: %s (%s) =====\n",
    n,
    n_sections,
    title,
    phase,
    format(Sys.time(), "%H:%M:%S")
  ))
}

# 1. Setup ----

## 1.1 Load packages ----
# Load packages used for wrangling and model fitting.
library(dplyr) # data manipulation (version: 1.1.4)
library(tidyr) # complete cases and reshaping (version: 1.3.1)
library(purrr) # iteration over responses and models (version: 1.0.4)
library(tibble) # tidy tables (version: 3.2.1)
library(lme4) # mixed-effects models (version: 1.1.37)
library(MuMIn) # AICc and R2 for GLMMs (version: 1.48.11)
library(ggplot2) # recovery figures (version: 4.0.3)
library(patchwork) # multipanel figures (version: 1.3.2)
library(parallel) # bootstrap workers (base R 4.5.0)
library(sf) # CAS-FRI spatial joins, Section 15 (version: 1.1.2)
# r2glmm (version: 0.1.3) is called as r2glmm::r2beta() in Section
# 11 for semi-partial R2, matching 7_visualize_results.Rmd.

## 1.2 Output folders and log ----
# All revision outputs live under one root so published results in
# 3_output/ are never touched.
model_tag <- "m3"
# Date stamp of this analysis run, fixed so reruns reuse its saved
# candidate fits and bootstrap chunks instead of refitting.
run_date <- as.Date("2026-10-20")
# v2: Boreal and Foothills stations only (see 1.4).
out_version <- "v2"
out_dir <- file.path("3_output", out_version)
out_sub <- c("models", "tables", "validation", "figures", "logs")
for (s in out_sub) {
  dir.create(file.path(out_dir, s),
    showWarnings = FALSE,
    recursive = TRUE
  )
}
out_path <- function(sub, stem, ext, tag = model_tag) {
  file.path(out_dir, sub, paste0(stem, "_", tag, "_", run_date, ext))
}
# Timestamped so a rerun never overwrites an earlier log.
log_file <- file.path(
  out_dir, "logs",
  paste0(
    "apriori_pipeline_", format(Sys.time(), "%Y-%m-%d_%H%M"),
    ".log"
  )
)
sink(log_file, split = TRUE)

section_msg(1, "Setup", "START")

## 1.3 Import data ----
# Same data object and count filter as 5_GLMMs.Rmd and
# 6_validation.R; n_count is visits per station-year.
data_file <- file.path(
  "0_data",
  "processed",
  "for_models",
  "bd_cov_processed_scaled_filtered.rData"
)
load(data_file)
data <- bd_cov_processed_scaled_filtered %>%
  dplyr::filter(n_count <= 5)
cat("  rows after n_count <= 5:", nrow(data), "\n")

## 1.4 Restrict to Boreal and Foothills ----
# Drop stations outside the Boreal and Foothills natural regions
# (mainly Rocky Mountain), whose succession and harvest regimes
# differ. Filtering here, before any scaling of effort or model
# fitting, keeps every candidate, bootstrap and CV on one subset.
# Stations with no region match (outside the polygons) are dropped.
study_regions <- c("Boreal", "Foothills")
xy_file <- "0_data/processed/spatial/bird/ss_xy.rData"
regions_file <- paste0(
  "0_data/external/natural_regions_subregions_of_alberta/",
  "natural_regions_subregions_of_alberta.shp"
)
stopifnot(file.exists(xy_file), file.exists(regions_file))
xy_env <- new.env()
load(xy_file, envir = xy_env) # ss_xy
nat_regions <- sf::st_read(regions_file, quiet = TRUE)
station_region <- xy_env$ss_xy %>%
  ungroup() %>%
  distinct(SS, geometry) %>%
  filter(SS %in% data$SS) %>%
  sf::st_transform(sf::st_crs(nat_regions)) %>%
  sf::st_join(nat_regions["NRNAME"]) %>%
  sf::st_drop_geometry() %>%
  distinct(SS, region = NRNAME)
# A station on a region boundary can match two polygons; it must
# fall wholly in the study regions to be kept.
station_keep <- station_region %>%
  group_by(SS) %>%
  summarise(
    keep = all(!is.na(region) & region %in% study_regions),
    .groups = "drop"
  )
cat("  stations by natural region:\n")
print(table(station_region$region, useNA = "ifany"))
n_before <- nrow(data)
data <- data %>%
  dplyr::filter(SS %in% station_keep$SS[station_keep$keep])
cat(
  "  rows after region filter (",
  paste(study_regions, collapse = ", "), "):", nrow(data),
  "of", n_before, "\n"
)
stopifnot(nrow(data) > 0)
rm(xy_env)
section_msg(1, "Setup", "DONE")

# 2. Parameters and run controls ----
section_msg(2, "Parameters & run controls", "START")
# Standardize effort, record scaling for later back-transformation,
# and define the a priori model components.

## 2.1 Preprocessing (copied from 6_validation.R) ----
effort_var <- "sampling_intensity"
data <- data %>%
  mutate(si_z = as.numeric(scale(.data[[effort_var]])))

# Store scale attributes, then coerce matrix-columns to numeric.
sc_center <- function(x) as.numeric(attr(x, "scaled:center"))
sc_scale <- function(x) as.numeric(attr(x, "scaled:scale"))
scale_attrs <- list(
  ss_dst_timelag_nbr = c(
    center = sc_center(data$ss_dst_timelag_nbr),
    scale = sc_scale(data$ss_dst_timelag_nbr)
  ),
  dNBR_perc = c(
    center = sc_center(data$dNBR_perc),
    scale = sc_scale(data$dNBR_perc)
  )
)
data <- data %>%
  mutate(across(
    where(~ is.matrix(.x) && ncol(.x) == 1L),
    as.numeric
  ))

## 2.2 Run controls ----
# FALSE loads the most recent saved output instead of refitting.
run_selection <- TRUE # Sections 4-5: fit candidates, select, test
run_regression_check <- TRUE # Section 6: m2 vs published objects
# FALSE turns off checks tied to the full data set: Section 6 is
# skipped and the Phase 0 row counts (expected_rows) are not
# asserted. The published m2 fits and those counts used all
# stations, so the v2 Boreal and Foothills subset (1.4) cannot
# match them. Set TRUE again for full-data runs.
full_data_checks <- FALSE
# Reuse candidate fits saved earlier today (cheap reruns of 4-6).
reuse_fits <- TRUE
run_cv <- TRUE # Section 10: grouped CV of the selected models
k_folds <- 10 # grouped CV folds (folds are groups of blocks)

# Pinned m2 outputs (read only) for the m2 vs m3 comparison; these
# pair with manuscript_results_validation_2026-07-20.md.
m2_boot_file <- "0_data/reference/m2/boot_ci_m2_2026-07-20.rData"
m2_cv_file <- "0_data/reference/m2/cv_results_m2_2026-07-07.rData"
# Static manuscript figures copied in so every figure sits in one
# folder (Figure 1 map, Figure 2 NBR workflow).
static_figs <- c(
  figure1_study_area_map.png =
    "3_output/v2/maps/study_area_map.png",
  figure2_nbr_workflow.pdf =
    "4_writing/manuscript/static/NBR_workflow.pdf"
)

## 2.3 A priori model components ----
harvest_terms <- list(
  H1 = "poly(ss_dst_timelag_nbr, 2, raw = TRUE)",
  H2 = "poly(ss_dst_timelag_nbr, 2, raw = TRUE) + dNBR_perc",
  H3 = "poly(ss_dst_timelag_nbr, 2, raw = TRUE) * dNBR_perc"
)
group_vars <- list(
  LC = c("Coniferous", "Mixedwood", "Exposed_Barren_land", "Water"),
  VS = c("canopy_standard_deviation", "Shrubs", "Herbs"),
  SP = c("lat", "dist_to_edge")
)
base_terms <- c("si_z", "(1 | HFI_ID/survey_year)")

# Every subset of the groups, in the fixed order LC, VS, SP.
habitat_name <- function(g) {
  if (length(g)) paste(g, collapse = "_") else "none"
}
habitat_sets <- c(
  list(character(0)),
  unlist(
    lapply(
      seq_along(group_vars),
      function(k) combn(names(group_vars), k, simplify = FALSE)
    ),
    recursive = FALSE
  )
)
names(habitat_sets) <- vapply(habitat_sets, habitat_name, "")

# Variables used by any candidate; complete cases are taken on these.
candidate_vars <- unique(c(
  "ss_dst_timelag_nbr", "dNBR_perc", unlist(group_vars),
  "si_z", "HFI_ID", "survey_year"
))

# Rows per response from the Phase 0 recon (full data); asserted
# in fit_set() only when full_data_checks is TRUE (C5).
expected_rows <- c(
  richness = 3054, shan = 2941, FRic = 2810,
  FEve = 2810, FDiv = 2810, FDis = 2941
)

# Stop-and-ask thresholds from the plan.
max_failed_fits <- 4 # of 25 candidates per response
daicc_threshold <- 2
# Rank fits with convergence warnings (flagged, not dropped).
include_flagged <- TRUE

## 2.4 Bootstrap controls ----
# Selection-inside-bootstrap (Sections 7-9).
run_boot_sel <- TRUE # FALSE summarizes existing chunks only
group_var <- "HFI_ID" # resampling unit: whole harvest blocks
n_boot_sel <- 500 # replicates per response
boot_chunk <- 100 # replicates per saved chunk (5 rounds of 20)
n_workers <- 20 # leaves 4 of 24 cores free
boot_seed <- 2026 # per-replicate seeds derive from this
# Run id in chunk names; set to a fixed string to resume a run that
# started on an earlier day.
boot_run_id <- as.character(run_date)
timelag_grid <- seq(0, 25, by = 0.5) # yr since harvest, curves
# Severity bins match 6_validation.R and 8_community_ordination.R.
dnbr_levels <- c(10, 30, 50, 70, 90) # dNBR midpoints (%)
dnbr_labels <- c("0-20", "20-40", "40-60", "60-80", "80-100")
si_z_ref <- 0 # effort at full-data mean for curves

# `Rscript <script> test` runs a 5-replicate timing test.
if ("test" %in% commandArgs(trailingOnly = TRUE)) {
  n_boot_sel <- 5
  boot_chunk <- 5
  boot_run_id <- "timing_test"
}
## 2.5 Extension controls (m3e) ----
# Total-effect hypotheses, pre-specified estimation models and
# bootstrap curves (Sections 12-17). Outputs carry the m3e tag and
# never overwrite m3 outputs.
run_m3e <- TRUE
write_m3 <- TRUE # FALSE skips rewriting m3 outputs (Sections 5-11)
m3e_tag <- "m3e"
# Date stamp of the m3e run, fixed so reruns reuse its allFit cache.
m3e_date <- as.Date("2026-10-23")
estimation_model <- "H2_LC_SP" # main
alt_estimation_model <- "H3_LC_SP"
sensitivity_set <- c("H2_none", "H2_LC", "H2_SP", "H2_LC_SP")
mediated_model <- "H2_LC_VS_SP"
# Vegetation structure is partly caused by harvest, so candidates
# containing it form the "mediated" set; the rest are "total".
mediator_group <- "VS"
# allFit agreement thresholds; relative differences use a floor on
# the denominator so near-zero estimates do not inflate them.
allfit_fixef_tol <- 1e-3
allfit_rel_floor <- 0.01
allfit_loglik_tol <- 0.01
max_boot_fail <- 0.05 # stop if fit errors exceed this share
nbr_step <- 0.10 # 10 percentage points of RdNBR for effect sizes

# CAS-FRI inputs for the Objective 3 comparison (read only).
casfri_util <- "1_code/r/utils/casfri_rdnbr_blocks.R"
casfri_file <- paste0(
  "0_data/processed/spatial/",
  "ss_xy_harvest_df.rData"
)
# xy_file and regions_file are defined in 1.4.
casfri_classes <- c(
  "25" = "1\u201325", "50" = "26\u201350", "75" = "51\u201375",
  "95" = "76\u201395", "100" = "96\u2013100"
)
casfri_regions <- study_regions # same subset as the models (1.4)
min_class_areas <- 10 # flag classes with fewer harvest areas

## 2.6 Fixed-model recovery figure ----
# One pre-specified model for every response (see the header
# notes), drawn from the saved bootstrap chunks in Section 18.
run_curve_fig <- TRUE
curve_model <- "H2_LC_VS_SP"

## 2.7 Fixed curve-model outputs (m3f) ----
# Manuscript outputs for `curve_model` (Section 19), summarized from
# saved outputs. Outputs carry the m3f tag and never overwrite m3 or
# m3e outputs.
run_m3f <- TRUE
run_cv_m3f <- TRUE # FALSE loads the saved m3f CV instead
m3f_tag <- "m3f"
# Date stamp of the m3f outputs, fixed so reruns overwrite them.
m3f_date <- as.Date("2026-10-24")
# Curve model and its sensitivity models, by approach name.
m3f_models <- c(
  main = curve_model,
  H3 = sub("^H2", "H3", curve_model),
  noVS = "H2_LC_SP"
)
# ER_intensity thresholds for the support labels: ER > e (a
# difference of 2 AICc units) is support, ER >= 1 weak support.
er_supported <- exp(1)
er_weak <- 1

# `Rscript <script> tables` rebuilds summaries, figures and tables
# from saved outputs without refitting the bootstrap, CV or the
# regression check.
if ("tables" %in% commandArgs(trailingOnly = TRUE)) {
  run_boot_sel <- FALSE
  run_cv <- FALSE
  run_cv_m3f <- FALSE
  run_regression_check <- FALSE
}
# `Rscript <script> m3e` runs only the extension (Sections 12-17)
# from saved m3 outputs, writing nothing with the m3 tag.
if ("m3e" %in% commandArgs(trailingOnly = TRUE)) {
  run_selection <- FALSE
  run_regression_check <- FALSE
  run_boot_sel <- FALSE
  run_cv <- FALSE
  write_m3 <- FALSE
  run_m3f <- FALSE
}
# `Rscript <script> curvefig` builds only the Section 18 figure from
# saved outputs, writing nothing else.
if ("curvefig" %in% commandArgs(trailingOnly = TRUE)) {
  run_selection <- FALSE
  run_regression_check <- FALSE
  run_boot_sel <- FALSE
  run_cv <- FALSE
  write_m3 <- FALSE
  run_m3e <- FALSE
  run_m3f <- FALSE
}
# `Rscript <script> m3f` runs only Section 19 from saved m3 and m3e
# outputs, writing nothing with the m3 or m3e tags.
if ("m3f" %in% commandArgs(trailingOnly = TRUE)) {
  run_selection <- FALSE
  run_regression_check <- FALSE
  run_boot_sel <- FALSE
  run_cv <- FALSE
  write_m3 <- FALSE
  run_m3e <- FALSE
  run_curve_fig <- FALSE
}

# Published m2 objects (read only) for the regression check.
published_m2 <- c(
  richness = "0_data/reference/m2/richness_m2_2023-04-25.rData",
  shan = "0_data/reference/m2/shan_m2_2023-04-21.rData",
  FRic = "0_data/reference/m2/FRic_m2_2023-04-21.rData",
  FEve = "0_data/reference/m2/FEve_m2_2023-04-21.rData",
  FDiv = "0_data/reference/m2/FDiv_m2_2023-04-21.rData",
  FDis = "0_data/reference/m2/FDis_m2_2023-04-21.rData"
)
section_msg(2, "Parameters & run controls", "DONE")

# 3. Response registry and helpers ----
section_msg(3, "Response registry & helpers", "START")
# Registry and m2 formulas copied from 6_validation.R; fitting and
# selection helpers are new.

## 3.1 Response registry and m2 formulas ----
# _m2 formulas from 5_GLMMs.Rmd with si_z replacing scale().
m2_formulas <- list(
  richness = richness ~
    poly(ss_dst_timelag_nbr, 2, raw = TRUE) *
    dNBR_perc +
    Exposed_Barren_land +
    Herbs +
    Shrubs +
    Water +
    canopy_standard_deviation +
    si_z +
    (1 | HFI_ID / survey_year),
  shan = shan ~
    poly(ss_dst_timelag_nbr, 2, raw = TRUE) +
    poly(dNBR_perc, 2) +
    Shrubs +
    Exposed_Barren_land +
    Water +
    canopy_standard_deviation +
    si_z +
    (1 | HFI_ID / survey_year),
  FRic = FRic ~
    poly(ss_dst_timelag_nbr, 2, raw = TRUE) *
    dNBR_perc +
    Herbs +
    Water +
    Shrubs +
    si_z +
    (1 | HFI_ID / survey_year),
  FEve = FEve ~
    poly(ss_dst_timelag_nbr, 2, raw = TRUE):dNBR_perc +
    canopy_standard_deviation +
    Shrubs +
    Water +
    si_z +
    (1 | HFI_ID / survey_year),
  FDiv = FDiv ~
    ss_dst_timelag_nbr *
    dNBR_perc +
    dist_to_edge +
    Shrubs +
    canopy_standard_deviation +
    si_z +
    (1 | HFI_ID / survey_year),
  FDis = FDis ~
    poly(ss_dst_timelag_nbr, 2, raw = TRUE) +
    dNBR_perc +
    dist_to_edge +
    Exposed_Barren_land +
    si_z +
    (1 | HFI_ID / survey_year)
)

responses <- tribble(
  ~resp, ~family, ~positive,
  "richness", "poisson", FALSE,
  "shan", "Gamma(link=log)", TRUE,
  "FRic", "Gamma(link=log)", TRUE,
  "FEve", "Gamma(link=log)", TRUE,
  "FDiv", "Gamma(link=log)", TRUE,
  "FDis", "Gamma(link=log)", TRUE
)

#' Get the GLMM family for a response
#'
#' @param resp character. Response name in `responses`.
#' @return A `family` object.
#'
#' @example
#' get_family("shan")
get_family <- function(resp) {
  fam <- responses$family[responses$resp == resp]
  stopifnot(length(fam) == 1)
  eval(parse(text = fam))
}

## 3.2 Data preparation ----

#' Filter rows for one response (copied from 6_validation.R)
#'
#' Drops missing responses and harvest areas, and enforces
#' positivity for Gamma responses.
#'
#' @param resp character. Response name.
#' @param positive logical. Keep only values > 0.
#' @return data.frame of modelling rows.
#'
#' @example
#' d <- prep_data("shan", TRUE)
prep_data <- function(resp, positive) {
  d <- data %>%
    dplyr::filter(!is.na(.data[[resp]]), !is.na(area))
  if (positive) {
    d <- d %>% dplyr::filter(.data[[resp]] > 0)
  }
  d
}

#' Filter rows for the a priori candidate set
#'
#' Applies `prep_data()`, then keeps complete cases on every
#' candidate variable so all candidates share identical rows (AICc
#' is only comparable across models fitted to the same data).
#'
#' @param resp character. Response name.
#' @param positive logical. Keep only values > 0.
#' @return data.frame with attribute `rows_dropped`.
#'
#' @example
#' d <- prep_data_apriori("FRic", TRUE)
#' attr(d, "rows_dropped")
prep_data_apriori <- function(resp, positive) {
  d0 <- prep_data(resp, positive)
  d <- tidyr::drop_na(d0, dplyr::all_of(candidate_vars))
  attr(d, "rows_dropped") <- nrow(d0) - nrow(d)
  d
}

## 3.3 Candidate set ----

#' Build the a priori candidate formulas for one response
#'
#' @param resp character. Response name.
#' @return tibble with columns `model`, `hypothesis`, `habitat` and
#'   `formula` (list of formulas), one row per candidate.
#'
#' @example
#' cands <- build_candidates("richness")
#' cands$model
build_candidates <- function(resp) {
  make_formula <- function(terms) {
    as.formula(
      paste(resp, "~", paste(terms, collapse = " + ")),
      env = globalenv()
    )
  }
  grid <- tidyr::expand_grid(
    hypothesis = names(harvest_terms),
    habitat = names(habitat_sets)
  )
  cands <- grid %>%
    mutate(
      model = paste(hypothesis, habitat, sep = "_"),
      formula = purrr::map2(hypothesis, habitat, function(h, g) {
        make_formula(c(
          harvest_terms[[h]],
          unlist(group_vars[habitat_sets[[g]]]),
          base_terms
        ))
      })
    )
  m0 <- tibble(
    hypothesis = "M0",
    habitat = "none",
    model = "M0",
    formula = list(make_formula(base_terms))
  )
  bind_rows(m0, cands) %>%
    select(model, hypothesis, habitat, formula)
}

## 3.4 Model fitting ----

#' Fit one GLMM and record convergence diagnostics
#'
#' Uses the same `glmer` call as `fit_m2()` in 6_validation.R.
#' Warnings are captured rather than printed; a fit counts as
#' non-converged when lme4 or a warning reports a convergence
#' problem. With `retry = TRUE`, a failed or non-converged bobyqa
#' fit is refitted once with Nelder_Mead; if that also fails, the
#' flagged bobyqa result is kept.
#'
#' @param formula formula. Model formula.
#' @param data data.frame. Modelling rows.
#' @param family family. GLMM family.
#' @param retry logical. Retry with Nelder_Mead on failure.
#' @param nagq integer. Adaptive Gauss-Hermite points (0 or 1).
#' @param maxfun numeric. Maximum optimizer function evaluations.
#' @return list: `model` (glmerMod or NULL), `converged`,
#'   `singular`, `optimizer`, `warnings`, `error`.
#'
#' @example
#' d <- prep_data_apriori("richness", FALSE)
#' f <- fit_model(m2_formulas$richness, d, poisson())
#' f$converged
fit_model <- function(formula, data, family, retry = TRUE,
                      nagq = 1L, maxfun = 1e9) {
  fit_once <- function(optimizer) {
    warns <- character(0)
    fit <- withCallingHandlers(
      tryCatch(
        lme4::glmer(
          formula,
          data = data,
          family = family,
          na.action = na.fail,
          nAGQ = nagq,
          control = lme4::glmerControl(
            optimizer = optimizer,
            optCtrl = list(maxfun = maxfun)
          )
        ),
        error = function(e) e
      ),
      warning = function(w) {
        warns <<- c(warns, conditionMessage(w))
        invokeRestart("muffleWarning")
      },
      # Singular-fit notes are messages; isSingular() records them.
      message = function(m) invokeRestart("muffleMessage")
    )
    if (inherits(fit, "error")) {
      return(list(
        model = NULL,
        converged = FALSE,
        singular = NA,
        optimizer = optimizer,
        warnings = paste(warns, collapse = " | "),
        error = conditionMessage(fit)
      ))
    }
    msgs <- unique(c(fit@optinfo$conv$lme4$messages, warns))
    list(
      model = fit,
      converged = !any(grepl("converge", msgs, ignore.case = TRUE)),
      singular = lme4::isSingular(fit),
      optimizer = optimizer,
      warnings = paste(msgs, collapse = " | "),
      error = NA_character_
    )
  }

  res <- fit_once("bobyqa")
  if (retry && !res$converged) {
    res_nm <- fit_once("Nelder_Mead")
    if (res_nm$converged) {
      res <- res_nm
    }
  }
  res
}

#' Summarize a fitted candidate
#'
#' Marginal and conditional R2 use the first row of
#' `MuMIn::r.squaredGLMM()` (as in 5_GLMMs.Rmd), with an explicit
#' intercept-only null model fitted on the same rows; MuMIn would
#' otherwise refit the null by evaluating the call's `data` symbol,
#' which could resolve to the wrong data frame.
#'
#' @param fit list. Output of `fit_model()`.
#' @param null_model glmerMod. Intercept + random-effect null model.
#' @return One-row tibble of fit statistics.
#'
#' @example
#' model_stats(fit, null_fit$model)
model_stats <- function(fit, null_model) {
  m <- fit$model
  if (is.null(m)) {
    return(tibble(
      df = NA_real_, logLik = NA_real_, AICc = NA_real_,
      R2m = NA_real_, R2c = NA_real_, r2_method = NA_character_,
      n_obs = NA_integer_
    ))
  }
  r2 <- tryCatch(
    suppressWarnings(MuMIn::r.squaredGLMM(m, null = null_model)),
    error = function(e) NULL
  )
  ll <- logLik(m)
  tibble(
    df = attr(ll, "df"),
    logLik = as.numeric(ll),
    AICc = MuMIn::AICc(m),
    R2m = if (is.null(r2)) NA_real_ else r2[1, "R2m"],
    R2c = if (is.null(r2)) NA_real_ else r2[1, "R2c"],
    r2_method = if (is.null(r2)) NA_character_ else rownames(r2)[1],
    n_obs = nobs(m)
  )
}

#' Fit and summarize all candidates for one response
#'
#' Saves the fitted list to `models/cand_<resp>_m3_<date>.rds`.
#' When `reuse_fits` is TRUE and that file exists, it is loaded
#' instead of refitting.
#'
#' @param resp character. Response name.
#' @param positive logical. Gamma positivity filter.
#' @return list: `table` (selection rows) and `fits`.
#'
#' @example
#' out <- fit_set("richness", FALSE)
#' out$table
fit_set <- function(resp, positive) {
  cand_file <- out_path("models", paste0("cand_", resp), ".rds")
  d <- prep_data_apriori(resp, positive)
  cat(sprintf(
    "  %s: %d rows (%d dropped by complete cases)\n",
    resp, nrow(d), attr(d, "rows_dropped")
  ))
  stopifnot(
    attr(d, "rows_dropped") == 0,
    !full_data_checks || nrow(d) == expected_rows[[resp]]
  )

  if (reuse_fits && file.exists(cand_file)) {
    cat("    reusing", cand_file, "\n")
    saved <- readRDS(cand_file)
    cands <- saved$cands
    fits <- saved$fits
    null_fit <- saved$null_fit
  } else {
    fam <- get_family(resp)
    cands <- build_candidates(resp)
    stopifnot(
      nrow(cands) == 25,
      !anyDuplicated(cands$model)
    )
    null_fit <- fit_model(
      as.formula(
        paste(resp, "~ 1 + (1 | HFI_ID/survey_year)"),
        env = globalenv()
      ),
      d,
      fam
    )
    stopifnot(!is.null(null_fit$model))
    fits <- purrr::map2(cands$formula, cands$model, function(f, nm) {
      t0 <- Sys.time()
      res <- fit_model(f, d, fam)
      cat(sprintf(
        "    %-12s converged=%-5s singular=%-5s %s (%.0fs)\n",
        nm, res$converged, res$singular, res$optimizer,
        as.numeric(difftime(Sys.time(), t0, units = "secs"))
      ))
      res
    })
    names(fits) <- cands$model
    saveRDS(
      list(cands = cands, fits = fits, null_fit = null_fit),
      cand_file
    )
  }

  stats <- purrr::map_dfr(fits, model_stats,
    null_model = null_fit$model
  )
  tab <- cands %>%
    select(model, hypothesis, habitat) %>%
    bind_cols(stats) %>%
    mutate(
      response = resp,
      converged = purrr::map_lgl(fits, "converged"),
      singular = purrr::map_lgl(fits, "singular"),
      optimizer_used = purrr::map_chr(fits, "optimizer"),
      warnings = purrr::map_chr(fits, "warnings"),
      error = purrr::map_chr(fits, "error"),
      .before = 1
    )
  list(table = tab, fits = fits)
}

## 3.5 Selection ----

#' Rank candidates by AICc and apply the selection rule
#'
#' dAICc and Akaike weights are computed among eligible models:
#' every fitted model when `include_flagged` is TRUE, otherwise
#' converged models only. The selected model is the one with the
#' fewest parameters among those with dAICc < 2; ties go to the
#' lowest AICc.
#'
#' @param tab tibble. Needs `model`, `df`, `AICc`, `converged`.
#' @param flagged_ok logical. Rank fits with convergence warnings.
#' @return The ranked tibble with logical `eligible`, `in_top_set`
#'   (dAICc < 2) and `selected` columns.
#'
#' @example
#' ranked <- rank_and_select(out$table)
rank_and_select <- function(tab, flagged_ok = include_flagged) {
  ok <- !is.na(tab$AICc) & (flagged_ok | tab$converged)
  stopifnot(any(ok))
  best_aicc <- min(tab$AICc[ok])
  ranked <- tab %>%
    mutate(
      eligible = ok,
      dAICc = if_else(ok, AICc - best_aicc, NA_real_),
      weight = exp(-dAICc / 2) / sum(exp(-dAICc / 2), na.rm = TRUE),
      in_top_set = !is.na(dAICc) & dAICc < daicc_threshold
    ) %>%
    arrange(is.na(dAICc), dAICc)
  chosen <- ranked %>%
    filter(in_top_set) %>%
    arrange(df, AICc) %>%
    slice(1) %>%
    pull(model)
  ranked %>% mutate(selected = model == chosen)
}

## 3.6 Hypothesis tests ----

#' Likelihood-ratio comparison of two fitted candidates
#'
#' Uses the stored log-likelihoods (both models are fitted by ML on
#' identical rows), so no refit is needed.
#'
#' @param tab tibble. Ranked selection table for one response.
#' @param full character. Name of the larger model.
#' @param reduced character. Name of the nested smaller model.
#' @param test character. Label for the comparison.
#' @return One-row tibble. `dAICc` is AICc(reduced) - AICc(full),
#'   so positive values favour the full model; `dR2m` is
#'   R2m(full) - R2m(reduced).
#'
#' @example
#' lrt_row(ranked, "H3_LC", "H2_LC", "retention")
lrt_row <- function(tab, full, reduced, test) {
  f <- tab[tab$model == full, ]
  r <- tab[tab$model == reduced, ]
  stopifnot(nrow(f) == 1, nrow(r) == 1)
  chisq <- 2 * (f$logLik - r$logLik)
  df_diff <- f$df - r$df
  tibble(
    response = f$response,
    test = test,
    model_full = full,
    model_reduced = reduced,
    df_diff = df_diff,
    chisq = chisq,
    p_value = pchisq(chisq, df_diff, lower.tail = FALSE),
    dAICc = r$AICc - f$AICc,
    dR2m = f$R2m - r$R2m,
    both_converged = f$converged & r$converged
  )
}

#' Run the hypothesis tests for the selected model
#'
#' Retention: H3 vs H2 with the selected model's groups. Intensity:
#' the selected model vs H1 with the same groups. Group drops: the
#' selected model vs the same model without each of its groups.
#' Every comparison model is already in the candidate set.
#'
#' @param tab tibble. Ranked selection table for one response.
#' @return tibble of tests (empty when M0 is selected).
#'
#' @example
#' hypothesis_tests(ranked)
hypothesis_tests <- function(tab) {
  sel <- tab[tab$selected, ]
  if (sel$hypothesis == "M0") {
    return(tibble())
  }
  h <- sel$hypothesis
  g <- habitat_sets[[sel$habitat]]
  tests <- list(lrt_row(
    tab,
    paste0("H3_", sel$habitat),
    paste0("H2_", sel$habitat),
    "retention (H3 vs H2)"
  ))
  if (h != "H1") {
    tests <- c(tests, list(lrt_row(
      tab,
      sel$model,
      paste0("H1_", sel$habitat),
      "intensity (drop dNBR_perc terms)"
    )))
  }
  for (grp in g) {
    tests <- c(tests, list(lrt_row(
      tab,
      sel$model,
      paste0(h, "_", habitat_name(setdiff(g, grp))),
      paste0("drop group ", grp)
    )))
  }
  bind_rows(tests)
}

## 3.7 Output helpers ----

#' Format a data frame as a GitHub markdown table
#'
#' Copied from 6_validation.R Section 9.
#'
#' @param df data.frame. Table to format.
#' @param digits integer. Decimal places for non-integer numbers.
#' @return character vector of markdown lines.
#'
#' @example
#' md_tab(head(mtcars))
md_tab <- function(df, digits = 3) {
  if (is.null(df) || nrow(df) == 0) {
    return("_(no rows)_")
  }
  fmt <- function(x) {
    if (is.numeric(x)) {
      nn <- x[!is.na(x)]
      if (length(nn) && all(nn == round(nn))) {
        formatC(x, format = "d")
      } else {
        formatC(x, digits = digits, format = "f")
      }
    } else {
      as.character(x)
    }
  }
  body <- as.data.frame(lapply(df, fmt), stringsAsFactors = FALSE)
  cols <- colnames(df)
  c(
    paste0("| ", paste(cols, collapse = " | "), " |"),
    paste0(
      "| ",
      paste(rep("---", length(cols)), collapse = " | "),
      " |"
    ),
    vapply(
      seq_len(nrow(body)),
      function(i) {
        paste0("| ", paste(body[i, ], collapse = " | "), " |")
      },
      character(1)
    )
  )
}

#' Load the first object stored in an .rData file
#'
#' @param file character. Path to an .rData file.
#' @return The stored object.
#'
#' @example
#' m <- load_obj("0_data/reference/m2/shan_m2_2023-04-21.rData")
load_obj <- function(file) {
  e <- new.env()
  nm <- load(file, envir = e)
  get(nm[1], envir = e)
}

#' Find the most recent saved output matching a pattern
#'
#' @param sub character. Subfolder of `out_dir`.
#' @param pattern character. Regular expression for file names.
#' @return Path to the newest match; stops if none exists.
#'
#' @example
#' latest_output("models", "^m3_formulas_.*\\.rds$")
latest_output <- function(sub, pattern) {
  hits <- sort(list.files(
    file.path(out_dir, sub),
    pattern = pattern, full.names = TRUE
  ))
  if (!length(hits)) {
    stop("No saved output in ", sub, " matching ", pattern)
  }
  tail(hits, 1)
}

## 3.8 Bootstrap helpers ----
# Resampling and crossing helpers are copied from 6_validation.R;
# the prediction grid fills every candidate covariate at its scaled
# mean (0), which equals add_covar_means() for any one model.

#' Resample whole harvest blocks with replacement
#'
#' Duplicated blocks get new IDs so random effects stay distinct.
#'
#' @param d data.frame. Modelling rows.
#' @return data.frame of resampled rows.
#'
#' @example
#' bd <- resample_blocks(prep_data_apriori("richness", FALSE))
resample_blocks <- function(d) {
  blocks <- unique(d[[group_var]])
  drawn <- sample(blocks, length(blocks), replace = TRUE)
  purrr::imap_dfr(drawn, function(b, i) {
    d %>%
      filter(.data[[group_var]] == b) %>%
      mutate(!!group_var := paste0(b, "_bs", i))
  })
}

#' Build a prediction grid on the raw time and dNBR scales
#'
#' @param timelag numeric. Years since harvest.
#' @param dnbr numeric. dNBR values in percent.
#' @return tibble with raw and scaled time and dNBR, effort at
#'   `si_z_ref`, and every candidate covariate at 0.
#'
#' @example
#' make_pred_grid(c(0, 10), 50)
make_pred_grid <- function(timelag, dnbr) {
  ce_t <- scale_attrs$ss_dst_timelag_nbr["center"]
  sc_t <- scale_attrs$ss_dst_timelag_nbr["scale"]
  ce_n <- scale_attrs$dNBR_perc["center"]
  sc_n <- scale_attrs$dNBR_perc["scale"]
  grid <- tidyr::expand_grid(
    timelag_raw = timelag,
    dnbr_raw = dnbr
  ) %>%
    mutate(
      ss_dst_timelag_nbr = (timelag_raw - ce_t) / sc_t,
      # Convert dNBR from percent to proportion before scaling.
      dNBR_perc = (dnbr_raw / 100 - ce_n) / sc_n,
      si_z = si_z_ref
    )
  for (v in unlist(group_vars)) {
    grid[[v]] <- 0
  }
  grid
}
curve_grid <- make_pred_grid(timelag_grid, dnbr_levels)
# dNBR = 0 reference edge used for the pre-harvest baseline.
base_grid <- make_pred_grid(timelag_grid, 0)

# Return x values where a curve crosses the reference line.
crossings <- function(x, y, ref) {
  d <- y - ref
  i <- which(d[-length(d)] * d[-1] < 0)
  if (length(i)) x[i + 1L] else numeric(0)
}

# Return the n-th baseline crossing.
nth_crossing <- function(x, y, ref, n = 1L) {
  cr <- crossings(x, y, ref)
  if (length(cr) >= n) cr[n] else NA_real_
}

# Summarise first and second baseline crossings by dNBR level.
convergence_years <- function(pred_df, ref_mean) {
  pred_df %>%
    group_by(dnbr_raw) %>%
    arrange(timelag_raw, .by_group = TRUE) %>%
    summarise(
      conv_year = nth_crossing(timelag_raw, pred, ref_mean, 1L),
      conv_year2 = nth_crossing(timelag_raw, pred, ref_mean, 2L),
      .groups = "drop"
    )
}

#' Run one selection-inside-bootstrap replicate
#'
#' Resamples blocks, refits all candidates (no optimizer retry, as
#' in 6_validation.R), reruns the selection rule, and returns
#' per-equation statistics, coefficients, curves and convergence
#' years. Reads `boot_d`, `boot_cands` and `boot_fam`, which are
#' exported to each worker per response.
#'
#' @param b integer. Replicate number.
#' @param resp character. Response name.
#' @param seed integer. Seed for this replicate.
#' @return list of tibbles: `stats`, `coefs`, `pred`, `conv`.
#'
#' @example
#' boot_replicate(1, "richness", 2026L)
boot_replicate <- function(b, resp, seed) {
  t0 <- Sys.time()
  set.seed(seed)
  bd <- resample_blocks(boot_d)
  fits <- lapply(
    boot_cands$formula, fit_model,
    data = bd, family = boot_fam, retry = FALSE
  )
  names(fits) <- boot_cands$model
  fitted <- !vapply(fits, function(f) is.null(f$model), logical(1))
  stat_of <- function(fun) {
    vapply(fits, function(f) {
      if (is.null(f$model)) NA_real_ else as.numeric(fun(f$model))
    }, numeric(1))
  }
  stats <- boot_cands %>%
    select(model, hypothesis, habitat) %>%
    mutate(
      response = resp,
      rep = b,
      df = stat_of(function(m) attr(logLik(m), "df")),
      logLik = stat_of(logLik),
      AICc = stat_of(MuMIn::AICc),
      converged = vapply(fits, `[[`, logical(1), "converged"),
      singular = vapply(
        fits, function(f) isTRUE(f$singular),
        logical(1)
      )
    )
  stats <- if (any(fitted)) {
    rank_and_select(stats)
  } else {
    stats %>% mutate(
      eligible = FALSE, dAICc = NA_real_,
      weight = NA_real_, in_top_set = FALSE,
      selected = FALSE
    )
  }

  per_model <- lapply(names(fits)[fitted], function(nm) {
    m <- fits[[nm]]$model
    p <- curve_grid %>%
      mutate(pred = predict(m,
        newdata = curve_grid, re.form = NA,
        type = "response"
      ))
    ref <- mean(predict(m,
      newdata = base_grid, re.form = NA,
      type = "response"
    ))
    fe <- lme4::fixef(m)
    list(
      coefs = tibble(
        model = nm, term = names(fe),
        estimate = unname(fe)
      ),
      pred = p %>%
        select(timelag_raw, dnbr_raw, pred) %>%
        mutate(model = nm),
      conv = convergence_years(p, ref) %>%
        mutate(model = nm, ref_mean = ref)
    )
  })
  tag <- function(x) mutate(x, response = resp, rep = b)
  list(
    stats = stats %>% mutate(
      elapsed_s = as.numeric(difftime(Sys.time(), t0,
        units = "secs"
      ))
    ),
    coefs = tag(bind_rows(lapply(per_model, `[[`, "coefs"))),
    pred = tag(bind_rows(lapply(per_model, `[[`, "pred"))),
    conv = tag(bind_rows(lapply(per_model, `[[`, "conv")))
  )
}

#' Summarise bootstrap convergence years
#'
#' Same summaries as `boot_ci()` in 6_validation.R.
#'
#' @param conv tibble. Replicate convergence years with
#'   `conv_year`, `conv_year2`, `ref_mean`, grouped as required.
#' @return Summarised tibble.
#'
#' @example
#' conv %>% group_by(dnbr_raw) %>% summarise_conv()
summarise_conv <- function(conv) {
  conv %>%
    summarise(
      conv_med = median(conv_year, na.rm = TRUE),
      conv_lwr = quantile(conv_year, 0.025, na.rm = TRUE),
      conv_upr = quantile(conv_year, 0.975, na.rm = TRUE),
      prop_no_recovery = mean(is.na(conv_year)),
      conv2_med = median(conv_year2, na.rm = TRUE),
      conv2_lwr = quantile(conv_year2, 0.025, na.rm = TRUE),
      conv2_upr = quantile(conv_year2, 0.975, na.rm = TRUE),
      prop_second = mean(!is.na(conv_year2)),
      ref_med = median(ref_mean, na.rm = TRUE),
      ref_lwr = quantile(ref_mean, 0.025, na.rm = TRUE),
      ref_upr = quantile(ref_mean, 0.975, na.rm = TRUE),
      n_reps = n(),
      .groups = "drop"
    )
}

#' Summarise bootstrap curves as median and 95 % interval
#'
#' @param pred tibble. Replicate predictions, grouped as required.
#' @return Summarised tibble with `pred_med`, `lwr`, `upr`.
#'
#' @example
#' pred %>% group_by(timelag_raw, dnbr_raw) %>% summarise_pred()
summarise_pred <- function(pred) {
  pred %>%
    summarise(
      pred_med = median(pred),
      lwr = quantile(pred, 0.025),
      upr = quantile(pred, 0.975),
      .groups = "drop"
    )
}

## 3.9 Plot and table helpers ----
# Plot style copied from 6_validation.R Section 6; shared by the m3
# figures (Section 9) and the m3e figures (Section 14).
nbr_pal <- setNames(
  c("#9ecae1", "#6baed6", "#4292c6", "#2171b5", "#08306b"),
  as.character(dnbr_levels)
)
y_labels <- c(
  richness = "Richness",
  shan = "Shannon diversity",
  FRic = "Functional richness (FRic)",
  FEve = "Functional evenness (FEve)",
  FDiv = "Functional divergence (FDiv)",
  FDis = "Functional dispersion (FDis)"
)
theme_val <- theme(
  panel.background = element_blank(),
  legend.key = element_rect(colour = "transparent", fill = "white"),
  axis.ticks = element_blank(),
  panel.border = element_rect(
    color = "black", fill = NA,
    linewidth = .2
  ),
  axis.title.y = element_text(margin = margin(r = 10)),
  axis.title.x = element_text(margin = margin(t = 10)),
  panel.grid.major = element_blank(),
  panel.grid.minor = element_blank(),
  legend.position = "right"
)

#' Plot bootstrap recovery curves against the pre-harvest baseline
#'
#' Adapted from `plot_recovery()` in 6_validation.R to take the
#' curve and convergence summaries directly. An optional overlay
#' draws a second set of curves as dashed lines with a lighter
#' ribbon.
#'
#' @param pdat tibble. `timelag_raw`, `dnbr_raw`, `pred_med`,
#'   `lwr`, `upr`.
#' @param cdat tibble. Convergence summary with `ref_med`,
#'   `ref_lwr`, `ref_upr`.
#' @param ylab character. y-axis label.
#' @param title character. Panel title, or NULL.
#' @param overlay tibble or NULL. Curves in the `pdat` layout.
#' @param ylim numeric(2) or NULL. Fixed y-axis limits.
#' @return ggplot object, or NULL when `pdat` is empty.
#'
#' @example
#' plot_recovery(pdat, cdat, "Richness", "H2_LC")
plot_recovery <- function(pdat, cdat, ylab, title = NULL,
                          overlay = NULL, ylim = NULL) {
  if (!nrow(pdat) || !nrow(cdat)) {
    return(NULL)
  }
  ref <- cdat %>%
    distinct(ref_med, ref_lwr, ref_upr) %>%
    slice(1)
  cross_dat <- pdat %>%
    group_by(dnbr_raw) %>%
    arrange(timelag_raw, .by_group = TRUE) %>%
    summarise(
      conv_curve = nth_crossing(timelag_raw, pred_med, ref$ref_med),
      .groups = "drop"
    ) %>%
    filter(!is.na(conv_curve)) %>%
    mutate(ref_med = ref$ref_med)

  p <- ggplot(pdat, aes(timelag_raw, pred_med,
    colour = factor(dnbr_raw),
    fill = factor(dnbr_raw)
  ))
  if (is.finite(ref$ref_lwr) && is.finite(ref$ref_upr)) {
    p <- p + annotate("rect",
      xmin = -Inf, xmax = Inf,
      ymin = ref$ref_lwr, ymax = ref$ref_upr,
      fill = "grey70", alpha = 0.30
    )
  }
  p <- p +
    geom_hline(
      yintercept = ref$ref_med, linetype = "dashed",
      colour = "grey30"
    ) +
    geom_ribbon(aes(ymin = lwr, ymax = upr),
      colour = NA,
      alpha = 0.20
    ) +
    geom_line(linewidth = 0.7)
  if (!is.null(overlay) && nrow(overlay)) {
    p <- p +
      geom_ribbon(
        data = overlay, aes(ymin = lwr, ymax = upr),
        colour = NA, alpha = 0.07
      ) +
      geom_line(
        data = overlay, linetype = "dashed",
        linewidth = 0.5
      )
  }
  p +
    geom_segment(
      data = cross_dat,
      aes(
        x = conv_curve, xend = conv_curve, y = ref_med,
        yend = -Inf, colour = factor(dnbr_raw)
      ),
      inherit.aes = FALSE, linewidth = 0.6, linetype = "dotted",
      show.legend = FALSE
    ) +
    scale_colour_manual(
      values = nbr_pal,
      name = expression(R * Delta * "NBR bin (%)"),
      limits = as.character(dnbr_levels),
      labels = gsub("-", "\u2013", dnbr_labels),
      drop = FALSE
    ) +
    scale_fill_manual(
      values = nbr_pal, guide = "none",
      limits = as.character(dnbr_levels),
      drop = FALSE
    ) +
    coord_cartesian(xlim = c(0, 25), ylim = ylim) +
    labs(x = "Time since harvest (yr)", y = ylab, title = title) +
    theme_val
}

resp_lab <- function(r) unname(y_labels[r])

# Format a point estimate with its 95 % interval. The point is the
# crossing of the median curve and the interval comes only from
# replicates that crossed, so the point can fall outside it; the
# interval is then dropped, as it does not describe the point.
fmt_ci <- function(pt, lwr, upr) {
  covers <- is.finite(lwr) & is.finite(upr) &
    pt >= round(lwr, 1) & pt <= round(upr, 1)
  ifelse(
    is.na(pt), "\u2014",
    ifelse(covers,
      sprintf("%.1f (%.1f\u2013%.1f)", pt, lwr, upr),
      sprintf("%.1f", pt)
    )
  )
}

# First and second crossings of median curves and the baseline.
curve_crossings <- function(pred_ci, ref) {
  pred_ci %>%
    left_join(ref, by = "response") %>%
    group_by(response, dnbr_raw) %>%
    arrange(timelag_raw, .by_group = TRUE) %>%
    summarise(
      cross1 = nth_crossing(timelag_raw, pred_med, ref_med[1], 1L),
      cross2 = nth_crossing(timelag_raw, pred_med, ref_med[1], 2L),
      .groups = "drop"
    )
}

# Combine saved chunk files for one response and bootstrap run.
chunk_files_for <- function(resp) {
  list.files(
    file.path(out_dir, "validation"),
    pattern = sprintf(
      "^boot_sel_%s_reps.*_%s_%s\\.rds$", resp,
      model_tag, boot_run_id
    ),
    full.names = TRUE
  )
}
section_msg(3, "Response registry & helpers", "DONE")

# 4. Candidate sets and selection ----
section_msg(4, "Candidate sets & selection", "START")
# Fit the 25 candidates per response, rank by AICc, apply the
# selection rule, and save the m3 formula registry.

if (run_selection) {
  ## 4.1 Fit candidates ----
  cand_out <- purrr::pmap(
    responses %>% select(resp, positive),
    function(resp, positive) fit_set(resp, positive)
  )
  names(cand_out) <- responses$resp

  ## 4.2 Rank and select ----
  selection_all <- purrr::map_dfr(cand_out, function(x) {
    rank_and_select(x$table)
  })

  # n_obs must be identical within each response (C5).
  n_obs_check <- selection_all %>%
    filter(!is.na(n_obs)) %>%
    group_by(response) %>%
    summarise(
      n_distinct = n_distinct(n_obs), n_obs = n_obs[1],
      .groups = "drop"
    )
  print(n_obs_check)
  stopifnot(all(n_obs_check$n_distinct == 1))

  sel_cols <- c(
    "response", "model", "hypothesis", "habitat", "df", "logLik",
    "AICc", "dAICc", "weight", "R2m", "R2c", "r2_method",
    "converged", "singular", "eligible", "optimizer_used", "n_obs",
    "in_top_set", "selected", "warnings", "error"
  )
  for (r in responses$resp) {
    write.csv(
      selection_all %>% filter(response == r) %>%
        select(all_of(sel_cols)),
      out_path("tables", paste0("selection_", r), ".csv"),
      row.names = FALSE
    )
  }
  write.csv(
    selection_all %>% select(all_of(sel_cols)),
    out_path("tables", "selection_all", ".csv"),
    row.names = FALSE
  )

  ## 4.3 Selection rule log ----
  rule_log <- selection_all %>%
    group_by(response) %>%
    # Name the selected model last-but-one: summarise() overwrites
    # columns in order, so `selected` must stay logical until then.
    summarise(
      aicc_best = model[which.min(if_else(eligible, AICc, Inf))],
      n_top_set = sum(in_top_set),
      top_set = paste(model[in_top_set], collapse = ", "),
      selected_df = df[selected],
      selected_dAICc = dAICc[selected],
      selected = model[selected],
      n_failed = sum(!converged),
      n_singular = sum(singular, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      differs = aicc_best != selected,
      reason = if_else(
        differs,
        "fewer parameters within dAICc < 2",
        "AICc-best is also the most parsimonious"
      )
    )
  print(rule_log)
  write.csv(
    rule_log,
    out_path("tables", "selection_rule_log", ".csv"),
    row.names = FALSE
  )

  ## 4.4 m3 formula registry ----
  # Same structure as m2_formulas so later helpers accept either.
  m3_formulas <- purrr::map(responses$resp, function(r) {
    sel <- rule_log$selected[rule_log$response == r]
    cand_out[[r]]$fits[[sel]]$model %>% formula()
  })
  names(m3_formulas) <- responses$resp
  m3_formulas <- lapply(m3_formulas, function(f) {
    environment(f) <- globalenv()
    f
  })
  stopifnot(length(m3_formulas) == 6)
  saveRDS(
    m3_formulas,
    file.path(
      out_dir, "models",
      paste0("m3_formulas_", run_date, ".rds")
    )
  )
} else {
  selection_all <- read.csv(
    latest_output("tables", "^selection_all_m3_.*\\.csv$")
  )
  rule_log <- read.csv(
    latest_output("tables", "^selection_rule_log_m3_.*\\.csv$")
  )
  m3_formulas <- readRDS(
    latest_output("models", "^m3_formulas_.*\\.rds$")
  )
  cat("  run_selection = FALSE -> loaded saved selection\n")
}

## 4.5 Stop-and-ask flags ----
# Printed for the human; the pipeline itself does not stop here.
stop_flags <- c(
  rule_log %>%
    filter(n_failed > max_failed_fits) %>%
    mutate(txt = sprintf(
      "%s: %d of 25 candidates failed to converge", response,
      n_failed
    )) %>%
    pull(txt),
  rule_log %>%
    filter(sub("_.*", "", selected) %in% c("H1", "M0")) %>%
    mutate(txt = sprintf(
      "%s: selected model %s has no intensity term", response,
      selected
    )) %>%
    pull(txt)
)
cat("  STOP FLAGS:", if (length(stop_flags)) "" else "none", "\n")
for (s in stop_flags) cat("   -", s, "\n")
section_msg(4, "Candidate sets & selection", "DONE")

# 5. Hypothesis tests ----
section_msg(5, "Hypothesis tests", "START")
# Retention, intensity and group-drop tests on each selected model,
# using stored candidate fits (no refits).
hyp_tests <- selection_all %>%
  group_split(response) %>%
  purrr::map_dfr(hypothesis_tests)
print(hyp_tests)
if (write_m3) {
  write.csv(
    hyp_tests,
    out_path("tables", "hypothesis_tests", ".csv"),
    row.names = FALSE
  )
}
section_msg(5, "Hypothesis tests", "DONE")

# 6. Regression check and checkpoint summary ----
section_msg(6, "Regression check & checkpoint", "START")
# Refit the m2 formulas with fit_model() on prep_data() rows and
# compare with the published m2 objects. Intercept and effort terms
# are excluded: the published fits used scale(sampling_intensity) on
# each response subset, an equivalent re-scaling of si_z that
# changes those two coefficients but not the likelihood.

## 6.1 Regression check ----
# reg_status is "PASS", "FAIL" or "not applicable (subset)".
if (!full_data_checks) {
  reg_status <- "not applicable (subset)"
  cat("  REGRESSION CHECK: skipped,", reg_status, "\n")
} else if (run_regression_check) {
  coef_tol <- 1e-4 # abs diff <= tol * max(1, |published|)
  loglik_tol <- 0.01 # absolute log-likelihood units
  reg_check <- purrr::pmap_dfr(
    responses %>% select(resp, positive),
    function(resp, positive) {
      d <- prep_data(resp, positive)
      new <- fit_model(m2_formulas[[resp]], d, get_family(resp),
        retry = FALSE
      )
      old <- load_obj(published_m2[[resp]])
      fe_new <- lme4::fixef(new$model)
      fe_old <- lme4::fixef(old)
      skip <- c("(Intercept)", "si_z", "scale(sampling_intensity)")
      terms_new <- setdiff(names(fe_new), skip)
      terms_old <- setdiff(names(fe_old), skip)
      common <- intersect(terms_new, terms_old)
      coef_rows <- tibble(
        response = resp,
        item = common,
        refit = unname(fe_new[common]),
        published = unname(fe_old[common])
      ) %>%
        mutate(
          abs_diff = abs(refit - published),
          pass = abs_diff <= coef_tol * pmax(1, abs(published))
        )
      extra_rows <- tibble(
        response = resp,
        item = c("logLik", "nobs", "term_sets_match"),
        refit = c(
          as.numeric(logLik(new$model)), nobs(new$model),
          setequal(terms_new, terms_old)
        ),
        published = c(as.numeric(logLik(old)), nobs(old), TRUE)
      ) %>%
        mutate(
          abs_diff = abs(refit - published),
          pass = c(
            abs_diff[1] <= loglik_tol,
            abs_diff[2] == 0,
            abs_diff[3] == 0
          )
        )
      bind_rows(coef_rows, extra_rows) %>%
        mutate(converged = new$converged)
    }
  )
  print(reg_check %>% filter(!pass | item %in% c("logLik", "nobs")))
  write.csv(
    reg_check,
    out_path("tables", "regression_check", ".csv", tag = "m2"),
    row.names = FALSE
  )
  reg_status <- if (all(reg_check$pass)) "PASS" else "FAIL"
  cat("  REGRESSION CHECK:", reg_status, "\n")
} else {
  reg_check <- read.csv(
    latest_output("tables", "^regression_check_m2_.*\\.csv$")
  )
  reg_status <- if (all(reg_check$pass)) "PASS" else "FAIL"
}

## 6.2 Checkpoint summary ----
# Markdown summary for the Phase 3 human checkpoint.
fmt_formula <- function(f) {
  gsub("\\s+", " ", paste(deparse(f, width.cutoff = 500),
    collapse = ""
  ))
}
# Functional form of time and intensity (quadratic or linear),
# read from fixed-effect term labels. m3 always uses quadratic
# time and linear intensity, so a mismatch marks a form change in
# m2 rather than a selection change.
form_signature <- function(f) {
  labs <- attr(terms(lme4::nobars(f)), "term.labels")
  c(
    time_quadratic = any(grepl("^poly\\(ss_dst_timelag_nbr", labs)),
    dnbr_quadratic = any(grepl("poly\\(dNBR_perc", labs))
  )
}
runner_up <- selection_all %>%
  filter(eligible, !selected) %>%
  group_by(response) %>%
  slice_min(AICc, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(response, runner_up = model, runner_up_dAICc = dAICc)
retention <- hyp_tests %>%
  filter(grepl("^retention", test)) %>%
  select(response,
    retention_dAICc = dAICc,
    retention_p = p_value
  )
checkpoint <- rule_log %>%
  select(
    response, selected, aicc_best, n_top_set, n_failed,
    n_singular
  ) %>%
  left_join(runner_up, by = "response") %>%
  left_join(retention, by = "response") %>%
  mutate(
    h3_supported = !is.na(retention_p) & retention_p < 0.05 &
      retention_dAICc > 0,
    form_changed = purrr::map_lgl(response, function(r) {
      any(form_signature(m2_formulas[[r]]) !=
        form_signature(m3_formulas[[r]]))
    }),
    sp_selected = grepl("SP", selected),
    m2_has_spatial = purrr::map_lgl(response, function(r) {
      any(c("lat", "dist_to_edge") %in% all.vars(m2_formulas[[r]]))
    })
  )
formula_side <- tibble(
  response = responses$resp,
  m2 = purrr::map_chr(m2_formulas, fmt_formula),
  m3 = purrr::map_chr(m3_formulas[responses$resp], fmt_formula)
)
checkpoint_md <- c(
  "# Phase 3 checkpoint: a priori model selection (m3)",
  "",
  sprintf("_Generated %s by apriori_models_pipeline.R._", run_date),
  "",
  sprintf(
    "**Regression check (m2 refit vs published objects):** %s",
    reg_status
  ),
  "",
  sprintf(
    "**Stop flags:** %s",
    if (length(stop_flags)) {
      paste(stop_flags, collapse = "; ")
    } else {
      "none"
    }
  ),
  "",
  "## Selection",
  "",
  paste0(
    "Selected = fewest parameters among converged models with ",
    "dAICc < 2. Retention = H3 vs H2 with the selected model's ",
    "groups (dAICc > 0 favours H3)."
  ),
  "",
  md_tab(checkpoint),
  "",
  "## Formulas: m2 vs m3",
  "",
  md_tab(formula_side),
  "",
  "## Hypothesis tests",
  "",
  md_tab(hyp_tests)
)
if (write_m3) {
  checkpoint_file <- out_path("tables", "checkpoint_summary", ".md")
  writeLines(checkpoint_md, checkpoint_file)
  cat("  wrote", checkpoint_file, "\n")
}
section_msg(6, "Regression check & checkpoint", "DONE")

# 7. Selection-inside-bootstrap ----
section_msg(7, "Selection-inside-bootstrap", "START")
# For each response, run replicates in parallel and save each chunk
# as soon as it finishes; existing chunks are skipped so an
# interrupted run resumes where it stopped. Seeds are fixed per
# replicate, so results do not depend on worker scheduling.
boot_out <- function(sub, stem, ext) {
  file.path(
    out_dir, sub,
    paste0(stem, "_", model_tag, "_", boot_run_id, ext)
  )
}
boot_chunk_file <- function(resp, reps) {
  boot_out(
    "validation",
    sprintf("boot_sel_%s_reps%03d-%03d", resp, min(reps), max(reps)),
    ".rds"
  )
}

if (run_boot_sel) {
  cl <- parallel::makeCluster(n_workers)
  invisible(parallel::clusterEvalQ(cl, {
    suppressPackageStartupMessages({
      library(dplyr)
      library(tidyr)
      library(purrr)
      library(tibble)
      library(lme4)
      library(MuMIn)
    })
    NULL
  }))
  parallel::clusterExport(cl, c(
    "fit_model", "rank_and_select", "resample_blocks", "crossings",
    "nth_crossing", "convergence_years", "boot_replicate",
    "curve_grid", "base_grid", "group_var", "daicc_threshold",
    "include_flagged"
  ))

  for (i in seq_len(nrow(responses))) {
    resp <- responses$resp[i]
    boot_d <- prep_data_apriori(resp, responses$positive[i])
    boot_cands <- build_candidates(resp)
    boot_fam <- get_family(resp)
    parallel::clusterExport(cl, c("boot_d", "boot_cands", "boot_fam"))

    for (s in seq(1, n_boot_sel, by = boot_chunk)) {
      reps <- s:min(s + boot_chunk - 1, n_boot_sel)
      chunk_file <- boot_chunk_file(resp, reps)
      if (file.exists(chunk_file)) {
        cat("  exists, skipping", chunk_file, "\n")
        next
      }
      t0 <- Sys.time()
      res <- parallel::parLapplyLB(
        cl, reps,
        function(b, resp, seed0) {
          tryCatch(
            boot_replicate(b, resp, seed0 + b),
            error = function(e) {
              list(error = conditionMessage(e), rep = b)
            }
          )
        },
        resp = resp,
        seed0 = boot_seed + 1000L * i
      )
      failed <- vapply(res, function(x) !is.null(x$error), logical(1))
      pick <- function(x) bind_rows(lapply(res[!failed], `[[`, x))
      chunk <- list(
        stats = pick("stats"),
        coefs = pick("coefs"),
        pred = pick("pred"),
        conv = pick("conv"),
        errors = tibble(
          rep = purrr::map_dbl(res[failed], "rep"),
          error = purrr::map_chr(res[failed], "error")
        )
      )
      saveRDS(chunk, chunk_file)
      rep_s <- chunk$stats %>% distinct(rep, elapsed_s)
      cat(sprintf(
        paste0(
          "  %s reps %d-%d: %.1f min wall, ",
          "%.1f min per replicate, %d failed\n"
        ),
        resp, min(reps), max(reps),
        as.numeric(difftime(Sys.time(), t0, units = "mins")),
        mean(rep_s$elapsed_s) / 60, sum(failed)
      ))
    }
  }
  parallel::stopCluster(cl)
} else {
  cat("  run_boot_sel = FALSE -> summarizing existing chunks\n")
}
section_msg(7, "Selection-inside-bootstrap", "DONE")

# 8. Bootstrap summaries ----
section_msg(8, "Bootstrap summaries", "START")
# Combine chunks for this run id. Unconditional results use each
# replicate's selected model; per-equation results use every fitted
# equation in every replicate (conditional on that equation).
# Skipped when write_m3 is FALSE, which also skips the m3 figures.
boot_summ <- list()
if (write_m3) {
  boot_summ <- purrr::map(responses$resp, function(resp) {
    files <- chunk_files_for(resp)
    if (!length(files)) {
      return(NULL)
    }
    chunks <- lapply(files, readRDS)
    pick <- function(x) bind_rows(lapply(chunks, `[[`, x))
    stats <- pick("stats")
    pred <- pick("pred")
    conv <- pick("conv")
    sel <- stats %>%
      filter(selected) %>%
      select(rep, model)
    list(
      sel_freq = stats %>%
        group_by(response, model, hypothesis, habitat) %>%
        summarise(
          n_reps = n_distinct(rep),
          sel_freq = mean(selected),
          fail_rate = mean(!converged),
          error_rate = mean(is.na(AICc)),
          singular_rate = mean(singular),
          .groups = "drop"
        ),
      hyp_freq = stats %>%
        filter(selected) %>%
        count(response, hypothesis) %>%
        mutate(freq = n / sum(n)),
      uncond_pred = pred %>%
        semi_join(sel, by = c("rep", "model")) %>%
        group_by(response, timelag_raw, dnbr_raw) %>%
        summarise_pred(),
      uncond_conv = conv %>%
        semi_join(sel, by = c("rep", "model")) %>%
        group_by(response, dnbr_raw) %>%
        summarise_conv(),
      eq_pred = pred %>%
        group_by(response, model, timelag_raw, dnbr_raw) %>%
        summarise_pred(),
      eq_conv = conv %>%
        group_by(response, model, dnbr_raw) %>%
        summarise_conv(),
      eq_coef = pick("coefs") %>%
        group_by(response, model, term) %>%
        summarise(
          est_med = median(estimate),
          lwr = quantile(estimate, 0.025),
          upr = quantile(estimate, 0.975),
          n_reps = n(),
          .groups = "drop"
        ),
      timing = stats %>% distinct(response, rep, elapsed_s),
      errors = pick("errors") %>% mutate(response = resp)
    )
  })
  names(boot_summ) <- responses$resp
  boot_summ <- purrr::compact(boot_summ)

  if (length(boot_summ)) {
    boot_tables <- purrr::map(
      setNames(nm = names(boot_summ[[1]])),
      function(k) bind_rows(purrr::map(boot_summ, k))
    )
    saveRDS(
      boot_tables,
      boot_out("validation", "boot_sel_summary", ".rds")
    )
    csv_out <- c(
      sel_freq = "boot_selection_freq",
      hyp_freq = "boot_hypothesis_freq",
      uncond_conv = "boot_uncond_conv",
      eq_conv = "boot_equation_conv",
      eq_coef = "boot_equation_coefs"
    )
    for (k in names(csv_out)) {
      write.csv(boot_tables[[k]],
        boot_out("tables", csv_out[[k]], ".csv"),
        row.names = FALSE
      )
    }
    print(boot_tables$hyp_freq)
    cat("  replicate errors:", nrow(boot_tables$errors), "\n")

    # Runtime per replicate, extrapolated to a 500-replicate run.
    rep_time <- boot_tables$timing %>%
      group_by(response) %>%
      summarise(
        n_reps = n(), mean_min = mean(elapsed_s) / 60,
        .groups = "drop"
      )
    print(rep_time)
    cat(sprintf(
      paste0(
        "  est. wall time, 500 replicates on %d workers ",
        "(80%% efficiency): %.1f h\n"
      ),
      n_workers,
      sum(rep_time$mean_min) * 500 / n_workers / 0.8 / 60
    ))
  } else {
    cat("  no bootstrap chunks found for run id", boot_run_id, "\n")
  }
}
section_msg(8, "Bootstrap summaries", "DONE")

# 9. Recovery figures ----
section_msg(9, "Recovery figures", "START")
# Unconditional curves, an H1/H2/H3 panel for each response's
# selected covariate groups, and one figure per equation, using the
# plot helpers in Section 3.9.
if (length(boot_summ)) {
  fig_dir <- file.path(out_dir, "figures")
  eq_fig_dir <- file.path(fig_dir, "per_equation")
  dir.create(eq_fig_dir, showWarnings = FALSE, recursive = TRUE)
  uncond_figs <- list() # reused for the manuscript multipanels
  for (resp in names(boot_summ)) {
    by_resp <- function(k) {
      boot_tables[[k]] %>% filter(response == resp)
    }
    ylab <- y_labels[[resp]]

    ## 9.1 Unconditional curves ----
    g_unc <- plot_recovery(
      by_resp("uncond_pred"),
      by_resp("uncond_conv"), ylab,
      "Selection-inside-bootstrap"
    )
    ggsave(
      boot_out(
        "figures", paste0("recovery_uncond_", resp),
        ".png"
      ),
      g_unc,
      width = 7, height = 4, dpi = 300
    )
    uncond_figs[[resp]] <- g_unc + labs(title = NULL)

    ## 9.2 H1-H3 for the selected covariate groups ----
    hab <- selection_all %>%
      filter(response == resp, selected) %>%
      pull(habitat)
    eq_pred_r <- by_resp("eq_pred")
    eq_conv_r <- by_resp("eq_conv")
    hyp_plots <- lapply(
      paste0(c("H1_", "H2_", "H3_"), hab),
      function(m) {
        plot_recovery(
          filter(eq_pred_r, model == m),
          filter(eq_conv_r, model == m), ylab, m
        )
      }
    )
    hyp_plots <- purrr::compact(hyp_plots)
    if (length(hyp_plots)) {
      g_hyp <- patchwork::wrap_plots(hyp_plots, ncol = 3) +
        patchwork::plot_layout(guides = "collect")
      ggsave(
        boot_out(
          "figures", paste0("recovery_hypotheses_", resp),
          ".png"
        ),
        g_hyp,
        width = 15, height = 4, dpi = 300
      )
    }

    ## 9.3 Per-equation curves ----
    for (m in unique(eq_pred_r$model)) {
      g_eq <- plot_recovery(
        filter(eq_pred_r, model == m),
        filter(eq_conv_r, model == m), ylab, m
      )
      ggsave(
        file.path(eq_fig_dir, paste0(
          "recovery_", resp, "_", m, "_", model_tag, "_",
          boot_run_id, ".png"
        )),
        g_eq,
        width = 7, height = 4, dpi = 150
      )
    }
  }
  cat("  wrote figures to", fig_dir, "\n")
}
section_msg(9, "Recovery figures", "DONE")

# 10. Grouped cross-validation ----
section_msg(10, "Grouped cross-validation", "START")
# Out-of-sample skill of each selected m3 model: folds of whole
# harvest blocks and marginal predictions (6_validation.R Part A,
# with the formula passed in rather than read from m2_formulas).

#' Grouped cross-validation by harvest block
#'
#' @param resp character. Response name.
#' @param positive logical. Gamma positivity filter.
#' @param formula formula. Model to cross-validate.
#' @param k integer. Number of folds.
#' @return tibble of held-out observations and predictions.
#'
#' @example
#' cv_block("richness", FALSE, m3_formulas$richness)
cv_block <- function(resp, positive, formula, k = k_folds) {
  d <- prep_data_apriori(resp, positive)
  fam <- get_family(resp)
  blocks <- unique(d[[group_var]])
  fold_of <- setNames(
    sample(rep(seq_len(k), length.out = length(blocks))),
    blocks
  )
  purrr::map_dfr(seq_len(k), function(f) {
    test_blocks <- names(fold_of)[fold_of == f]
    train <- d %>% filter(!.data[[group_var]] %in% test_blocks)
    test <- d %>% filter(.data[[group_var]] %in% test_blocks)
    m <- fit_model(formula, train, fam, retry = FALSE)$model
    if (is.null(m)) {
      return(tibble())
    }
    tibble(
      obs = test[[resp]],
      pred = predict(m,
        newdata = test, re.form = NA,
        type = "response"
      ),
      fold = f
    )
  })
}

#' Summarise cross-validation predictions
#'
#' Copied from 6_validation.R.
#'
#' @param cv_df tibble. Output of `cv_block()`.
#' @return One-row tibble: n, Spearman, RMSE, out-of-sample R2.
#'
#' @example
#' cv_metrics(cv_block("richness", FALSE, m3_formulas$richness))
cv_metrics <- function(cv_df) {
  cv_df %>%
    summarise(
      n = n(),
      spearman = suppressWarnings(
        cor(obs, pred, method = "spearman")
      ),
      rmse = sqrt(mean((obs - pred)^2)),
      r2_oos = 1 - sum((obs - pred)^2) / sum((obs - mean(obs))^2),
      n_folds = n_distinct(fold),
      .groups = "drop"
    )
}

if (run_cv) {
  cv_results <- purrr::map_dfr(seq_len(nrow(responses)), function(i) {
    resp <- responses$resp[i]
    # Seed per response so skipping one does not shift the others.
    set.seed(boot_seed + i)
    cv_metrics(cv_block(
      resp, responses$positive[i],
      m3_formulas[[resp]]
    )) %>%
      mutate(response = resp, .before = 1)
  })
  write.csv(cv_results, out_path("tables", "cv_results", ".csv"),
    row.names = FALSE
  )
} else {
  cv_results <- read.csv(
    latest_output("tables", "^cv_results_m3_.*\\.csv$")
  )
}
print(cv_results)
section_msg(10, "Grouped cross-validation", "DONE")

# 11. Manuscript tables and figures ----
section_msg(11, "Manuscript tables & figures", "START")
# Every table and figure the manuscript needs, written to
# tables/manuscript/ and figures/manuscript/ with an index that maps
# manuscript labels to files. Bootstrap-based items are skipped when
# no chunks exist for `boot_run_id`; the whole section is skipped
# when write_m3 is FALSE.
if (write_m3) {
  ms_tab_dir <- file.path(out_dir, "tables", "manuscript")
  ms_fig_dir <- file.path(out_dir, "figures", "manuscript")
  cmp_dir <- file.path(out_dir, "tables", "comparison")
  for (p in c(ms_tab_dir, ms_fig_dir, cmp_dir)) {
    dir.create(p, showWarnings = FALSE, recursive = TRUE)
  }
  ms_file <- function(dir, stem, ext) {
    file.path(
      dir,
      paste0(stem, "_", model_tag, "_", boot_run_id, ext)
    )
  }
  ms_index <- tibble(item = character(), file = character())

  #' Write a table as .csv and .md and record it in the index
  #'
  #' @param df data.frame. Table to write.
  #' @param stem character. File stem.
  #' @param item character. Manuscript label for the index.
  #' @param dir character. Output folder.
  #' @return The .csv path, invisibly.
  #'
  #' @example
  #' write_ms_table(head(mtcars), "demo", "Demo table")
  write_ms_table <- function(df, stem, item, dir = ms_tab_dir) {
    csv <- ms_file(dir, stem, ".csv")
    write.csv(df, csv, row.names = FALSE)
    writeLines(
      c(paste0("**", item, "**"), "", md_tab(df)),
      ms_file(dir, stem, ".md")
    )
    ms_index <<- bind_rows(ms_index, tibble(item = item, file = csv))
    invisible(csv)
  }

  ## 11.1 Selected models ----
  sel_rows <- selection_all %>% filter(selected)
  sel_model_of <- setNames(sel_rows$model, sel_rows$response)
  sel_fits <- purrr::map(setNames(nm = responses$resp), function(r) {
    saved <- readRDS(
      latest_output("models", paste0("^cand_", r, "_m3_.*\\.rds$"))
    )
    saved$fits[[sel_model_of[[r]]]]$model
  })

  ## 11.2 Table 3: selected models ----
  harvest_label <- c(
    M0 = "",
    H1 = "time + time^2",
    H2 = "time + time^2 + RdNBR",
    H3 = "(time + time^2) x RdNBR"
  )
  # Bootstrap evidence for each choice: how often the selected
  # hypothesis and the exact selected model win across replicates.
  table3 <- sel_rows %>%
    left_join(rule_log %>% select(response, aicc_best),
      by = "response"
    )
  table3 <- if (length(boot_summ)) {
    table3 %>%
      left_join(
        boot_tables$sel_freq %>%
          select(response, model, model_freq = sel_freq),
        by = c("response", "model")
      ) %>%
      left_join(
        boot_tables$hyp_freq %>%
          select(response, hypothesis, hyp_freq = freq),
        by = c("response", "hypothesis")
      )
  } else {
    table3 %>% mutate(model_freq = NA_real_, hyp_freq = NA_real_)
  }
  table3 <- table3 %>%
    mutate(
      covariates = purrr::map_chr(habitat, function(g) {
        paste(unlist(group_vars[habitat_sets[[g]]]), collapse = " + ")
      }),
      fixed = purrr::map2_chr(hypothesis, covariates, function(h,
                                                               cv) {
        parts <- c(harvest_label[[h]], cv)
        paste(parts[nzchar(parts)], collapse = " + ")
      })
    ) %>%
    transmute(
      Response = resp_lab(response),
      Hypothesis = hypothesis,
      `Covariate groups` = habitat,
      `Fixed effects` = fixed,
      R2m, R2c,
      `Lowest-AICc model` = aicc_best,
      `dAICc (selected)` = dAICc,
      `Hypothesis selected (% reps)` = round(100 * hyp_freq),
      `Model selected (% reps)` = round(100 * model_freq)
    )
  write_ms_table(
    table3, "table3_selected_models",
    "Table 3 (tab:4topModels): selected models"
  )

  ## 11.2b Best model per hypothesis ----
  # Lowest-AICc eligible model within each of H1-H3, to compare the
  # hypotheses on their best covariate sets.
  best_by_hyp <- selection_all %>%
    filter(hypothesis %in% c("H1", "H2", "H3"), eligible) %>%
    group_by(response, hypothesis) %>%
    slice_min(AICc, n = 1, with_ties = FALSE) %>%
    ungroup()
  best_by_hyp <- if (length(boot_summ)) {
    best_by_hyp %>%
      left_join(
        boot_tables$sel_freq %>%
          select(response, model, model_freq = sel_freq),
        by = c("response", "model")
      ) %>%
      left_join(
        boot_tables$hyp_freq %>%
          select(response, hypothesis, hyp_freq = freq),
        by = c("response", "hypothesis")
      )
  } else {
    best_by_hyp %>% mutate(model_freq = NA_real_, hyp_freq = NA_real_)
  }
  hyp_order <- c("H3", "H2", "H1")
  write_ms_table(
    best_by_hyp %>%
      arrange(
        factor(response, levels = responses$resp),
        factor(hypothesis, levels = hyp_order)
      ) %>%
      transmute(
        Response = resp_lab(response), Hypothesis = hypothesis,
        Model = model, df, AICc, dAICc, Weight = weight, R2m, R2c,
        Converged = converged,
        `Model selected (% reps)` = round(100 * model_freq),
        `Hypothesis selected (% reps)` = round(100 * hyp_freq),
        Selected = selected
      ),
    "table_best_by_hypothesis",
    "Best model within each hypothesis (H1-H3)"
  )
  ## 11.3 Table S1: full candidate sets ----
  table_s1 <- selection_all %>%
    arrange(response, is.na(dAICc), dAICc) %>%
    transmute(
      Response = resp_lab(response), Model = model,
      Hypothesis = hypothesis, `Covariate groups` = habitat,
      df, logLik, AICc, dAICc, Weight = weight, R2m, R2c,
      Converged = converged, Selected = selected
    )
  write_ms_table(
    table_s1, "tableS1_candidate_sets",
    "Table S1 (tab:S1aic): a priori candidate sets"
  )

  ## 11.4 Table S2: coefficients of the selected models ----
  table_s2 <- purrr::imap_dfr(sel_fits, function(m, r) {
    cf <- summary(m)$coefficients
    tibble(
      response = r, term = rownames(cf), estimate = cf[, 1],
      se = cf[, 2], statistic = cf[, 3], p_value = cf[, 4]
    )
  }) %>%
    mutate(
      wald_lwr = estimate - 1.96 * se,
      wald_upr = estimate + 1.96 * se
    )
  if (length(boot_summ)) {
    boot_ci_sel <- boot_tables$eq_coef %>%
      inner_join(sel_rows %>% select(response, model),
        by = c("response", "model")
      ) %>%
      select(response, term, boot_lwr = lwr, boot_upr = upr)
    table_s2 <- left_join(table_s2, boot_ci_sel,
      by = c("response", "term")
    )
  }
  # Semi-partial R2 as in 7_visualize_results.Rmd (r2beta, sgv).
  # r2beta reports one value per model term, so both poly() time
  # coefficients share their term's value; coefficients are matched
  # to terms by dropping the poly() degree suffix.
  if (requireNamespace("r2glmm", quietly = TRUE)) {
    sp_r2 <- purrr::imap_dfr(sel_fits, function(m, r) {
      pos <- responses$positive[responses$resp == r]
      sp <- r2glmm::r2beta(m,
        method = "sgv",
        data = prep_data_apriori(r, pos),
        partial = TRUE
      )
      tibble(
        response = r, model_term = as.character(sp$Effect),
        semi_partial_R2 = sp$Rsq, lower_CL = sp$lower.CL,
        upper_CL = sp$upper.CL
      )
    })
    write_ms_table(
      sp_r2 %>% mutate(response = resp_lab(response)) %>%
        arrange(response, desc(semi_partial_R2)),
      "table_semi_partial_r2",
      "Semi-partial R2 by model term (Results text)"
    )
    table_s2 <- table_s2 %>%
      mutate(
        model_term = gsub("(raw = TRUE\\))[12]", "\\1", term)
      ) %>%
      left_join(
        sp_r2 %>% select(response, model_term,
          semi_partial_R2_term = semi_partial_R2
        ),
        by = c("response", "model_term")
      ) %>%
      select(-model_term)
  } else {
    cat("  r2glmm not installed -> semi-partial R2 omitted from S2\n")
  }
  table_s2 <- table_s2 %>%
    mutate(response = resp_lab(response)) %>%
    rename(Response = response, Term = term)
  write_ms_table(
    table_s2, "tableS2_coefficients",
    "Table S2 (tab:S2coef): selected-model coefficients"
  )

  ## 11.5 Hypothesis tests ----
  write_ms_table(
    hyp_tests %>% mutate(response = resp_lab(response)),
    "table_hypothesis_tests",
    "New table: retention, intensity and group-drop tests"
  )

  ## 11.6 Cross-validation table ----
  write_ms_table(
    cv_results %>%
      transmute(
        Response = resp_lab(response), n, Spearman = spearman,
        RMSE = rmse, R2 = r2_oos
      ),
    "table_cv_performance",
    "Table (tab:cvPerf): grouped cross-validation"
  )

  ## 11.7 Tables 4-5 and Figures 3-4: recovery ----
  if (length(boot_summ)) {
    ref_uncond <- boot_tables$uncond_conv %>%
      group_by(response) %>%
      summarise(ref_med = ref_med[1], .groups = "drop")
    cross_m3 <- curve_crossings(boot_tables$uncond_pred, ref_uncond)
    # Share of replicates whose selected model has an intensity term:
    # crossings from H1/M0 replicates are not recovery from harvest.
    prop_int <- boot_tables$hyp_freq %>%
      group_by(response) %>%
      summarise(
        `Intensity selected (% reps)` =
          round(100 * sum(freq[hypothesis %in% c("H2", "H3")])),
        .groups = "drop"
      )
    conv_cells <- boot_tables$uncond_conv %>%
      left_join(cross_m3, by = c("response", "dnbr_raw")) %>%
      mutate(
        bin = dnbr_labels[match(dnbr_raw, dnbr_levels)],
        first = fmt_ci(cross1, conv_lwr, conv_upr),
        second = fmt_ci(cross2, conv2_lwr, conv2_upr)
      )
    wide_cells <- function(col) {
      conv_cells %>%
        select(response, bin, all_of(col)) %>%
        tidyr::pivot_wider(
          names_from = bin,
          values_from = all_of(col)
        ) %>%
        left_join(prop_int, by = "response") %>%
        mutate(response = factor(resp_lab(response),
          levels = unname(y_labels)
        )) %>%
        arrange(response) %>%
        rename(Response = response) %>%
        select(
          Response, any_of(dnbr_labels),
          `Intensity selected (% reps)`
        )
    }
    write_ms_table(
      wide_cells("first"), "table4_first_crossing",
      "Table 4 (tab:firstCross): first baseline crossing"
    )
    write_ms_table(
      wide_cells("second"), "table5_second_crossing",
      "Table 5 (tab:secondCross): second baseline crossing"
    )

    panel_groups <- list(
      figure3_recovery_taxonomic = c("richness", "shan"),
      figure4_recovery_functional = c("FRic", "FEve", "FDiv", "FDis")
    )
    panel_dims <- list(
      figure3_recovery_taxonomic = c(10, 4),
      figure4_recovery_functional = c(10, 8)
    )
    for (grp in names(panel_groups)) {
      figs <- purrr::compact(uncond_figs[panel_groups[[grp]]])
      if (!length(figs)) {
        next
      }
      g <- patchwork::wrap_plots(figs, ncol = 2) +
        patchwork::plot_layout(guides = "collect") +
        patchwork::plot_annotation(tag_levels = "a") &
        theme(legend.position = "right")
      f <- ms_file(ms_fig_dir, grp, ".png")
      ggsave(f, g,
        width = panel_dims[[grp]][1],
        height = panel_dims[[grp]][2], dpi = 300
      )
      ms_index <- bind_rows(ms_index, tibble(
        item = if (grepl("taxonomic", grp)) {
          "Figure 3 (fig:recovTax)"
        } else {
          "Figure 4 (fig:recovFunc)"
        },
        file = f
      ))
    }

    ## 11.8 m2 vs m3 comparison (for the response letter) ----
    # Pinned m2 bootstrap; crossings use the same median-curve rule.
    m2_env <- new.env()
    load(m2_boot_file, envir = m2_env)
    ref_m2 <- m2_env$conv_ci_all %>%
      group_by(response) %>%
      summarise(ref_med = ref_med[1], .groups = "drop")
    cross_m2 <- curve_crossings(m2_env$pred_ci_all, ref_m2)
    cmp_cross <- cross_m2 %>%
      rename(m2_first = cross1, m2_second = cross2) %>%
      full_join(
        cross_m3 %>% rename(
          m3_first = cross1,
          m3_second = cross2
        ),
        by = c("response", "dnbr_raw")
      ) %>%
      mutate(
        bin = dnbr_labels[match(dnbr_raw, dnbr_levels)],
        first_diff = m3_first - m2_first,
        flag = (!is.na(first_diff) & abs(first_diff) > 2) |
          (is.na(m2_first) != is.na(m3_first)) |
          (is.na(m2_second) != is.na(m3_second))
      ) %>%
      select(
        response, bin, m2_first, m3_first, first_diff, m2_second,
        m3_second, flag
      )
    write_ms_table(cmp_cross, "compare_crossings_m2_m3",
      "Comparison: m2 vs m3 baseline crossings",
      dir = cmp_dir
    )
    cat(
      "  flagged response x bin changes:", sum(cmp_cross$flag),
      "\n"
    )
  }

  ## 11.9 Model and CV comparison ----
  m2_cv <- load_obj(m2_cv_file)
  cmp_models <- tibble(
    response = responses$resp,
    m2_formula = purrr::map_chr(m2_formulas, fmt_formula),
    m3_formula = purrr::map_chr(
      m3_formulas[responses$resp],
      fmt_formula
    )
  ) %>%
    left_join(
      sel_rows %>% select(response,
        m3_model = model,
        m3_R2m = R2m, m3_R2c = R2c
      ),
      by = "response"
    ) %>%
    left_join(
      m2_cv %>% select(response,
        m2_spearman = spearman,
        m2_rmse = rmse, m2_r2_oos = r2_oos
      ),
      by = "response"
    ) %>%
    left_join(
      cv_results %>% select(response,
        m3_spearman = spearman,
        m3_rmse = rmse, m3_r2_oos = r2_oos
      ),
      by = "response"
    )
  write_ms_table(cmp_models, "compare_models_m2_m3",
    "Comparison: m2 vs m3 formulas, R2 and CV",
    dir = cmp_dir
  )

  ## 11.10 Static figures and index ----
  # The Figure 2 PDF lives in 4_writing/, which a public copy of the
  # repository may not include. A missing static figure is skipped
  # with a message; it feeds no table or result.
  for (nm in names(static_figs)) {
    if (!file.exists(static_figs[[nm]])) {
      message(
        "Static figure not found, skipped: ", static_figs[[nm]]
      )
      next
    }
    ext <- tools::file_ext(nm)
    dest <- ms_file(
      ms_fig_dir, tools::file_path_sans_ext(nm),
      paste0(".", ext)
    )
    stopifnot(file.copy(static_figs[[nm]], dest, overwrite = TRUE))
    ms_index <- bind_rows(ms_index, tibble(
      item = paste0(if (grepl("figure1", nm)) {
        "Figure 1"
      } else {
        "Figure 2"
      }, " (copied from ", static_figs[[nm]], ")"),
      file = dest
    ))
  }
  writeLines(
    c(
      "# Manuscript outputs index", "",
      sprintf(
        "_Generated %s, bootstrap run id `%s`._", run_date,
        boot_run_id
      ), "",
      md_tab(ms_index %>% arrange(item))
    ),
    ms_file(ms_tab_dir, "manuscript_outputs_index", ".md")
  )
  print(ms_index)
}
section_msg(11, "Manuscript tables & figures", "DONE")

# 12. Convergence check with allFit (m3e) ----
section_msg(12, "Convergence check (m3e)", "START")
# Refit every flagged full-data candidate with all available
# optimizers (lme4::allFit). A warning is a false positive when all
# successful optimizers agree on the fixed effects and the
# log-likelihood; otherwise the model is refitted with nAGQ = 0 and
# maxfun = 2e5, and excluded from weights if that also fails. optimx
# and dfoptim are not installed, so allFit uses five optimizers.
# `tag` and `date` default to m3e; Section 19 passes the m3f ones.
m3e_path <- function(sub, stem, ext, tag = m3e_tag, date = m3e_date) {
  file.path(
    out_dir, sub,
    paste0(stem, "_", tag, "_", date, ext)
  )
}
m3e_index <- tibble(item = character(), file = character())

#' Write an m3e table as .csv (and optionally .md) and index it
#'
#' @param df data.frame. Table to write.
#' @param sub character. Subfolder of `out_dir`.
#' @param stem character. File stem.
#' @param item character. Description for the index.
#' @param md logical. Also write a markdown copy.
#' @param tag,date File-name tag and date stamp (m3e by default).
#' @return The .csv path, invisibly.
#'
#' @example
#' m3e_write(head(mtcars), "tables", "demo", "Demo", md = TRUE)
m3e_write <- function(df, sub, stem, item, md = FALSE,
                      tag = m3e_tag, date = m3e_date) {
  dir.create(file.path(out_dir, sub),
    showWarnings = FALSE,
    recursive = TRUE
  )
  files <- m3e_path(sub, stem, ".csv", tag, date)
  write.csv(df, files, row.names = FALSE)
  if (md) {
    md_file <- m3e_path(sub, stem, ".md", tag, date)
    writeLines(c(paste0("**", item, "**"), "", md_tab(df)), md_file)
    files <- c(files, md_file)
  }
  m3e_index <<- bind_rows(
    m3e_index,
    tibble(item = item, file = files)
  )
  invisible(files[1])
}

#' Save an m3e figure as .png (and optionally .pdf) and index it
#'
#' @param g ggplot or patchwork object.
#' @param sub character. Subfolder of `out_dir`.
#' @param stem character. File stem.
#' @param item character. Description for the index.
#' @param width,height numeric. Size in inches.
#' @param pdf logical. Also write a .pdf copy.
#' @param tag,date File-name tag and date stamp (m3e by default).
#' @return The .png path, invisibly.
#'
#' @example
#' m3e_save_fig(g, "figures", "demo", "Demo", 7, 4)
m3e_save_fig <- function(g, sub, stem, item, width, height,
                         pdf = FALSE, tag = m3e_tag,
                         date = m3e_date) {
  dir.create(file.path(out_dir, sub),
    showWarnings = FALSE,
    recursive = TRUE
  )
  files <- m3e_path(sub, stem, ".png", tag, date)
  ggsave(files, g, width = width, height = height, dpi = 300)
  if (pdf) {
    pdf_file <- m3e_path(sub, stem, ".pdf", tag, date)
    # cairo_pdf embeds fonts; the default pdf() device leaves
    # Helvetica and Symbol unembedded, so the Delta in the legend
    # title can be lost when the figure is converted.
    ggsave(pdf_file, g,
      width = width, height = height,
      device = cairo_pdf
    )
    files <- c(files, pdf_file)
  }
  m3e_index <<- bind_rows(
    m3e_index,
    tibble(item = item, file = files)
  )
  invisible(files[1])
}

# Saved full-data candidate fits for one response.
load_cand_fits <- function(r) {
  readRDS(latest_output(
    "models",
    paste0("^cand_", r, "_m3_.*\\.rds$")
  ))
}
model_set <- function(habitat) {
  if_else(grepl(mediator_group, habitat), "mediated", "total")
}

#' Classify one allFit result as a false positive or a real failure
#'
#' @param a list. Fixed effects, log-likelihoods and messages from
#'   `summary(allFit())` for one model.
#' @return list: per-optimizer tibble and the agreement verdict.
#'
#' @example
#' classify_allfit(af_out[[1]])
classify_allfit <- function(a) {
  n_ok <- sum(a$which_ok)
  if (n_ok == 0) {
    return(list(
      per_opt = tibble(
        response = a$response, model = a$model,
        optimizer = "none", logLik = NA_real_,
        max_rel_diff_fixef = NA_real_,
        message = "all optimizers failed"
      ),
      agree = FALSE, n_ok = 0L
    ))
  }
  fe <- a$fixef
  ref <- apply(fe, 2, median)
  rel <- abs(sweep(fe, 2, ref)) /
    matrix(pmax(abs(ref), allfit_rel_floor), nrow(fe), ncol(fe),
      byrow = TRUE
    )
  ll <- a$llik[rownames(fe)]
  per_opt <- tibble(
    response = a$response, model = a$model,
    optimizer = rownames(fe), logLik = unname(ll),
    max_rel_diff_fixef = apply(rel, 1, max),
    message = unname(unlist(a$msgs[rownames(fe)]))
  )
  agree <- n_ok >= 2 && max(rel) < allfit_fixef_tol &&
    diff(range(ll)) < allfit_loglik_tol
  list(per_opt = per_opt, agree = agree, n_ok = n_ok)
}

if (run_m3e) {
  ## 12.1 allFit on flagged models ----
  flagged <- selection_all %>%
    filter(!converged, !is.na(AICc)) %>%
    select(response, model)
  cat("  flagged full-data fits:", nrow(flagged), "\n")
  allfit_file <- m3e_path("models", "allfit_flagged", ".rds")
  if (file.exists(allfit_file)) {
    af_out <- readRDS(allfit_file)
    cat("  reusing", allfit_file, "\n")
  } else {
    # Stored calls hold the symbols `family`, `optimizer`, `maxfun`
    # and `nagq` (local to fit_model()), which do not exist on the
    # workers. They are replaced so allFit can re-evaluate each
    # call: nAGQ takes the value the fit used (fits saved before
    # fit_model() gained `nagq` lack it, so this is a no-op there),
    # and the modelling rows are passed explicitly.
    tasks <- list()
    for (r in unique(flagged$response)) {
      cand <- load_cand_fits(r)
      pos <- responses$positive[responses$resp == r]
      d_r <- prep_data_apriori(r, pos)
      for (nm in flagged$model[flagged$response == r]) {
        m <- cand$fits[[nm]]$model
        m@call$family <- get_family(r)
        m@call$control <- NULL
        m@call$nAGQ <- m@devcomp$dims[["nAGQ"]]
        tasks[[length(tasks) + 1]] <- list(
          response = r, model = nm, fit = m, data = d_r
        )
      }
      rm(cand)
    }
    cl <- parallel::makeCluster(min(n_workers, length(tasks)))
    invisible(parallel::clusterEvalQ(cl, {
      suppressPackageStartupMessages(library(lme4))
      NULL
    }))
    af_out <- parallel::parLapplyLB(cl, tasks, function(t) {
      af <- lme4::allFit(t$fit, data = t$data, verbose = FALSE)
      s <- summary(af)
      list(
        response = t$response, model = t$model,
        which_ok = s$which.OK, fixef = s$fixef, llik = s$llik,
        msgs = lapply(s$msgs, function(x) {
          if (is.null(x)) "none" else paste(x, collapse = " | ")
        })
      )
    })
    parallel::stopCluster(cl)
    rm(tasks)
    saveRDS(af_out, allfit_file)
  }

  ## 12.2 Verdicts and nAGQ = 0 refits ----
  verdict_file <- m3e_path("models", "convergence_verdicts", ".rds")
  if (file.exists(verdict_file)) {
    conv_check <- readRDS(verdict_file)
  } else {
    conv_check <- purrr::map_dfr(af_out, function(a) {
      cls <- classify_allfit(a)
      if (cls$agree) {
        return(cls$per_opt %>% mutate(verdict = "false_positive"))
      }
      pos <- responses$positive[responses$resp == a$response]
      f <- load_cand_fits(a$response)$cands %>%
        filter(model == a$model) %>%
        pull(formula)
      refit <- fit_model(f[[1]], prep_data_apriori(a$response, pos),
        get_family(a$response),
        retry = FALSE,
        nagq = 0L, maxfun = 2e5
      )
      ok0 <- !is.null(refit$model) && refit$converged
      bind_rows(
        cls$per_opt,
        tibble(
          response = a$response, model = a$model,
          optimizer = "bobyqa_nAGQ0",
          logLik = if (is.null(refit$model)) {
            NA_real_
          } else {
            as.numeric(logLik(refit$model))
          },
          max_rel_diff_fixef = NA_real_,
          message = if (nzchar(refit$warnings)) {
            refit$warnings
          } else {
            "none"
          }
        )
      ) %>%
        mutate(verdict = if (ok0) "resolved_nAGQ0" else "failed")
    })
    saveRDS(conv_check, verdict_file)
  }
  m3e_write(
    conv_check %>%
      select(
        response, model, optimizer, logLik,
        max_rel_diff_fixef, verdict, message
      ),
    "tables", "convergence_check",
    "Convergence check: allFit refits of flagged models"
  )
  print(conv_check %>% distinct(response, model, verdict) %>%
    count(verdict))

  ## 12.3 Selection tables with verdicts applied ----
  # Fits that remain failed are excluded from ranking and weights
  # for that model only (flagged_ok = FALSE).
  verdicts <- conv_check %>% distinct(response, model, verdict)
  selection_m3e <- selection_all %>%
    left_join(verdicts, by = c("response", "model")) %>%
    mutate(
      conv_verdict = case_when(
        !is.na(verdict) ~ verdict,
        is.na(AICc) ~ "no_fit",
        converged ~ "converged",
        TRUE ~ "unchecked"
      ),
      converged = conv_verdict %in%
        c("converged", "false_positive", "resolved_nAGQ0"),
      set = model_set(habitat)
    ) %>%
    select(-verdict) %>%
    group_split(response) %>%
    purrr::map_dfr(rank_and_select, flagged_ok = FALSE)
  m3e_write(
    selection_m3e %>%
      select(
        response, set, model, hypothesis, habitat, df, logLik,
        AICc, dAICc, weight, R2m, R2c, conv_verdict, converged,
        eligible, in_top_set, selected, n_obs
      ),
    "tables", "selection_all",
    "Selection table with convergence verdicts applied"
  )
  m3e_write(
    selection_m3e %>%
      group_by(response) %>%
      summarise(
        aicc_best = model[which.min(if_else(eligible, AICc, Inf))],
        n_top_set = sum(in_top_set),
        top_set = paste(model[in_top_set], collapse = ", "),
        selected = model[selected],
        n_excluded = sum(!eligible),
        .groups = "drop"
      ),
    "tables", "selection_rule_log",
    "Selection rule log with convergence verdicts applied"
  )
}
section_msg(12, "Convergence check (m3e)", "DONE")

# 13. Hypothesis weights: total and mediated sets (m3e) ----
section_msg(13, "Hypothesis weights (m3e)", "START")
# Total set: M0 and H1-H3 crossed with {none, LC, SP, LC_SP}.
# Mediated set: the H1-H3 models whose habitat set includes VS.
# dAICc and Akaike weights are recomputed within each set from the
# existing fits (no refitting).

#' Summarise hypothesis support within one candidate set
#'
#' @param tab tibble. Selection table with `set` and `eligible`.
#' @param which_set character. "total" or "mediated".
#' @return tibble per response x hypothesis: best model, its dAICc
#'   and R2m, summed Akaike weight, and ER_intensity, the evidence
#'   ratio of H2 + H3 against H1.
#'
#' @example
#' summarise_hypotheses(selection_m3e, "total")
summarise_hypotheses <- function(tab, which_set) {
  tab %>%
    filter(set == which_set, eligible) %>%
    group_by(response) %>%
    mutate(
      dAICc_set = AICc - min(AICc),
      w_set = exp(-dAICc_set / 2) / sum(exp(-dAICc_set / 2))
    ) %>%
    group_by(response, hypothesis) %>%
    summarise(
      best_model = model[which.min(AICc)],
      dAICc = min(dAICc_set),
      sum_weight = sum(w_set),
      R2m_best = R2m[which.min(AICc)],
      n_models = n(),
      .groups = "drop"
    ) %>%
    group_by(response) %>%
    mutate(
      ER_intensity = sum(sum_weight[hypothesis %in% c("H2", "H3")]) /
        sum(sum_weight[hypothesis == "H1"])
    ) %>%
    ungroup()
}

#' Apply the pre-specified selection rule within one set
#'
#' @param tab tibble. Selection table with `set`.
#' @param which_set character. "total" or "mediated".
#' @return tibble: response and the selected model in that set.
#'
#' @example
#' select_in_set(selection_m3e, "total")
select_in_set <- function(tab, which_set) {
  tab %>%
    filter(set == which_set) %>%
    group_split(response) %>%
    purrr::map_dfr(function(x) {
      rank_and_select(x, flagged_ok = FALSE) %>%
        filter(selected) %>%
        select(response, selected_in_set = model)
    })
}

if (run_m3e) {
  hyp_weights <- purrr::map(
    c(total = "total", mediated = "mediated"),
    function(s) {
      summarise_hypotheses(selection_m3e, s) %>%
        left_join(select_in_set(selection_m3e, s),
          by = "response"
        ) %>%
        mutate(set = s, .after = response)
    }
  )
  # Weights must sum to 1 within each response and set.
  for (s in names(hyp_weights)) {
    w_sum <- hyp_weights[[s]] %>%
      group_by(response) %>%
      summarise(w = sum(sum_weight), .groups = "drop")
    stopifnot(all(abs(w_sum$w - 1) < 1e-8))
    m3e_write(hyp_weights[[s]], "tables",
      paste0("hypothesis_weights_", s),
      paste0("Hypothesis weights, ", s, " set"),
      md = TRUE
    )
  }
  print(hyp_weights$total)
}
section_msg(13, "Hypothesis weights (m3e)", "DONE")

# 14. Estimation models, sensitivity and bootstrap curves (m3e) ----
section_msg(14, "Estimation & sensitivity curves (m3e)", "START")
# Recovery curves from the pre-specified estimation model
# (H2_LC_SP), its H3 alternative, the best H2 without VS
# (re-selected in each replicate) and the unconditional curves
# (each replicate's selected model within the total set), all from
# the saved bootstrap chunks. Within-replicate selection keeps the
# original bootstrap's eligibility rule (include_flagged).

#' Select the best H2 variant without vegetation structure
#'
#' Applies the pre-specified rule to `sensitivity_set` only.
#'
#' @param tab tibble. Selection rows for one response (or one
#'   bootstrap replicate).
#' @param flagged_ok logical. Rank fits with convergence warnings.
#' @return The selected row.
#'
#' @example
#' select_best_h2(filter(selection_m3e, response == "FDiv"))
select_best_h2 <- function(tab, flagged_ok = FALSE) {
  tab %>%
    filter(model %in% sensitivity_set) %>%
    rank_and_select(flagged_ok = flagged_ok) %>%
    filter(selected)
}

m3e_models <- unique(c(
  estimation_model, alt_estimation_model,
  sensitivity_set, mediated_model
))
approach_labels <- c(
  estimation = estimation_model,
  H3 = alt_estimation_model,
  bestH2_total = "best total-set H2",
  unconditional = "unconditional (total set)"
)

#' Summarise the m3e bootstrap quantities for one response
#'
#' Verifies that the chunks hold every required model, then builds
#' curves and recovery years for each approach, the mediation
#' ratios, intensity coefficients and selection frequencies.
#'
#' @param resp character. Response name.
#' @return list of tibbles.
#'
#' @example
#' boot_m3e("FDiv")
boot_m3e <- function(resp) {
  files <- chunk_files_for(resp)
  if (!length(files)) {
    stop(
      "No bootstrap chunks for ", resp, " (run id ",
      boot_run_id, ")"
    )
  }
  chunks <- lapply(files, readRDS)
  pick <- function(x) bind_rows(lapply(chunks, `[[`, x))
  parts <- list(
    stats = pick("stats"), coefs = pick("coefs"),
    pred = pick("pred"), conv = pick("conv")
  )
  errors <- pick("errors")
  rm(chunks)

  # Task 0: every part holds the columns and models used here.
  need_cols <- list(
    stats = c(
      "rep", "model", "hypothesis", "habitat", "df", "AICc",
      "converged"
    ),
    coefs = c("rep", "model", "term", "estimate"),
    pred = c("rep", "model", "timelag_raw", "dnbr_raw", "pred"),
    conv = c(
      "rep", "model", "dnbr_raw", "conv_year", "conv_year2",
      "ref_mean"
    )
  )
  for (k in names(need_cols)) {
    miss <- setdiff(need_cols[[k]], names(parts[[k]]))
    if (length(miss)) {
      stop(
        resp, ": chunk part '", k, "' lacks ",
        paste(miss, collapse = ", ")
      )
    }
    miss_m <- setdiff(m3e_models, parts[[k]]$model)
    if (length(miss_m)) {
      stop(
        resp, ": chunk part '", k, "' lacks models ",
        paste(miss_m, collapse = ", "), " (bootstrap rerun needed)"
      )
    }
  }
  stats <- parts$stats %>% mutate(set = model_set(habitat))
  coefs <- parts$coefs
  pred <- parts$pred
  conv <- parts$conv
  n_attempted <- n_distinct(stats$rep) + nrow(errors)

  fail <- stats %>%
    filter(model %in% m3e_models) %>%
    group_by(model) %>%
    summarise(
      n_reps = n(),
      fit_error_rate = mean(is.na(AICc)),
      conv_warning_rate = mean(!converged & !is.na(AICc)),
      .groups = "drop"
    ) %>%
    mutate(
      response = resp,
      replicate_error_rate = nrow(errors) / n_attempted,
      .before = 1
    )

  # Within-replicate selections.
  per_rep <- split(stats, stats$rep)
  uncond_sel <- purrr::map_dfr(per_rep, function(s) {
    rank_and_select(filter(s, set == "total"),
      flagged_ok = include_flagged
    ) %>%
      filter(selected) %>%
      select(rep, model, hypothesis)
  })
  best_h2_sel <- purrr::map_dfr(per_rep, function(s) {
    select_best_h2(s, flagged_ok = include_flagged) %>%
      select(rep, model)
  })
  reps <- sort(unique(stats$rep))
  selections <- list(
    estimation = tibble(rep = reps, model = estimation_model),
    H3 = tibble(rep = reps, model = alt_estimation_model),
    bestH2_total = best_h2_sel,
    unconditional = select(uncond_sel, rep, model)
  )
  curves <- purrr::imap(selections, function(sel, nm) {
    list(
      pred = pred %>%
        semi_join(sel, by = c("rep", "model")) %>%
        group_by(timelag_raw, dnbr_raw) %>%
        summarise_pred() %>%
        mutate(response = resp, approach = nm),
      conv = conv %>%
        semi_join(sel, by = c("rep", "model")) %>%
        group_by(dnbr_raw) %>%
        summarise_conv() %>%
        mutate(response = resp, approach = nm)
    )
  })
  rec_years <- purrr::map_dfr(curves, function(cu) {
    ref <- cu$conv %>%
      group_by(response) %>%
      summarise(ref_med = ref_med[1], .groups = "drop")
    curve_crossings(cu$pred, ref) %>%
      left_join(cu$conv, by = c("response", "dnbr_raw"))
  }) %>%
    mutate(bin = dnbr_labels[match(dnbr_raw, dnbr_levels)])

  # Intensity coefficient with and without vegetation structure.
  b <- coefs %>%
    filter(
      term == "dNBR_perc",
      model %in% c(estimation_model, mediated_model)
    ) %>%
    select(rep, model, estimate) %>%
    tidyr::pivot_wider(names_from = model, values_from = estimate)
  b_tot <- b[[estimation_model]]
  b_med <- b[[mediated_model]]
  att <- 1 - b_med / b_tot
  q <- function(x, p) unname(quantile(x, p, na.rm = TRUE))

  list(
    fail = fail,
    pred = bind_rows(purrr::map(curves, "pred")),
    conv = bind_rows(purrr::map(curves, "conv")),
    rec_years = rec_years,
    mediation = tibble(
      response = resp,
      beta_total_boot_med = median(b_tot, na.rm = TRUE),
      beta_mediated_boot_med = median(b_med, na.rm = TRUE),
      attenuation_med = median(att, na.rm = TRUE),
      attenuation_lwr = q(att, 0.025),
      attenuation_upr = q(att, 0.975),
      n_reps = sum(!is.na(att))
    ),
    beta_boot = tibble(
      response = resp, beta_boot_med = median(b_tot, na.rm = TRUE),
      beta_boot_lwr = q(b_tot, 0.025),
      beta_boot_upr = q(b_tot, 0.975)
    ),
    coef_ci = coefs %>%
      filter(model %in% c(estimation_model, alt_estimation_model)) %>%
      group_by(model, term) %>%
      summarise(
        boot_med = median(estimate),
        boot_lwr = q(estimate, 0.025),
        boot_upr = q(estimate, 0.975), .groups = "drop"
      ) %>%
      mutate(response = resp, .before = 1),
    variant_freq = best_h2_sel %>%
      count(model) %>%
      mutate(response = resp, freq = n / sum(n), .before = 1),
    hyp_freq_total = uncond_sel %>%
      count(hypothesis) %>%
      mutate(response = resp, freq = n / sum(n), .before = 1)
  )
}

if (run_m3e) {
  ## 14.1 Full-data sensitivity choice ----
  best_h2_full <- selection_m3e %>%
    group_split(response) %>%
    purrr::map_dfr(select_best_h2) %>%
    select(response, model, df, AICc,
      dAICc_within_set = dAICc,
      R2m, R2c, conv_verdict
    )
  m3e_write(
    best_h2_full, "tables", "bestH2_total_selected",
    "Best total-set H2 variant chosen on the full data"
  )

  ## 14.2 Bootstrap summaries ----
  m3e_boot <- purrr::map(setNames(nm = responses$resp), boot_m3e)
  boot_tab <- function(k) bind_rows(purrr::map(m3e_boot, k))
  boot_fail <- boot_tab("fail")
  print(boot_fail)
  bad <- boot_fail %>%
    filter(fit_error_rate > max_boot_fail |
      replicate_error_rate > max_boot_fail)
  if (nrow(bad)) {
    stop(
      "Bootstrap failure rate above ", max_boot_fail, " for: ",
      paste(unique(paste(bad$response, bad$model)),
        collapse = "; "
      )
    )
  }
  m3e_write(
    boot_fail, "tables", "bootstrap_failure_rates",
    "Bootstrap fit errors and convergence warnings"
  )
  rec_all <- boot_tab("rec_years")
  rec_cols <- c(
    "response", "approach", "bin", "dnbr_raw", "cross1",
    "conv_med", "conv_lwr", "conv_upr",
    "prop_no_recovery", "cross2", "conv2_med",
    "conv2_lwr", "conv2_upr", "prop_second", "ref_med",
    "ref_lwr", "ref_upr", "n_reps"
  )
  rec_files <- c(
    estimation = "recovery_years_estimation",
    H3 = "recovery_years_H3",
    unconditional = "recovery_years_unconditional",
    bestH2_total = "recovery_years_bestH2_total"
  )
  for (a in names(rec_files)) {
    m3e_write(
      rec_all %>% filter(approach == a) %>%
        select(all_of(rec_cols)),
      "tables", rec_files[[a]],
      paste0("Recovery years: ", approach_labels[[a]])
    )
  }
  m3e_write(
    boot_tab("variant_freq"), "tables",
    "bestH2_variant_freq",
    "Bootstrap selection frequency of the H2 variants"
  )
  m3e_write(
    boot_tab("hyp_freq_total"), "tables",
    "hypothesis_freq_total",
    "Bootstrap hypothesis frequency within the total set"
  )

  ## 14.3 Recovery comparison across approaches ----
  est_years <- rec_all %>%
    filter(approach == "estimation") %>%
    select(response, dnbr_raw,
      e_cross = cross1, e_lwr = conv_lwr,
      e_upr = conv_upr
    )
  compare_rec <- rec_all %>%
    left_join(est_years, by = c("response", "dnbr_raw")) %>%
    mutate(
      diff_vs_estimation = cross1 - e_cross,
      ci_overlap = !(conv_lwr > e_upr | conv_upr < e_lwr),
      flag = approach != "estimation" &
        ((!is.na(diff_vs_estimation) & abs(diff_vs_estimation) > 2) |
          (!is.na(ci_overlap) & !ci_overlap) |
          (is.na(cross1) != is.na(e_cross))),
      first_crossing = fmt_ci(cross1, conv_lwr, conv_upr),
      approach = factor(approach, levels = names(approach_labels))
    ) %>%
    arrange(
      factor(response, levels = responses$resp), dnbr_raw,
      approach
    ) %>%
    transmute(response, bin,
      approach = approach_labels[approach],
      first_crossing, cross1, conv_lwr, conv_upr,
      diff_vs_estimation, ci_overlap, flag
    )
  m3e_write(compare_rec, "tables", "compare_recovery_models",
    "First crossing by approach, with flags",
    md = TRUE
  )
  cat(
    "  flagged response x bin x approach rows:",
    sum(compare_rec$flag), "\n"
  )

  ## 14.4 Mediation and intensity effect ----
  sc_n <- scale_attrs$dNBR_perc[["scale"]]
  pct_step <- function(b) 100 * (exp(b * nbr_step / sc_n) - 1)
  full_coefs <- list()
  full_effect <- purrr::map_dfr(responses$resp, function(r) {
    fits <- load_cand_fits(r)$fits
    cf <- purrr::map(
      setNames(nm = c(
        estimation_model, alt_estimation_model,
        mediated_model
      )),
      function(m) summary(fits[[m]]$model)$coefficients
    )
    full_coefs[[r]] <<- purrr::imap_dfr(
      cf[c(estimation_model, alt_estimation_model)],
      function(x, m) {
        tibble(
          response = r, model = m, term = rownames(x),
          estimate = x[, 1], se = x[, 2], statistic = x[, 3],
          p_value = x[, 4]
        )
      }
    )
    row_t <- selection_m3e %>%
      filter(response == r, model == estimation_model)
    row_m <- selection_m3e %>%
      filter(response == r, model == mediated_model)
    tibble(
      response = r,
      beta = cf[[estimation_model]]["dNBR_perc", 1],
      se = cf[[estimation_model]]["dNBR_perc", 2],
      beta_mediated = cf[[mediated_model]]["dNBR_perc", 1],
      R2m = row_t$R2m, R2c = row_t$R2c,
      dAICc_add_VS = row_m$AICc - row_t$AICc,
      dR2m_add_VS = row_m$R2m - row_t$R2m
    )
  })
  intensity_effect <- full_effect %>%
    left_join(boot_tab("beta_boot"), by = "response") %>%
    transmute(
      response, beta, se,
      wald_lwr = beta - 1.96 * se, wald_upr = beta + 1.96 * se,
      beta_boot_med, beta_boot_lwr, beta_boot_upr,
      pct_per_10pt = pct_step(beta),
      pct_per_10pt_boot_lwr = pct_step(beta_boot_lwr),
      pct_per_10pt_boot_upr = pct_step(beta_boot_upr),
      R2m, R2c
    )
  m3e_write(
    intensity_effect, "tables", "intensity_effect",
    paste0(
      "RdNBR effect in ", estimation_model,
      " (log link; % change per 10 points)"
    )
  )
  mediation <- full_effect %>%
    transmute(response,
      beta_total = beta, beta_mediated,
      attenuation_full = 1 - beta_mediated / beta,
      dAICc_add_VS, dR2m_add_VS
    ) %>%
    left_join(boot_tab("mediation"), by = "response")
  m3e_write(
    mediation, "tables", "mediation_VS",
    paste0(
      "Attenuation of the RdNBR effect when VS is ",
      "added (", mediated_model, " vs ",
      estimation_model, ")"
    )
  )
  coef_est <- bind_rows(full_coefs) %>%
    mutate(
      wald_lwr = estimate - 1.96 * se,
      wald_upr = estimate + 1.96 * se
    ) %>%
    left_join(boot_tab("coef_ci"),
      by = c("response", "model", "term")
    )

  ## 14.5 Recovery figures and check plots ----
  m3_summ_file <- boot_out("validation", "boot_sel_summary", ".rds")
  m3_uncond <- if (file.exists(m3_summ_file)) {
    readRDS(m3_summ_file)$uncond_pred
  } else {
    NULL
  }
  pred_all <- boot_tab("pred")
  conv_all <- boot_tab("conv")
  variant_freq <- boot_tab("variant_freq")
  est_figs <- list()
  h3_figs <- list()
  check_pages <- list()
  for (r in responses$resp) {
    ylab <- y_labels[[r]]
    get_ap <- function(tab, a) {
      filter(tab, response == r, approach == a)
    }
    # Same y-axis as the m3 recovery figure for this response.
    ylim_r <- if (is.null(m3_uncond)) {
      NULL
    } else {
      m3_r <- filter(m3_uncond, response == r)
      range(c(
        m3_r$lwr, m3_r$upr,
        get_ap(pred_all, "estimation")$lwr,
        get_ap(pred_all, "estimation")$upr
      ))
    }
    est_figs[[r]] <- plot_recovery(
      get_ap(pred_all, "estimation"), get_ap(conv_all, "estimation"),
      ylab,
      overlay = get_ap(pred_all, "unconditional")
    )
    h3_figs[[r]] <- plot_recovery(
      get_ap(pred_all, "H3"),
      get_ap(conv_all, "H3"), ylab
    )
    m3e_save_fig(
      est_figs[[r]] + labs(title = paste0(
        estimation_model, " (solid) and unconditional curves ",
        "(dashed)"
      )),
      "figures", paste0("recovery_", r, "_estimation"),
      paste0("Recovery curves, ", estimation_model, ": ", r), 7, 4
    )
    m3e_save_fig(
      h3_figs[[r]] + labs(title = alt_estimation_model),
      "figures", paste0("recovery_", r, "_H3"),
      paste0("Recovery curves, ", alt_estimation_model, ": ", r),
      7, 4
    )

    # Panel A: estimation (solid) vs best total-set H2 (dashed).
    pa <- plot_recovery(
      get_ap(pred_all, "estimation"), get_ap(conv_all, "estimation"),
      ylab, paste0(
        "A. ", estimation_model,
        " (solid) vs best total-set H2 (dashed)"
      ),
      overlay = get_ap(pred_all, "bestH2_total"), ylim = ylim_r
    )
    # Panel B: the same curves faceted by intensity bin.
    curve_lab <- setNames(
      c("solid", "dashed"),
      c(estimation_model, "best total-set H2")
    )
    pb_dat <- bind_rows(
      get_ap(pred_all, "estimation") %>%
        mutate(curve = estimation_model),
      get_ap(pred_all, "bestH2_total") %>%
        mutate(curve = "best total-set H2")
    ) %>%
      mutate(bin = factor(dnbr_labels[match(dnbr_raw, dnbr_levels)],
        levels = dnbr_labels
      ))
    ref_est <- get_ap(conv_all, "estimation")$ref_med[1]
    pb <- ggplot(pb_dat, aes(timelag_raw, pred_med,
      colour = factor(dnbr_raw),
      fill = factor(dnbr_raw),
      linetype = curve
    )) +
      geom_hline(
        yintercept = ref_est, linetype = "dashed",
        colour = "grey30"
      ) +
      geom_ribbon(aes(ymin = lwr, ymax = upr, alpha = curve),
        colour = NA
      ) +
      geom_line(linewidth = 0.6) +
      facet_wrap(~bin, nrow = 1) +
      scale_linetype_manual(values = curve_lab, name = NULL) +
      scale_alpha_manual(
        values = setNames(
          c(0.20, 0.07),
          names(curve_lab)
        ),
        guide = "none"
      ) +
      scale_colour_manual(values = nbr_pal, guide = "none") +
      scale_fill_manual(values = nbr_pal, guide = "none") +
      coord_cartesian(xlim = c(0, 25), ylim = ylim_r) +
      labs(
        x = "Time since harvest (yr)", y = ylab,
        title = "B. By intensity bin"
      ) +
      theme_val +
      theme(legend.position = "bottom")
    # Panel C: first crossing by approach and bin.
    pc_dat <- rec_all %>%
      filter(response == r) %>%
      mutate(
        bin = factor(bin, levels = dnbr_labels),
        approach = factor(approach_labels[approach],
          levels = unname(approach_labels)
        )
      )
    dodge <- position_dodge(width = 0.6)
    pc <- ggplot(pc_dat, aes(bin, cross1, colour = approach)) +
      geom_errorbar(aes(ymin = conv_lwr, ymax = conv_upr),
        width = 0.2, position = dodge, na.rm = TRUE
      ) +
      geom_point(position = dodge, size = 2, na.rm = TRUE) +
      labs(
        x = "RdNBR bin (%)", y = "First baseline crossing (yr)",
        colour = NULL, title = "C. First crossing (95% CI)"
      ) +
      theme_val +
      theme(legend.position = "bottom")
    vf <- variant_freq %>% filter(response == r)
    sub_txt <- sprintf(
      "Full-data best total-set H2: %s | bootstrap: %s",
      best_h2_full$model[best_h2_full$response == r],
      paste0(vf$model, " ", round(100 * vf$freq), "%",
        collapse = ", "
      )
    )
    page <- (pa / pb / pc) +
      patchwork::plot_layout(heights = c(1.2, 1, 1)) +
      patchwork::plot_annotation(title = ylab, subtitle = sub_txt)
    check_pages[[r]] <- page
    m3e_save_fig(
      page, "figures/check_bestH2",
      paste0("recovery_check_", r),
      paste0("Check plot (best total-set H2): ", r),
      12, 13
    )
  }
  check_pdf <- m3e_path(
    "figures/check_bestH2", "recovery_check_all",
    ".pdf"
  )
  grDevices::pdf(check_pdf, width = 12, height = 13)
  for (pg in check_pages) print(pg)
  grDevices::dev.off()
  m3e_index <- bind_rows(m3e_index, tibble(
    item = "Check plots, all responses (multipage PDF)",
    file = check_pdf
  ))
}
section_msg(14, "Estimation & sensitivity curves (m3e)", "DONE")

# 15. Objective 3: RdNBR against CAS-FRI classes (m3e) ----
section_msg(15, "Objective 3 comparison (m3e)", "START")
# On harvest areas with a CAS-FRI disturbance-extent class (Boreal
# and Foothills, as in casfri_rdnbr_calibration.R) plus all
# reference locations, fit time only, time + RdNBR and time + CAS-FRI
# class on identical rows. A feasibility report is always written.
obj3 <- NULL
if (run_m3e) {
  obj3_inputs <- c(casfri_util, casfri_file, xy_file, regions_file)
  obj3_error <- NULL
  if (all(file.exists(obj3_inputs))) {
    obj3 <- tryCatch(
      {
        source(casfri_util) # defines build_casfri_rdnbr_blocks()
        e3 <- new.env()
        load(casfri_file, envir = e3) # ss_xy_harvest_df
        load(xy_file, envir = e3) # ss_xy
        nat_regions <- sf::st_read(regions_file, quiet = TRUE) %>%
          sf::st_transform(3400)
        blocks <- build_casfri_rdnbr_blocks(
          bd_cov_processed_scaled_filtered, e3$ss_xy_harvest_df,
          e3$ss_xy, nat_regions, casfri_classes,
          max_counts = 5, study_regions = casfri_regions, year_tol = 1
        )
        class_of <- blocks %>%
          filter(!is.na(casfri_class)) %>%
          transmute(HFI_chr = as.character(HFI_ID), casfri_class)
        res <- purrr::map(seq_len(nrow(responses)), function(i) {
          r <- responses$resp[i]
          d_full <- prep_data_apriori(r, responses$positive[i])
          d <- d_full %>%
            mutate(HFI_chr = as.character(HFI_ID)) %>%
            left_join(class_of, by = "HFI_chr") %>%
            mutate(casfri_class = if_else(harvest == "n", "reference",
              casfri_class
            )) %>%
            filter(!is.na(casfri_class)) %>%
            mutate(casfri_class = factor(
              casfri_class,
              levels = c("reference", unname(casfri_classes))
            )) %>%
            droplevels()
          fam <- get_family(r)
          mk <- function(terms) {
            as.formula(paste(r, "~", paste(
              c(terms, group_vars$LC, group_vars$SP, base_terms),
              collapse = " + "
            )), env = globalenv())
          }
          forms <- list(
            H1_LC_SP = mk(harvest_terms$H1),
            H2_LC_SP = mk(harvest_terms$H2),
            H2cat_LC_SP = mk(c(harvest_terms$H1, "casfri_class"))
          )
          null_fit <- fit_model(
            as.formula(paste(r, "~ 1 + (1 | HFI_ID/survey_year)"),
              env = globalenv()
            ),
            d, fam
          )
          fits <- lapply(forms, fit_model, data = d, family = fam)
          tab <- purrr::imap_dfr(fits, function(f, nm) {
            model_stats(f, null_fit$model) %>%
              mutate(
                model = nm, converged = f$converged,
                warnings = f$warnings, .before = 1
              )
          }) %>%
            mutate(response = r, .before = 1)
          if (n_distinct(tab$n_obs[!is.na(tab$n_obs)]) != 1) {
            stop(r, ": n_obs differs between the Objective 3 models")
          }
          tab <- rank_and_select(tab, flagged_ok = TRUE) %>%
            select(
              response, model, df, logLik, AICc, dAICc, weight,
              R2m, R2c, converged, n_obs, warnings
            )
          counts <- d %>%
            group_by(casfri_class) %>%
            summarise(
              rows = n(), harvest_areas = n_distinct(HFI_ID),
              .groups = "drop"
            ) %>%
            mutate(response = r, .before = 1)
          list(
            tab = tab, counts = counts, n_full = nrow(d_full),
            n_sub = nrow(d)
          )
        })
        list(
          blocks = blocks,
          tab = bind_rows(purrr::map(res, "tab")),
          counts = bind_rows(purrr::map(res, "counts")),
          sizes = tibble(
            response = responses$resp,
            n_full = purrr::map_int(res, "n_full"),
            n_sub = purrr::map_int(res, "n_sub")
          )
        )
      },
      error = function(e) {
        obj3_error <<- conditionMessage(e)
        NULL
      }
    )
  } else {
    obj3_error <- paste(
      "missing inputs:",
      paste(obj3_inputs[!file.exists(obj3_inputs)],
        collapse = ", "
      )
    )
  }

  if (!is.null(obj3)) {
    m3e_write(obj3$tab, "tables", "obj3_nbr_vs_categorical",
      "Objective 3: RdNBR vs CAS-FRI class",
      md = TRUE
    )
    m3e_write(
      obj3$counts, "tables", "obj3_class_counts",
      "Objective 3: rows and harvest areas per class"
    )
  }

  ## 15.1 Feasibility report ----
  feas <- c(
    "# Objective 3 feasibility: RdNBR vs CAS-FRI class", "",
    sprintf("_Generated %s, run tag %s._", m3e_date, m3e_tag),
    ""
  )
  if (is.null(obj3)) {
    feas <- c(
      feas, "**Class column found:** no", "",
      paste0("**Reason:** ", obj3_error)
    )
  } else {
    small <- obj3$counts %>%
      filter(
        casfri_class != "reference",
        harvest_areas < min_class_areas
      )
    conv_bad <- obj3$tab %>% filter(!converged)
    feas <- c(
      feas,
      paste0(
        "**Class column found:** yes (`dist_ext_upper_1` in ",
        "`ss_xy_harvest_df`, via ", casfri_util, ")"
      ),
      "",
      sprintf(
        paste0(
          "**Harvest areas with a CAS-FRI class:** %d of ",
          "%d in %s (year-matched within 1 yr: %d)."
        ),
        sum(!is.na(obj3$blocks$casfri_class)),
        nrow(obj3$blocks),
        paste(casfri_regions, collapse = " and "),
        sum(obj3$blocks$year_match &
          !is.na(obj3$blocks$casfri_class))
      ),
      "",
      "**Subset size per response:**", "",
      md_tab(obj3$sizes %>%
        mutate(share = n_sub / n_full)),
      "",
      "**Rows and harvest areas per class:**", "",
      md_tab(obj3$counts),
      "",
      sprintf(
        "**Classes with fewer than %d harvest areas:** %s",
        min_class_areas,
        if (nrow(small)) {
          paste(unique(paste(
            small$response, small$casfri_class
          )), collapse = "; ")
        } else {
          "none"
        }
      ),
      "",
      sprintf(
        "**Convergence problems:** %s",
        if (nrow(conv_bad)) {
          paste(paste(
            conv_bad$response, conv_bad$model
          ), collapse = "; ")
        } else {
          "none"
        }
      )
    )
  }
  feas_file <- m3e_path("tables", "obj3_feasibility", ".md")
  writeLines(feas, feas_file)
  m3e_index <- bind_rows(m3e_index, tibble(
    item = "Objective 3 feasibility report", file = feas_file
  ))
}
section_msg(15, "Objective 3 comparison (m3e)", "DONE")

# 16. Manuscript-ready tables and figures (m3e) ----
section_msg(16, "Manuscript tables & figures (m3e)", "START")
# Candidate manuscript items in tables/manuscript_m3e/ (.csv + .md)
# and figures/manuscript_m3e/ (.png + .pdf), with Table 2 predictor
# names. Which items go in the main text is decided elsewhere.

# Table 2 display names for model terms.
pretty_term <- function(x) {
  x %>%
    gsub(
      "poly\\(ss_dst_timelag_nbr, 2, raw = TRUE\\)1",
      "ss_dst_timelag_nbr", .
    ) %>%
    gsub(
      "poly\\(ss_dst_timelag_nbr, 2, raw = TRUE\\)2",
      "ss_dst_timelag_nbr^2", .
    ) %>%
    gsub("dNBR_perc", "R\u0394NBR", .) %>%
    gsub(":", " \u00d7 ", .) %>%
    gsub("^casfri_class", "CAS-FRI class ", .)
}

if (run_m3e) {
  ms3e_tab <- "tables/manuscript_m3e"
  ms3e_fig <- "figures/manuscript_m3e"
  for (s in names(hyp_weights)) {
    m3e_write(
      hyp_weights[[s]] %>%
        transmute(
          Response = resp_lab(response), Hypothesis = hypothesis,
          `Best model` = best_model, dAICc,
          `Summed weight` = sum_weight, `R2m (best)` = R2m_best,
          ER_intensity, `Selected in set` = selected_in_set
        ),
      ms3e_tab, paste0("hypothesis_weights_", s),
      paste0("Hypothesis support, ", s, " set"),
      md = TRUE
    )
  }
  m3e_write(
    intensity_effect %>%
      transmute(
        Response = resp_lab(response), beta, se,
        `beta boot 95% CI` = sprintf(
          "%.3f to %.3f", beta_boot_lwr,
          beta_boot_upr
        ),
        `% change per 10 pts` = pct_per_10pt,
        `% change boot 95% CI` = sprintf(
          "%.1f to %.1f",
          pct_per_10pt_boot_lwr,
          pct_per_10pt_boot_upr
        ),
        R2m, R2c
      ),
    ms3e_tab, "estimation_model_summary",
    paste0(estimation_model, ": RdNBR effect and R2"),
    md = TRUE
  )
  rec_cells <- rec_all %>%
    mutate(
      first = fmt_ci(cross1, conv_lwr, conv_upr),
      second = fmt_ci(cross2, conv2_lwr, conv2_upr),
      Response = factor(resp_lab(response),
        levels = unname(y_labels)
      )
    )
  m3e_write(
    rec_cells %>%
      filter(approach == "estimation") %>%
      select(Response, bin, first, second) %>%
      tidyr::pivot_longer(c(first, second),
        names_to = "Crossing",
        values_to = "years"
      ) %>%
      tidyr::pivot_wider(names_from = bin, values_from = years) %>%
      arrange(Response, Crossing) %>%
      select(Response, Crossing, any_of(dnbr_labels)),
    ms3e_tab, "recovery_years_main",
    paste0("Recovery years by RdNBR bin, ", estimation_model),
    md = TRUE
  )
  m3e_write(
    rec_cells %>%
      mutate(approach = factor(approach,
        levels = names(approach_labels)
      )) %>%
      arrange(Response, approach, dnbr_raw) %>%
      transmute(Response,
        Approach = approach_labels[approach],
        `RdNBR bin` = bin, `First crossing` = first,
        `Second crossing` = second
      ),
    ms3e_tab, "recovery_years_all_models",
    "Recovery years from all estimation approaches",
    md = TRUE
  )
  m3e_write(
    mediation %>%
      transmute(
        Response = resp_lab(response), beta_total,
        beta_mediated, attenuation_full, attenuation_med,
        attenuation_lwr, attenuation_upr, dAICc_add_VS,
        dR2m_add_VS
      ),
    ms3e_tab, "mediation_VS",
    "Attenuation of the RdNBR effect when VS is added",
    md = TRUE
  )
  m3e_write(
    selection_m3e %>%
      arrange(
        factor(response, levels = responses$resp), set,
        is.na(AICc), AICc
      ) %>%
      transmute(
        Response = resp_lab(response), Set = set,
        Model = model, Hypothesis = hypothesis,
        `Covariate groups` = habitat, df, AICc,
        `dAICc (all 25)` = dAICc, Weight = weight, R2m, R2c,
        Convergence = conv_verdict, Selected = selected
      ),
    ms3e_tab, "candidate_sets_all",
    "All candidates, labelled total or mediated",
    md = TRUE
  )
  m3e_write(
    coef_est %>%
      transmute(
        Response = resp_lab(response), Model = model,
        Term = pretty_term(term), estimate, se, p_value,
        wald_lwr, wald_upr, boot_lwr, boot_upr
      ),
    ms3e_tab, "coefficients_estimation",
    paste0(
      "Coefficients of ", estimation_model, " and ",
      alt_estimation_model
    ),
    md = TRUE
  )
  if (!is.null(obj3)) {
    m3e_write(
      obj3$tab %>%
        transmute(
          Response = resp_lab(response), Model = model, df,
          AICc, dAICc, Weight = weight, R2m, R2c,
          Converged = converged, n = n_obs
        ),
      ms3e_tab, "obj3_comparison",
      "Objective 3: RdNBR vs CAS-FRI class",
      md = TRUE
    )
  }

  ## 16.1 Multipanel recovery figures ----
  panel_groups <- list(
    taxonomic = c("richness", "shan"),
    functional = c("FRic", "FEve", "FDiv", "FDis")
  )
  panel_height <- c(taxonomic = 4, functional = 8)
  fig_sets <- list(
    recovery_curves = est_figs,
    recovery_curves_H3 = h3_figs
  )
  for (fs in names(fig_sets)) {
    for (grp in names(panel_groups)) {
      figs <- purrr::compact(fig_sets[[fs]][panel_groups[[grp]]])
      g <- patchwork::wrap_plots(figs, ncol = 2) +
        patchwork::plot_layout(guides = "collect") +
        patchwork::plot_annotation(tag_levels = "a") &
        theme(legend.position = "right")
      stem <- if (fs == "recovery_curves") {
        paste0("recovery_curves_", grp)
      } else {
        paste0("recovery_curves_", grp, "_H3")
      }
      m3e_save_fig(g, ms3e_fig, stem,
        paste0("Multipanel recovery figure: ", stem),
        10, panel_height[[grp]],
        pdf = TRUE
      )
    }
  }
}
section_msg(16, "Manuscript tables & figures (m3e)", "DONE")

# 17. Review packet (m3e) ----
section_msg(17, "Review packet (m3e)", "START")
# Key numbers from Sections 12-16 in one markdown file, with links
# to every m3e output. Numbers only, without interpretation.
if (run_m3e) {
  packet_file <- m3e_path("tables", "review_packet", ".md")
  # Links are relative to the packet, which sits in tables/.
  rel_link <- function(f) sub(paste0("^", out_dir, "/"), "../", f)
  hw_side <- full_join(
    hyp_weights$total %>%
      select(response, hypothesis,
        total_best = best_model,
        total_dAICc = dAICc, total_weight = sum_weight
      ),
    hyp_weights$mediated %>%
      select(response, hypothesis,
        mediated_best = best_model,
        mediated_dAICc = dAICc, mediated_weight = sum_weight
      ),
    by = c("response", "hypothesis")
  ) %>%
    arrange(factor(response, levels = responses$resp), hypothesis)
  er_side <- full_join(
    hyp_weights$total %>% distinct(response,
      ER_total = ER_intensity,
      selected_total = selected_in_set
    ),
    hyp_weights$mediated %>%
      distinct(response,
        ER_mediated = ER_intensity,
        selected_mediated = selected_in_set
      ),
    by = "response"
  )
  verdict_counts <- conv_check %>%
    distinct(response, model, verdict) %>%
    count(verdict)
  still_flagged <- conv_check %>%
    filter(verdict == "failed") %>%
    distinct(response, model)
  files_ok <- file.exists(m3e_index$file)
  packet <- c(
    "# Review packet (m3e)", "",
    sprintf(
      paste0(
        "_Generated %s by apriori_models_pipeline.R; ",
        "bootstrap run id %s; estimation model %s; ",
        "alternative %s._"
      ),
      m3e_date, boot_run_id, estimation_model,
      alt_estimation_model
    ),
    "",
    "## 1. Convergence", "",
    md_tab(verdict_counts), "",
    sprintf(
      "Models still flagged (excluded from weights): %s",
      if (nrow(still_flagged)) {
        paste(paste(
          still_flagged$response, still_flagged$model
        ), collapse = "; ")
      } else {
        "none"
      }
    ),
    "",
    "## 2. Hypothesis support (total vs mediated set)", "",
    md_tab(hw_side), "",
    md_tab(er_side), "",
    "## 3. Intensity effect", "",
    md_tab(intensity_effect %>%
      select(
        response, beta, beta_boot_lwr, beta_boot_upr,
        pct_per_10pt, pct_per_10pt_boot_lwr,
        pct_per_10pt_boot_upr
      )),
    "",
    "## 4. Mediation by vegetation structure", "",
    md_tab(mediation %>%
      select(
        response, attenuation_full, attenuation_med,
        attenuation_lwr, attenuation_upr, dAICc_add_VS,
        dR2m_add_VS
      )),
    "",
    "## 5. Recovery years by approach", "",
    md_tab(compare_rec %>%
      select(
        response, bin, approach, first_crossing,
        diff_vs_estimation, flag
      )),
    "",
    "## 6. Objective 3", "",
    feas[-(1:2)], "",
    if (!is.null(obj3)) {
      md_tab(obj3$tab %>% select(-warnings))
    } else {
      "_(comparison not fitted)_"
    },
    "",
    "## 7. Links", "",
    paste0(
      "- [", m3e_index$item, "](", rel_link(m3e_index$file), ")",
      ifelse(files_ok, "", " **(missing)**")
    )
  )
  writeLines(packet, packet_file)
  cat("  wrote", packet_file, "\n")
  cat("  linked files missing:", sum(!files_ok), "\n")
}
section_msg(17, "Review packet (m3e)", "DONE")

# 18. Fixed-model recovery figure ----
section_msg(18, "Fixed-model recovery figure", "START")
# Conditional bootstrap curves from one pre-specified model for every
# response (`curve_model`; rationale in the header notes), taken
# from the saved chunks without refitting. Panels carry no
# titles because every panel uses the same model terms.
if (run_curve_fig) {
  curve_figs <- list()
  for (r in responses$resp) {
    files <- chunk_files_for(r)
    if (!length(files)) {
      stop(
        "No bootstrap chunks for ", r, " (run id ", boot_run_id,
        ")"
      )
    }
    chunks <- lapply(files, readRDS)
    pred_m <- bind_rows(lapply(chunks, `[[`, "pred")) %>%
      filter(model == curve_model)
    conv_m <- bind_rows(lapply(chunks, `[[`, "conv")) %>%
      filter(model == curve_model)
    rm(chunks)
    if (!nrow(pred_m)) {
      stop(r, ": no bootstrap curves stored for ", curve_model)
    }
    cat(sprintf(
      "  %s: %d replicates of %s\n", r,
      n_distinct(pred_m$rep), curve_model
    ))
    curve_figs[[r]] <- plot_recovery(
      pred_m %>% group_by(timelag_raw, dnbr_raw) %>% summarise_pred(),
      conv_m %>% group_by(dnbr_raw) %>% summarise_conv(),
      y_labels[[r]]
    )
  }
  # Taxonomic and functional responses as separate figures, as in the
  # original manuscript (Figures 3 and 4), plus one figure with all
  # six responses; each figure has one legend.
  curve_groups <- list(
    taxonomic = list(resp = c("richness", "shan"), height = 4),
    functional = list(
      resp = c("FRic", "FEve", "FDiv", "FDis"),
      height = 8
    ),
    all = list(resp = c(
      "richness", "shan", "FRic", "FEve", "FDiv",
      "FDis"
    ), height = 11)
  )
  for (grp in names(curve_groups)) {
    figs <- curve_figs[curve_groups[[grp]]$resp]
    figs[-1] <- lapply(figs[-1], function(g) {
      g + theme(legend.position = "none")
    })
    g_curve <- patchwork::wrap_plots(figs, ncol = 2) +
      patchwork::plot_layout(guides = "collect") +
      patchwork::plot_annotation(tag_levels = "a")
    curve_file <- m3e_save_fig(
      g_curve, "figures/manuscript_m3e",
      paste0("recovery_curves_", grp, "_", curve_model),
      paste0(
        "Recovery curves (", grp, "), ", curve_model,
        " fixed for every response"
      ),
      10, curve_groups[[grp]]$height,
      pdf = TRUE
    )
    cat("  wrote", curve_file, "\n")
  }
}
section_msg(18, "Fixed-model recovery figure", "DONE")

# 19. Fixed curve-model outputs (m3f) ----
section_msg(19, "Fixed curve-model outputs (m3f)", "START")
# Manuscript outputs for the fixed curve model (`curve_model`) used
# in the revised manuscript: hypothesis weights over all 25 models,
# the interaction check, recovery years from the curve model and
# three sensitivity approaches, coefficients, the intensity effect
# with and without VS, grouped CV of the curve model, and the
# supplementary tables and figures. Inputs are the m3e selection
# table (convergence verdicts applied), the saved m3 bootstrap
# chunks and candidate fits, and the m3e Objective 3 and
# convergence tables; only the CV refits models.

#' Write an m3f table (m3e_write() with the m3f tag and date)
#'
#' @param df data.frame. Table to write.
#' @param sub character. Subfolder of `out_dir`.
#' @param stem character. File stem.
#' @param item character. Description for the index.
#' @param md logical. Also write a markdown copy.
#' @return The .csv path, invisibly.
#'
#' @example
#' m3f_write(head(mtcars), "tables", "demo", "Demo")
m3f_write <- function(df, sub, stem, item, md = FALSE) {
  m3e_write(df, sub, stem, item,
    md = md, tag = m3f_tag,
    date = m3f_date
  )
}

#' Save an m3f figure (m3e_save_fig() with the m3f tag and date)
#'
#' @param g ggplot or patchwork object.
#' @param sub character. Subfolder of `out_dir`.
#' @param stem character. File stem.
#' @param item character. Description for the index.
#' @param width,height numeric. Size in inches.
#' @param pdf logical. Also write a .pdf copy.
#' @return The .png path, invisibly.
#'
#' @example
#' m3f_save_fig(g, "figures", "demo", "Demo", 7, 4)
m3f_save_fig <- function(g, sub, stem, item, width, height,
                         pdf = FALSE) {
  m3e_save_fig(g, sub, stem, item, width, height,
    pdf = pdf,
    tag = m3f_tag, date = m3f_date
  )
}

#' Summarise the m3f bootstrap quantities for one response
#'
#' Builds curves and recovery years for each model in `m3f_models`
#' (fixed in every replicate) and for the unconditional selection
#' (the selection rule re-applied to all 25 candidates in each
#' replicate), with bootstrap coefficient intervals, failure rates
#' and the hypothesis frequency of the unconditional selection.
#'
#' @param resp character. Response name.
#' @return list of tibbles: fail, pred, conv, rec_years, coef_ci,
#'   hyp_freq.
#'
#' @example
#' boot_m3f("FDiv")
boot_m3f <- function(resp) {
  files <- chunk_files_for(resp)
  if (!length(files)) {
    stop(
      "No bootstrap chunks for ", resp, " (run id ",
      boot_run_id, ")"
    )
  }
  chunks <- lapply(files, readRDS)
  pick <- function(x) bind_rows(lapply(chunks, `[[`, x))
  stats <- pick("stats")
  coefs <- pick("coefs")
  pred <- pick("pred")
  conv <- pick("conv")
  rm(chunks)
  miss <- setdiff(m3f_models, unique(pred$model))
  if (length(miss)) {
    stop(resp, ": chunks lack models ", paste(miss, collapse = ", "))
  }

  fail <- stats %>%
    filter(model %in% m3f_models) %>%
    group_by(model) %>%
    summarise(
      n_reps = n(),
      fit_error_rate = mean(is.na(AICc)),
      conv_warning_rate = mean(!converged & !is.na(AICc)),
      .groups = "drop"
    ) %>%
    mutate(response = resp, .before = 1)

  # Unconditional: the selection rule over all 25 candidates, with
  # the original bootstrap's eligibility rule (include_flagged).
  uncond_sel <- purrr::map_dfr(split(stats, stats$rep), function(s) {
    rank_and_select(s, flagged_ok = include_flagged) %>%
      filter(selected) %>%
      select(rep, model, hypothesis)
  })
  reps <- sort(unique(stats$rep))
  selections <- c(
    purrr::map(m3f_models, function(m) tibble(rep = reps, model = m)),
    list(unconditional = select(uncond_sel, rep, model))
  )
  curves <- purrr::imap(selections, function(sel, nm) {
    list(
      pred = pred %>%
        semi_join(sel, by = c("rep", "model")) %>%
        group_by(timelag_raw, dnbr_raw) %>%
        summarise_pred() %>%
        mutate(response = resp, approach = nm),
      conv = conv %>%
        semi_join(sel, by = c("rep", "model")) %>%
        group_by(dnbr_raw) %>%
        summarise_conv() %>%
        mutate(response = resp, approach = nm)
    )
  })
  # Crossings of the median curve with the median baseline, with
  # replicate-based intervals (as in Section 14).
  rec_years <- purrr::map_dfr(curves, function(cu) {
    ref <- tibble(response = resp, ref_med = cu$conv$ref_med[1])
    curve_crossings(cu$pred, ref) %>%
      left_join(cu$conv, by = c("response", "dnbr_raw"))
  }) %>%
    mutate(bin = dnbr_labels[match(dnbr_raw, dnbr_levels)])
  q <- function(x, p) unname(quantile(x, p, na.rm = TRUE))

  list(
    fail = fail,
    pred = bind_rows(purrr::map(curves, "pred")),
    conv = bind_rows(purrr::map(curves, "conv")),
    rec_years = rec_years,
    coef_ci = coefs %>%
      filter(model %in% m3f_models) %>%
      group_by(model, term) %>%
      summarise(
        boot_med = median(estimate, na.rm = TRUE),
        boot_lwr = q(estimate, 0.025),
        boot_upr = q(estimate, 0.975), .groups = "drop"
      ) %>%
      mutate(response = resp, .before = 1),
    hyp_freq = uncond_sel %>%
      count(hypothesis) %>%
      mutate(response = resp, freq = n / sum(n), .before = 1)
  )
}

if (run_m3f) {
  ms3f_tab <- "tables/manuscript_m3f"
  ms3f_fig <- "figures/manuscript_m3f"
  m3f_approach_labels <- c(
    main = paste0(m3f_models[["main"]], " (estimation)"),
    H3 = m3f_models[["H3"]],
    noVS = paste0(m3f_models[["noVS"]], " (no VS)"),
    unconditional = "unconditional (all 25)"
  )

  ## 19.1 Inputs ----
  # The m3e selection table carries the convergence verdicts; read
  # it from disk when Section 12 did not run in this session.
  if (!exists("selection_m3e")) {
    selection_m3e <- read.csv(latest_output(
      "tables", "^selection_all_m3e_.*\\.csv$"
    ))
  }
  conv_check_m3e <- read.csv(latest_output(
    "tables", "^convergence_check_m3e_.*\\.csv$"
  ))
  obj3_m3e <- read.csv(latest_output(
    "tables", "^obj3_nbr_vs_categorical_m3e_.*\\.csv$"
  ))
  stopifnot(all(m3f_models %in% selection_m3e$model))

  ## 19.2 Hypothesis weights ----
  # Full set: all 25 models; total set: the 13 without VS
  # (sensitivity). ER_intensity is (w_H2 + w_H3) / w_H1.
  support_label <- function(er) {
    case_when(
      er > er_supported ~ "supported",
      er >= er_weak ~ "weak",
      TRUE ~ "not supported"
    )
  }
  hyp_full <- summarise_hypotheses(
    mutate(selection_m3e, set = "full"), "full"
  ) %>%
    left_join(
      selection_m3e %>%
        filter(selected) %>%
        select(response, selected_in_set = model),
      by = "response"
    ) %>%
    mutate(set = "full", .after = response) %>%
    mutate(support = support_label(ER_intensity))
  hyp_total <- summarise_hypotheses(selection_m3e, "total") %>%
    left_join(select_in_set(selection_m3e, "total"),
      by = "response"
    ) %>%
    mutate(set = "total", .after = response) %>%
    mutate(support = support_label(ER_intensity))
  for (h in list(hyp_full, hyp_total)) {
    w_sum <- h %>%
      group_by(response) %>%
      summarise(w = sum(sum_weight), .groups = "drop")
    stopifnot(all(abs(w_sum$w - 1) < 1e-8))
  }
  m3f_write(hyp_full, "tables", "hypothesis_weights_full",
    "Hypothesis weights, all 25 models",
    md = TRUE
  )
  print(hyp_full %>% distinct(response, ER_intensity, support))

  ## 19.3 Interaction check ----
  # H3 against H2 with the same covariate groups; the interaction is
  # supported where H3 is at least `daicc_threshold` AICc better.
  interaction_check <- selection_m3e %>%
    filter(hypothesis %in% c("H2", "H3"), eligible) %>%
    select(response, hypothesis, habitat, AICc, dAICc) %>%
    tidyr::pivot_wider(
      names_from = hypothesis,
      values_from = c(AICc, dAICc)
    ) %>%
    mutate(
      H3_gain = AICc_H2 - AICc_H3,
      H3_supported = H3_gain >= daicc_threshold,
      curve_groups = habitat == sub("^H2_", "", curve_model)
    ) %>%
    arrange(factor(response, levels = responses$resp), habitat)
  m3f_write(interaction_check, "tables", "interaction_check",
    "Interaction check: AICc of H2 minus H3, same covariate groups",
    md = TRUE
  )
  print(interaction_check %>% filter(H3_supported | curve_groups))

  ## 19.4 Bootstrap summaries ----
  m3f_boot <- purrr::map(setNames(nm = responses$resp), boot_m3f)
  boot_tab_f <- function(k) bind_rows(purrr::map(m3f_boot, k))
  fail_f <- boot_tab_f("fail")
  if (any(fail_f$fit_error_rate > max_boot_fail)) {
    stop("Bootstrap fit-error rate above ", max_boot_fail)
  }
  m3f_write(
    fail_f, "tables", "bootstrap_failure_rates",
    "Bootstrap fit errors and convergence warnings, m3f models"
  )
  m3f_write(
    boot_tab_f("hyp_freq"), "tables",
    "hypothesis_freq_unconditional",
    "Hypothesis selected per replicate, all 25 models"
  )
  rec_f <- boot_tab_f("rec_years")
  m3f_write(
    rec_f %>%
      select(
        response, approach, bin, dnbr_raw, cross1, conv_med,
        conv_lwr, conv_upr, prop_no_recovery, cross2, conv2_med,
        conv2_lwr, conv2_upr, prop_second, ref_med, ref_lwr,
        ref_upr, n_reps
      ),
    "tables", "recovery_years_all",
    "Recovery years, curve model and sensitivity approaches"
  )

  ## 19.5 Coefficients ----
  # Wald estimates from the saved full-data fits, with bootstrap
  # intervals from the same replicates as the curves.
  coef_f <- purrr::map_dfr(responses$resp, function(r) {
    fits <- load_cand_fits(r)$fits
    purrr::map_dfr(m3f_models, function(m) {
      x <- summary(fits[[m]]$model)$coefficients
      tibble(
        response = r, model = m, term = rownames(x),
        estimate = x[, 1], se = x[, 2], statistic = x[, 3],
        p_value = x[, 4]
      )
    })
  }) %>%
    mutate(
      wald_lwr = estimate - 1.96 * se,
      wald_upr = estimate + 1.96 * se
    ) %>%
    left_join(boot_tab_f("coef_ci"),
      by = c("response", "model", "term")
    )
  m3f_write(
    coef_f, "tables", "coefficients_all",
    "Coefficients of the curve model and its sensitivity models"
  )

  ## 19.6 Intensity effect with and without VS ----
  sc_n <- scale_attrs$dNBR_perc[["scale"]]
  pct_step_f <- function(b) 100 * (exp(b * nbr_step / sc_n) - 1)
  intensity_vs <- purrr::map_dfr(responses$resp, function(r) {
    b <- function(m, col) {
      coef_f[[col]][coef_f$response == r & coef_f$model == m &
        coef_f$term == "dNBR_perc"]
    }
    s <- function(m, col) {
      selection_m3e[[col]][selection_m3e$response == r &
        selection_m3e$model == m]
    }
    mw <- m3f_models[["main"]]
    mo <- m3f_models[["noVS"]]
    tibble(
      response = r,
      beta_with_VS = b(mw, "estimate"), se_with_VS = b(mw, "se"),
      boot_lwr_with_VS = b(mw, "boot_lwr"),
      boot_upr_with_VS = b(mw, "boot_upr"),
      beta_without_VS = b(mo, "estimate"),
      se_without_VS = b(mo, "se"),
      boot_lwr_without_VS = b(mo, "boot_lwr"),
      boot_upr_without_VS = b(mo, "boot_upr"),
      pct_per_10pt_with_VS = pct_step_f(beta_with_VS),
      pct_per_10pt_without_VS = pct_step_f(beta_without_VS),
      dAICc_add_VS = s(mw, "AICc") - s(mo, "AICc"),
      dR2m_add_VS = s(mw, "R2m") - s(mo, "R2m")
    )
  })
  m3f_write(
    intensity_vs, "tables",
    "intensity_effect_with_without_VS",
    "RdNBR coefficient with and without VS (log link)"
  )

  ## 19.7 Grouped CV of the curve model ----
  # Same folds and seeds as Section 10 (boot_seed + response index).
  if (run_cv_m3f) {
    cv_est <- purrr::map_dfr(seq_len(nrow(responses)), function(i) {
      r <- responses$resp[i]
      f <- build_candidates(r) %>%
        filter(model == curve_model) %>%
        pull(formula)
      set.seed(boot_seed + i)
      cv_metrics(cv_block(r, responses$positive[i], f[[1]])) %>%
        mutate(response = r, model = curve_model, .before = 1)
    })
    m3f_write(
      cv_est, "tables", "cv_estimation",
      paste0("Grouped CV of ", curve_model)
    )
  } else {
    cv_est <- read.csv(latest_output(
      "tables", "^cv_estimation_m3f_.*\\.csv$"
    ))
  }
  print(cv_est)

  ## 19.8 Manuscript tables ----
  pretty_hyp <- function(h) {
    h %>%
      transmute(
        Response = resp_lab(response), Hypothesis = hypothesis,
        `Best model` = best_model, dAICc,
        `Summed weight` = sum_weight, `R2m (best)` = R2m_best,
        ER_intensity, Support = support,
        `Selected in set` = selected_in_set
      )
  }
  m3f_write(pretty_hyp(hyp_full), ms3f_tab,
    "hypothesis_weights_full",
    "Hypothesis support, all 25 models (main text)",
    md = TRUE
  )
  m3f_write(pretty_hyp(hyp_total), ms3f_tab,
    "hypothesis_weights_total",
    "Hypothesis support without VS (Table S5)",
    md = TRUE
  )
  rec_cells_f <- rec_f %>%
    mutate(
      first = fmt_ci(cross1, conv_lwr, conv_upr),
      second = fmt_ci(cross2, conv2_lwr, conv2_upr),
      no_cross = sprintf("%.0f", 100 * prop_no_recovery),
      Response = factor(resp_lab(response),
        levels = unname(y_labels)
      )
    )
  m3f_write(
    rec_cells_f %>%
      filter(approach == "main") %>%
      select(Response, bin, first, second, no_cross) %>%
      tidyr::pivot_longer(c(first, second, no_cross),
        names_to = "Crossing", values_to = "years"
      ) %>%
      mutate(Crossing = recode(Crossing,
        no_cross = "no first crossing (% reps)"
      )) %>%
      tidyr::pivot_wider(names_from = bin, values_from = years) %>%
      arrange(Response, Crossing) %>%
      select(Response, Crossing, any_of(dnbr_labels)),
    ms3f_tab, "recovery_years_main",
    paste0("Recovery years by RdNBR class, ", curve_model),
    md = TRUE
  )
  m3f_write(
    rec_cells_f %>%
      mutate(approach = factor(approach,
        levels = names(m3f_approach_labels)
      )) %>%
      arrange(Response, approach, dnbr_raw) %>%
      transmute(Response,
        Approach = unname(
          m3f_approach_labels[as.character(approach)]
        ),
        `RdNBR class` = bin, `First crossing` = first,
        `Second crossing` = second,
        `No first crossing (%)` = no_cross
      ),
    ms3f_tab, "recovery_years_sensitivity",
    "Recovery years, curve model and sensitivity approaches (S3)",
    md = TRUE
  )
  m3f_write(
    coef_f %>%
      filter(model %in% m3f_models[c("main", "H3")]) %>%
      transmute(
        Response = resp_lab(response), Model = model,
        Term = pretty_term(term), estimate, se, p_value,
        wald_lwr, wald_upr, boot_lwr, boot_upr
      ),
    ms3f_tab, "coefficients_estimation",
    paste0(
      "Coefficients of ", m3f_models[["main"]], " and ",
      m3f_models[["H3"]], " (S2)"
    ),
    md = TRUE
  )
  m3f_write(
    intensity_vs %>%
      transmute(
        Response = resp_lab(response),
        `b with VS (SE)` = sprintf(
          "%.3f (%.3f)", beta_with_VS,
          se_with_VS
        ),
        `Boot 95% CI with VS` = sprintf(
          "%.3f to %.3f",
          boot_lwr_with_VS, boot_upr_with_VS
        ),
        `b without VS (SE)` = sprintf(
          "%.3f (%.3f)",
          beta_without_VS, se_without_VS
        ),
        `Boot 95% CI without VS` = sprintf(
          "%.3f to %.3f",
          boot_lwr_without_VS, boot_upr_without_VS
        ),
        `% per 10 pts with VS` = pct_per_10pt_with_VS,
        `% per 10 pts without VS` = pct_per_10pt_without_VS,
        `dAICc adding VS` = dAICc_add_VS,
        `dR2m adding VS` = dR2m_add_VS
      ),
    ms3f_tab, "intensity_effect_with_without_VS",
    "RdNBR coefficient with and without VS (S4)",
    md = TRUE
  )
  m3f_write(
    selection_m3e %>%
      arrange(
        factor(response, levels = responses$resp),
        is.na(AICc), AICc
      ) %>%
      transmute(
        Response = resp_lab(response), Set = set,
        Model = model, Hypothesis = hypothesis,
        `Covariate groups` = habitat, df, AICc,
        `dAICc (all 25)` = dAICc, Weight = weight, R2m, R2c,
        Convergence = conv_verdict, Selected = selected
      ),
    ms3f_tab, "candidate_sets_all",
    "All 25 candidates per response (S1)",
    md = TRUE
  )
  m3f_write(
    obj3_m3e %>%
      transmute(
        Response = resp_lab(response), Model = model, df,
        AICc, dAICc, Weight = weight, R2m, R2c,
        Converged = converged, n = n_obs
      ),
    ms3f_tab, "obj3_comparison",
    "Objective 3: RdNBR vs CAS-FRI class (S6; from m3e)",
    md = TRUE
  )
  m3f_write(
    conv_check_m3e %>%
      transmute(
        Response = resp_lab(response), Model = model,
        Optimizer = optimizer, logLik,
        `Max rel. diff. fixef` = max_rel_diff_fixef,
        Verdict = verdict
      ),
    ms3f_tab, "convergence_check",
    "Convergence check of flagged fits (S7; from m3e)",
    md = TRUE
  )
  m3f_write(
    cv_est %>%
      transmute(
        Response = resp_lab(response), n,
        Spearman = spearman, RMSE = rmse, R2 = r2_oos
      ),
    ms3f_tab, "cv_estimation",
    paste0("Grouped CV of ", curve_model, " (main text)"),
    md = TRUE
  )

  ## 19.9 Recovery figures ----
  # Curve model alone and with the unconditional curves dashed (the
  # overlay is a decision left to the writing plan), plus the H3 and
  # no-VS sensitivity curves for the supplement.
  pred_f <- boot_tab_f("pred")
  conv_f <- boot_tab_f("conv")
  get_ap_f <- function(tab, r, a) {
    filter(tab, response == r, approach == a)
  }
  fig_sets_f <- list(
    plain = list(), overlay = list(), H3 = list(),
    noVS = list()
  )
  for (r in responses$resp) {
    ylab <- y_labels[[r]]
    main_p <- get_ap_f(pred_f, r, "main")
    main_c <- get_ap_f(conv_f, r, "main")
    fig_sets_f$plain[[r]] <- plot_recovery(main_p, main_c, ylab)
    fig_sets_f$overlay[[r]] <- plot_recovery(main_p, main_c, ylab,
      overlay = get_ap_f(pred_f, r, "unconditional")
    )
    fig_sets_f$H3[[r]] <- plot_recovery(
      get_ap_f(pred_f, r, "H3"), get_ap_f(conv_f, r, "H3"), ylab
    )
    fig_sets_f$noVS[[r]] <- plot_recovery(
      get_ap_f(pred_f, r, "noVS"), get_ap_f(conv_f, r, "noVS"), ylab
    )
  }
  fig_stems_f <- c(
    plain = curve_model,
    overlay = paste0(curve_model, "_overlay"),
    H3 = m3f_models[["H3"]],
    noVS = paste0("total_", m3f_models[["noVS"]])
  )
  groups_f <- list(
    taxonomic = list(resp = c("richness", "shan"), height = 4),
    functional = list(
      resp = c("FRic", "FEve", "FDiv", "FDis"),
      height = 8
    ),
    all = list(resp = responses$resp, height = 11)
  )
  for (fs in names(fig_sets_f)) {
    # Sensitivity curves are drawn for all six responses only.
    grps <- if (fs %in% c("plain", "overlay")) {
      names(groups_f)
    } else {
      "all"
    }
    for (grp in grps) {
      figs <- fig_sets_f[[fs]][groups_f[[grp]]$resp]
      figs[-1] <- lapply(figs[-1], function(g) {
        g + theme(legend.position = "none")
      })
      g <- patchwork::wrap_plots(figs, ncol = 2) +
        patchwork::plot_layout(guides = "collect") +
        patchwork::plot_annotation(tag_levels = "a")
      stem <- paste0("recovery_curves_", grp, "_", fig_stems_f[[fs]])
      m3f_save_fig(g, ms3f_fig, stem,
        paste0("Recovery curves: ", stem),
        10, groups_f[[grp]]$height,
        pdf = TRUE
      )
    }
  }

  ## 19.10 Output index ----
  m3f_files <- m3e_index %>% filter(grepl("_m3f_", file))
  index_file <- m3e_path(ms3f_tab, "manuscript_outputs_index", ".md",
    tag = m3f_tag, date = m3f_date
  )
  writeLines(c(
    paste0("# m3f outputs (", m3f_date, ")"), "",
    paste0(
      "Curve model: ", curve_model, "; sensitivity models: ",
      paste(m3f_models[-1], collapse = ", "),
      ", and unconditional selection over all 25 models. ",
      "Bootstrap run id ", boot_run_id, "."
    ), "",
    md_tab(m3f_files %>% mutate(
      file = sub(paste0("^", out_dir, "/"), "", file)
    ))
  ), index_file)
  cat("  m3f files written:", nrow(m3f_files), "\n")
}
section_msg(19, "Fixed curve-model outputs (m3f)", "DONE")

# 20. Session info ----
section_msg(20, "Session info", "START")
print(sessionInfo())
section_msg(20, "Session info", "DONE")
sink()

# End of script ----
