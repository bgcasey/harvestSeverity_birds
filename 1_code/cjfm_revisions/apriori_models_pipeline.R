# ---
# title: A priori candidate models for the CJFR revision
# author: Brendan Casey
# created: 2026-10-20
# inputs:
#   - 0_data/manual/for_models/
#     bd_cov_processed_scaled_filtered_2023-04-19.rData
#   - 3_output/models/<resp>_m2_<date>.rData (published m2 fits,
#     read only, used by the regression check)
# outputs:
#   - 3_output/cjfm_revisions/models/cand_<resp>_m3_<date>.rds
#   - 3_output/cjfm_revisions/models/m3_formulas_<date>.rds
#   - 3_output/cjfm_revisions/tables/selection_<resp>_m3_<date>.csv
#   - 3_output/cjfm_revisions/tables/selection_all_m3_<date>.csv
#   - 3_output/cjfm_revisions/tables/
#     selection_rule_log_m3_<date>.csv
#   - 3_output/cjfm_revisions/tables/
#     hypothesis_tests_m3_<date>.csv
#   - 3_output/cjfm_revisions/tables/
#     regression_check_m2_<date>.csv
#   - 3_output/cjfm_revisions/tables/
#     checkpoint_summary_m3_<date>.md
#   - 3_output/cjfm_revisions/validation/
#     boot_sel_<resp>_reps<a>-<b>_m3_<run_id>.rds (bootstrap chunks)
#   - 3_output/cjfm_revisions/validation/
#     boot_sel_summary_m3_<run_id>.rds
#   - 3_output/cjfm_revisions/tables/boot_*_m3_<run_id>.csv
#   - 3_output/cjfm_revisions/figures/recovery_*_m3_<run_id>.png
#   - 3_output/cjfm_revisions/figures/per_equation/
#     recovery_<resp>_<model>_m3_<run_id>.png
#   - 3_output/cjfm_revisions/tables/cv_results_m3_<date>.csv
#   - 3_output/cjfm_revisions/tables/manuscript/: Tables 3, 4, 5,
#     S1, S2, CV and hypothesis-test tables (.csv + .md) and
#     manuscript_outputs_index_m3_<run_id>.md
#   - 3_output/cjfm_revisions/figures/manuscript/: Figures 1-4
#     (1 and 2 are copies of static files)
#   - 3_output/cjfm_revisions/tables/comparison/: m2 vs m3 tables
#   - 3_output/cjfm_revisions/logs/apriori_pipeline_<date>.log
#   - Reads (read only) 3_output/validation/boot_ci_m2_2026-07-20,
#     cv_results_m2_2026-07-07, 3_output/maps/ and
#     3_output/figures/NBR_workflow.pdf
# notes:
#   - Replaces dredge-based selection of the published _m2 models
#     with an a priori candidate set (reviewer items 1, 7, 8, 10).
#     Data, filters, random effects, effort covariate (si_z) and
#     families are copied from 1_code/r_notebook/6_validation.R so
#     m3 stays comparable with m2. That script is never sourced: it
#     writes to 3_output/ regardless of its run flags.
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
#     comparisons. Nothing is written outside 3_output/cjfm_revisions/.
#   - Deviations from AGENTS.md (user's choice): code sits in
#     1_code/cjfm_revisions/ rather than a language folder, and
#     outputs go to 3_output/cjfm_revisions/ rather than a version
#     folder.
#   - Run from the project root: Rscript
#     1_code/cjfm_revisions/apriori_models_pipeline.R
# ---

# Helper: section banner ----
# Print section start and end timestamps (as in 6_validation.R).
n_sections <- 12L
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
# r2glmm (version: 0.1.3) is called as r2glmm::r2beta() in Section
# 11 for semi-partial R2, matching 7_visualize_results.Rmd.

## 1.2 Output folders and log ----
# All revision outputs live under one root so published results in
# 3_output/ are never touched.
model_tag <- "m3"
# Date stamp of this analysis run, fixed so reruns reuse its saved
# candidate fits and bootstrap chunks instead of refitting.
run_date <- as.Date("2026-10-20")
out_dir <- file.path("3_output", "cjfm_revisions")
out_sub <- c("models", "tables", "validation", "figures", "logs")
for (s in out_sub) {
  dir.create(file.path(out_dir, s), showWarnings = FALSE,
             recursive = TRUE)
}
out_path <- function(sub, stem, ext, tag = model_tag) {
  file.path(out_dir, sub, paste0(stem, "_", tag, "_", run_date, ext))
}
# Timestamped so a rerun never overwrites an earlier log.
log_file <- file.path(
  out_dir, "logs",
  paste0("apriori_pipeline_", format(Sys.time(), "%Y-%m-%d_%H%M"),
         ".log")
)
sink(log_file, split = TRUE)

section_msg(1, "Setup", "START")

## 1.3 Import data ----
# Same data object and count filter as 5_GLMMs.Rmd and
# 6_validation.R; n_count is visits per station-year.
data_file <- file.path(
  "0_data",
  "manual",
  "for_models",
  "bd_cov_processed_scaled_filtered_2023-04-19.rData"
)
load(data_file)
data <- bd_cov_processed_scaled_filtered %>%
  dplyr::filter(n_count <= 5)
cat("  rows after n_count <= 5:", nrow(data), "\n")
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
# Reuse candidate fits saved earlier today (cheap reruns of 4-6).
reuse_fits <- TRUE
run_cv <- TRUE # Section 10: grouped CV of the selected models
k_folds <- 10 # grouped CV folds (folds are groups of blocks)

# Pinned m2 outputs (read only) for the m2 vs m3 comparison; these
# pair with manuscript_results_validation_2026-07-20.md.
m2_boot_file <- "3_output/validation/boot_ci_m2_2026-07-20.rData"
m2_cv_file <- "3_output/validation/cv_results_m2_2026-07-07.rData"
# Static manuscript figures copied in so every figure sits in one
# folder (Figure 1 map, Figure 2 NBR workflow).
static_figs <- c(
  figure1_study_area_map.png =
    "3_output/maps/study_area_map_2026-10-02.png",
  figure2_nbr_workflow.pdf = "3_output/figures/NBR_workflow.pdf"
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

# Rows per response from the Phase 0 recon; asserted below (C5).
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
# `Rscript <script> tables` rebuilds summaries, figures and tables
# from saved outputs without refitting the bootstrap, CV or the
# regression check.
if ("tables" %in% commandArgs(trailingOnly = TRUE)) {
  run_boot_sel <- FALSE
  run_cv <- FALSE
  run_regression_check <- FALSE
}

# Published m2 objects (read only) for the regression check.
published_m2 <- c(
  richness = "3_output/models/richness_m2_2023-04-25.rData",
  shan = "3_output/models/shan_m2_2023-04-21.rData",
  FRic = "3_output/models/FRic_m2_2023-04-21.rData",
  FEve = "3_output/models/FEve_m2_2023-04-21.rData",
  FDiv = "3_output/models/FDiv_m2_2023-04-21.rData",
  FDis = "3_output/models/FDis_m2_2023-04-21.rData"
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
  ~resp      , ~family           , ~positive ,
  "richness" , "poisson"         , FALSE     ,
  "shan"     , "Gamma(link=log)" , TRUE      ,
  "FRic"     , "Gamma(link=log)" , TRUE      ,
  "FEve"     , "Gamma(link=log)" , TRUE      ,
  "FDiv"     , "Gamma(link=log)" , TRUE      ,
  "FDis"     , "Gamma(link=log)" , TRUE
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
#' @return list: `model` (glmerMod or NULL), `converged`,
#'   `singular`, `optimizer`, `warnings`, `error`.
#'
#' @example
#' d <- prep_data_apriori("richness", FALSE)
#' f <- fit_model(m2_formulas$richness, d, poisson())
#' f$converged
fit_model <- function(formula, data, family, retry = TRUE) {
  fit_once <- function(optimizer) {
    warns <- character(0)
    fit <- withCallingHandlers(
      tryCatch(
        lme4::glmer(
          formula,
          data = data,
          family = family,
          na.action = na.fail,
          control = lme4::glmerControl(
            optimizer = optimizer,
            optCtrl = list(maxfun = 1e9)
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
    nrow(d) == expected_rows[[resp]]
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
                          null_model = null_fit$model)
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
#' @return The ranked tibble with logical `eligible`, `in_top_set`
#'   (dAICc < 2) and `selected` columns.
#'
#' @example
#' ranked <- rank_and_select(out$table)
rank_and_select <- function(tab) {
  ok <- !is.na(tab$AICc) & (include_flagged | tab$converged)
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
#' m <- load_obj("3_output/models/shan_m2_2023-04-21.rData")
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
    file.path(out_dir, sub), pattern = pattern, full.names = TRUE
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
  grid <- tidyr::expand_grid(timelag_raw = timelag, dnbr_raw = dnbr) %>%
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
      singular = vapply(fits, function(f) isTRUE(f$singular),
                        logical(1))
    )
  stats <- if (any(fitted)) {
    rank_and_select(stats)
  } else {
    stats %>% mutate(eligible = FALSE, dAICc = NA_real_,
                     weight = NA_real_, in_top_set = FALSE,
                     selected = FALSE)
  }

  per_model <- lapply(names(fits)[fitted], function(nm) {
    m <- fits[[nm]]$model
    p <- curve_grid %>%
      mutate(pred = predict(m, newdata = curve_grid, re.form = NA,
                            type = "response"))
    ref <- mean(predict(m, newdata = base_grid, re.form = NA,
                        type = "response"))
    fe <- lme4::fixef(m)
    list(
      coefs = tibble(model = nm, term = names(fe),
                     estimate = unname(fe)),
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
                                      units = "secs"))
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
    summarise(n_distinct = n_distinct(n_obs), n_obs = n_obs[1],
              .groups = "drop")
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
    file.path(out_dir, "models",
              paste0("m3_formulas_", run_date, ".rds"))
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
write.csv(
  hyp_tests,
  out_path("tables", "hypothesis_tests", ".csv"),
  row.names = FALSE
)
section_msg(5, "Hypothesis tests", "DONE")

# 6. Regression check and checkpoint summary ----
section_msg(6, "Regression check & checkpoint", "START")
# Refit the m2 formulas with fit_model() on prep_data() rows and
# compare with the published m2 objects. Intercept and effort terms
# are excluded: the published fits used scale(sampling_intensity) on
# each response subset, an equivalent re-scaling of si_z that
# changes those two coefficients but not the likelihood.

## 6.1 Regression check ----
if (run_regression_check) {
  coef_tol <- 1e-4 # abs diff <= tol * max(1, |published|)
  loglik_tol <- 0.01 # absolute log-likelihood units
  reg_check <- purrr::pmap_dfr(
    responses %>% select(resp, positive),
    function(resp, positive) {
      d <- prep_data(resp, positive)
      new <- fit_model(m2_formulas[[resp]], d, get_family(resp),
                       retry = FALSE)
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
  reg_pass <- all(reg_check$pass)
  cat("  REGRESSION CHECK:", if (reg_pass) "PASS" else "FAIL", "\n")
} else {
  reg_check <- read.csv(
    latest_output("tables", "^regression_check_m2_.*\\.csv$")
  )
  reg_pass <- all(reg_check$pass)
}

## 6.2 Checkpoint summary ----
# Markdown summary for the Phase 3 human checkpoint.
fmt_formula <- function(f) {
  gsub("\\s+", " ", paste(deparse(f, width.cutoff = 500),
                          collapse = ""))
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
  select(response, retention_dAICc = dAICc,
         retention_p = p_value)
checkpoint <- rule_log %>%
  select(response, selected, aicc_best, n_top_set, n_failed,
         n_singular) %>%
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
    if (reg_pass) "PASS" else "FAIL"
  ),
  "",
  sprintf(
    "**Stop flags:** %s",
    if (length(stop_flags)) paste(stop_flags, collapse = "; ")
    else "none"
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
checkpoint_file <- out_path("tables", "checkpoint_summary", ".md")
writeLines(checkpoint_md, checkpoint_file)
cat("  wrote", checkpoint_file, "\n")
section_msg(6, "Regression check & checkpoint", "DONE")

# 7. Selection-inside-bootstrap ----
section_msg(7, "Selection-inside-bootstrap", "START")
# For each response, run replicates in parallel and save each chunk
# as soon as it finishes; existing chunks are skipped so an
# interrupted run resumes where it stopped. Seeds are fixed per
# replicate, so results do not depend on worker scheduling.
boot_out <- function(sub, stem, ext) {
  file.path(out_dir, sub,
            paste0(stem, "_", model_tag, "_", boot_run_id, ext))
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
        "  %s reps %d-%d: %.1f min wall, %.1f min per replicate, %d failed\n",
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
chunk_files_for <- function(resp) {
  list.files(
    file.path(out_dir, "validation"),
    pattern = sprintf("^boot_sel_%s_reps.*_%s_%s\\.rds$", resp,
                      model_tag, boot_run_id),
    full.names = TRUE
  )
}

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
  sel <- stats %>% filter(selected) %>% select(rep, model)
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
  saveRDS(boot_tables,
          boot_out("validation", "boot_sel_summary", ".rds"))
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
              row.names = FALSE)
  }
  print(boot_tables$hyp_freq)
  cat("  replicate errors:", nrow(boot_tables$errors), "\n")

  # Runtime per replicate, extrapolated to a 500-replicate run.
  rep_time <- boot_tables$timing %>%
    group_by(response) %>%
    summarise(n_reps = n(), mean_min = mean(elapsed_s) / 60,
              .groups = "drop")
  print(rep_time)
  cat(sprintf(
    paste0("  est. wall time, 500 replicates on %d workers ",
           "(80%% efficiency): %.1f h\n"),
    n_workers,
    sum(rep_time$mean_min) * 500 / n_workers / 0.8 / 60
  ))
} else {
  cat("  no bootstrap chunks found for run id", boot_run_id, "\n")
}
section_msg(8, "Bootstrap summaries", "DONE")

# 9. Recovery figures ----
section_msg(9, "Recovery figures", "START")
# Unconditional curves, an H1/H2/H3 panel for each response's
# selected covariate groups, and one figure per equation. Plot style
# is copied from 6_validation.R Section 6.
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
  panel.border = element_rect(color = "black", fill = NA,
                              linewidth = .2),
  axis.title.y = element_text(margin = margin(r = 10)),
  axis.title.x = element_text(margin = margin(t = 10)),
  panel.grid.major = element_blank(),
  panel.grid.minor = element_blank(),
  legend.position = "right"
)

#' Plot bootstrap recovery curves against the pre-harvest baseline
#'
#' Adapted from `plot_recovery()` in 6_validation.R to take the
#' curve and convergence summaries directly.
#'
#' @param pdat tibble. `timelag_raw`, `dnbr_raw`, `pred_med`,
#'   `lwr`, `upr`.
#' @param cdat tibble. Convergence summary with `ref_med`,
#'   `ref_lwr`, `ref_upr`.
#' @param ylab character. y-axis label.
#' @param title character. Panel title, or NULL.
#' @return ggplot object, or NULL when `pdat` is empty.
#'
#' @example
#' plot_recovery(pdat, cdat, "Richness", "H2_LC")
plot_recovery <- function(pdat, cdat, ylab, title = NULL) {
  if (!nrow(pdat) || !nrow(cdat)) {
    return(NULL)
  }
  ref <- cdat %>% distinct(ref_med, ref_lwr, ref_upr) %>% slice(1)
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
                        fill = factor(dnbr_raw)))
  if (is.finite(ref$ref_lwr) && is.finite(ref$ref_upr)) {
    p <- p + annotate("rect", xmin = -Inf, xmax = Inf,
                      ymin = ref$ref_lwr, ymax = ref$ref_upr,
                      fill = "grey70", alpha = 0.30)
  }
  p +
    geom_hline(yintercept = ref$ref_med, linetype = "dashed",
               colour = "grey30") +
    geom_ribbon(aes(ymin = lwr, ymax = upr), colour = NA,
                alpha = 0.20) +
    geom_line(linewidth = 0.7) +
    geom_segment(
      data = cross_dat,
      aes(x = conv_curve, xend = conv_curve, y = ref_med,
          yend = -Inf, colour = factor(dnbr_raw)),
      inherit.aes = FALSE, linewidth = 0.6, linetype = "dotted",
      show.legend = FALSE
    ) +
    scale_colour_manual(
      values = nbr_pal,
      name = expression(R * Delta * "NBR bin (%)"),
      limits = as.character(dnbr_levels),
      labels = dnbr_labels,
      drop = FALSE
    ) +
    scale_fill_manual(values = nbr_pal, guide = "none",
                      limits = as.character(dnbr_levels),
                      drop = FALSE) +
    coord_cartesian(xlim = c(0, 25)) +
    labs(x = "Time since harvest (yr)", y = ylab, title = title) +
    theme_val
}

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
    g_unc <- plot_recovery(by_resp("uncond_pred"),
                           by_resp("uncond_conv"), ylab,
                           "Selection-inside-bootstrap")
    ggsave(boot_out("figures", paste0("recovery_uncond_", resp),
                    ".png"),
           g_unc, width = 7, height = 4, dpi = 300)
    uncond_figs[[resp]] <- g_unc + labs(title = NULL)

    ## 9.2 H1-H3 for the selected covariate groups ----
    hab <- selection_all %>%
      filter(response == resp, selected) %>%
      pull(habitat)
    eq_pred_r <- by_resp("eq_pred")
    eq_conv_r <- by_resp("eq_conv")
    hyp_plots <- lapply(paste0(c("H1_", "H2_", "H3_"), hab),
                        function(m) {
      plot_recovery(filter(eq_pred_r, model == m),
                    filter(eq_conv_r, model == m), ylab, m)
    })
    hyp_plots <- purrr::compact(hyp_plots)
    if (length(hyp_plots)) {
      g_hyp <- patchwork::wrap_plots(hyp_plots, ncol = 3) +
        patchwork::plot_layout(guides = "collect")
      ggsave(boot_out("figures", paste0("recovery_hypotheses_", resp),
                      ".png"),
             g_hyp, width = 15, height = 4, dpi = 300)
    }

    ## 9.3 Per-equation curves ----
    for (m in unique(eq_pred_r$model)) {
      g_eq <- plot_recovery(filter(eq_pred_r, model == m),
                            filter(eq_conv_r, model == m), ylab, m)
      ggsave(
        file.path(eq_fig_dir, paste0(
          "recovery_", resp, "_", m, "_", model_tag, "_",
          boot_run_id, ".png"
        )),
        g_eq, width = 7, height = 4, dpi = 150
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
      pred = predict(m, newdata = test, re.form = NA,
                     type = "response"),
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
    cv_metrics(cv_block(resp, responses$positive[i],
                        m3_formulas[[resp]])) %>%
      mutate(response = resp, .before = 1)
  })
  write.csv(cv_results, out_path("tables", "cv_results", ".csv"),
            row.names = FALSE)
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
# no chunks exist for `boot_run_id`.
ms_tab_dir <- file.path(out_dir, "tables", "manuscript")
ms_fig_dir <- file.path(out_dir, "figures", "manuscript")
cmp_dir <- file.path(out_dir, "tables", "comparison")
for (p in c(ms_tab_dir, ms_fig_dir, cmp_dir)) {
  dir.create(p, showWarnings = FALSE, recursive = TRUE)
}
ms_file <- function(dir, stem, ext) {
  file.path(dir, paste0(stem, "_", model_tag, "_", boot_run_id, ext))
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
  writeLines(c(paste0("**", item, "**"), "", md_tab(df)),
             ms_file(dir, stem, ".md"))
  ms_index <<- bind_rows(ms_index, tibble(item = item, file = csv))
  invisible(csv)
}
resp_lab <- function(r) unname(y_labels[r])

# Format a point estimate with its 95 % interval.
fmt_ci <- function(pt, lwr, upr) {
  ifelse(
    is.na(pt), "—",
    ifelse(is.finite(lwr) & is.finite(upr),
           sprintf("%.1f (%.1f–%.1f)", pt, lwr, upr),
           sprintf("%.1f", pt))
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
            by = "response")
table3 <- if (length(boot_summ)) {
  table3 %>%
    left_join(boot_tables$sel_freq %>%
                select(response, model, model_freq = sel_freq),
              by = c("response", "model")) %>%
    left_join(boot_tables$hyp_freq %>%
                select(response, hypothesis, hyp_freq = freq),
              by = c("response", "hypothesis"))
} else {
  table3 %>% mutate(model_freq = NA_real_, hyp_freq = NA_real_)
}
table3 <- table3 %>%
  mutate(
    covariates = purrr::map_chr(habitat, function(g) {
      paste(unlist(group_vars[habitat_sets[[g]]]), collapse = " + ")
    }),
    fixed = purrr::map2_chr(hypothesis, covariates, function(h, cv) {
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
write_ms_table(table3, "table3_selected_models",
               "Table 3 (tab:4topModels): selected models")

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
    left_join(boot_tables$sel_freq %>%
                select(response, model, model_freq = sel_freq),
              by = c("response", "model")) %>%
    left_join(boot_tables$hyp_freq %>%
                select(response, hypothesis, hyp_freq = freq),
              by = c("response", "hypothesis"))
} else {
  best_by_hyp %>% mutate(model_freq = NA_real_, hyp_freq = NA_real_)
}
hyp_order <- c("H3", "H2", "H1")
write_ms_table(
  best_by_hyp %>%
    arrange(factor(response, levels = responses$resp),
            factor(hypothesis, levels = hyp_order)) %>%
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
write_ms_table(table_s1, "tableS1_candidate_sets",
               "Table S1 (tab:S1aic): a priori candidate sets")

## 11.4 Table S2: coefficients of the selected models ----
table_s2 <- purrr::imap_dfr(sel_fits, function(m, r) {
  cf <- summary(m)$coefficients
  tibble(
    response = r, term = rownames(cf), estimate = cf[, 1],
    se = cf[, 2], statistic = cf[, 3], p_value = cf[, 4]
  )
}) %>%
  mutate(wald_lwr = estimate - 1.96 * se,
         wald_upr = estimate + 1.96 * se)
if (length(boot_summ)) {
  boot_ci_sel <- boot_tables$eq_coef %>%
    inner_join(sel_rows %>% select(response, model),
               by = c("response", "model")) %>%
    select(response, term, boot_lwr = lwr, boot_upr = upr)
  table_s2 <- left_join(table_s2, boot_ci_sel,
                        by = c("response", "term"))
}
# Semi-partial R2 as in 7_visualize_results.Rmd (r2beta, sgv).
# r2beta reports one value per model term, so both poly() time
# coefficients share their term's value; coefficients are matched
# to terms by dropping the poly() degree suffix.
if (requireNamespace("r2glmm", quietly = TRUE)) {
  sp_r2 <- purrr::imap_dfr(sel_fits, function(m, r) {
    pos <- responses$positive[responses$resp == r]
    sp <- r2glmm::r2beta(m, method = "sgv",
                         data = prep_data_apriori(r, pos),
                         partial = TRUE)
    tibble(response = r, model_term = as.character(sp$Effect),
           semi_partial_R2 = sp$Rsq, lower_CL = sp$lower.CL,
           upper_CL = sp$upper.CL)
  })
  write_ms_table(
    sp_r2 %>% mutate(response = resp_lab(response)) %>%
      arrange(response, desc(semi_partial_R2)),
    "table_semi_partial_r2",
    "Semi-partial R2 by model term (Results text)"
  )
  table_s2 <- table_s2 %>%
    mutate(model_term = gsub("(raw = TRUE\\))[12]", "\\1", term)) %>%
    left_join(sp_r2 %>% select(response, model_term,
                               semi_partial_R2_term = semi_partial_R2),
              by = c("response", "model_term")) %>%
    select(-model_term)
} else {
  cat("  r2glmm not installed -> semi-partial R2 omitted from S2\n")
}
table_s2 <- table_s2 %>%
  mutate(response = resp_lab(response)) %>%
  rename(Response = response, Term = term)
write_ms_table(table_s2, "tableS2_coefficients",
               "Table S2 (tab:S2coef): selected-model coefficients")

## 11.5 Hypothesis tests ----
write_ms_table(
  hyp_tests %>% mutate(response = resp_lab(response)),
  "table_hypothesis_tests",
  "New table: retention, intensity and group-drop tests"
)

## 11.6 Cross-validation table ----
write_ms_table(
  cv_results %>%
    transmute(Response = resp_lab(response), n, Spearman = spearman,
              RMSE = rmse, R2 = r2_oos),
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
      tidyr::pivot_wider(names_from = bin, values_from = all_of(col)) %>%
      left_join(prop_int, by = "response") %>%
      mutate(response = factor(resp_lab(response),
                               levels = unname(y_labels))) %>%
      arrange(response) %>%
      rename(Response = response) %>%
      select(Response, any_of(dnbr_labels),
             `Intensity selected (% reps)`)
  }
  write_ms_table(wide_cells("first"), "table4_first_crossing",
                 "Table 4 (tab:firstCross): first baseline crossing")
  write_ms_table(wide_cells("second"), "table5_second_crossing",
                 "Table 5 (tab:secondCross): second baseline crossing")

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
    ggsave(f, g, width = panel_dims[[grp]][1],
           height = panel_dims[[grp]][2], dpi = 300)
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
    full_join(cross_m3 %>% rename(m3_first = cross1,
                                  m3_second = cross2),
              by = c("response", "dnbr_raw")) %>%
    mutate(
      bin = dnbr_labels[match(dnbr_raw, dnbr_levels)],
      first_diff = m3_first - m2_first,
      flag = (!is.na(first_diff) & abs(first_diff) > 2) |
        (is.na(m2_first) != is.na(m3_first)) |
        (is.na(m2_second) != is.na(m3_second))
    ) %>%
    select(response, bin, m2_first, m3_first, first_diff, m2_second,
           m3_second, flag)
  write_ms_table(cmp_cross, "compare_crossings_m2_m3",
                 "Comparison: m2 vs m3 baseline crossings",
                 dir = cmp_dir)
  cat("  flagged response x bin changes:", sum(cmp_cross$flag), "\n")
}

## 11.9 Model and CV comparison ----
m2_cv <- load_obj(m2_cv_file)
cmp_models <- tibble(
  response = responses$resp,
  m2_formula = purrr::map_chr(m2_formulas, fmt_formula),
  m3_formula = purrr::map_chr(m3_formulas[responses$resp],
                              fmt_formula)
) %>%
  left_join(sel_rows %>% select(response, m3_model = model,
                                m3_R2m = R2m, m3_R2c = R2c),
            by = "response") %>%
  left_join(m2_cv %>% select(response, m2_spearman = spearman,
                             m2_rmse = rmse, m2_r2_oos = r2_oos),
            by = "response") %>%
  left_join(cv_results %>% select(response, m3_spearman = spearman,
                                  m3_rmse = rmse, m3_r2_oos = r2_oos),
            by = "response")
write_ms_table(cmp_models, "compare_models_m2_m3",
               "Comparison: m2 vs m3 formulas, R2 and CV",
               dir = cmp_dir)

## 11.10 Static figures and index ----
for (nm in names(static_figs)) {
  ext <- tools::file_ext(nm)
  dest <- ms_file(ms_fig_dir, tools::file_path_sans_ext(nm),
                  paste0(".", ext))
  stopifnot(file.copy(static_figs[[nm]], dest, overwrite = TRUE))
  ms_index <- bind_rows(ms_index, tibble(
    item = paste0(if (grepl("figure1", nm)) "Figure 1" else
      "Figure 2", " (copied from ", static_figs[[nm]], ")"),
    file = dest
  ))
}
writeLines(
  c("# Manuscript outputs index", "",
    sprintf("_Generated %s, bootstrap run id `%s`._", run_date,
            boot_run_id), "",
    md_tab(ms_index %>% arrange(item))),
  ms_file(ms_tab_dir, "manuscript_outputs_index", ".md")
)
print(ms_index)
section_msg(11, "Manuscript tables & figures", "DONE")

# 12. Session info ----
section_msg(12, "Session info", "START")
print(sessionInfo())
section_msg(12, "Session info", "DONE")
sink()

# End of script ----
