# ---
# title: Bird diversity responses to harvest intensity (RdNBR):
#   a priori GLMMs, bootstrap recovery curves and validation
# author: Brendan Casey
# created: 2026-12-16
# inputs:
#   - model_data.csv (anonymized, model-ready data; see README.md)
# outputs (all under output/, created as needed):
#   - models/candidate_fits_<resp>.rds: the 25 fitted candidates
#     and the null model per response (cache)
#   - models/allfit_flagged.rds, models/convergence_verdicts.rds:
#     convergence check of flagged fits (cache)
#   - bootstrap/boot_<resp>_reps<a>-<b>.rds: bootstrap chunks
#   - tables/: raw results (selection_all, convergence_check,
#     hypothesis_weights_full/_total, interaction_check,
#     bootstrap_failure_rates, hypothesis_freq_unconditional,
#     recovery_years_all, coefficients_all,
#     intensity_effect_with_without_VS, cv_estimation)
#   - tables/manuscript/: formatted manuscript tables (.csv + .md)
#   - figures/: recovery-curve figures (.png + .pdf)
#   - logs/harvest_severity_models_<timestamp>.log
# notes:
#   - Reproduces the model results of the revised manuscript
#     (Casey & Bayne, Predicting avian response to forest
#     harvesting using the Normalized Burn Ratio) from
#     model_data.csv. Ported from the authors' analysis pipeline
#     (apriori_models_pipeline.R); data cleaning and the spatial
#     filter to the Boreal and Foothills Natural Regions were done
#     before export and are not included.
#   - Hypotheses: H1 time since harvest only; H2 adds a linear
#     RdNBR term; H3 adds the time x RdNBR interaction. Each is
#     crossed with every subset of three covariate groups (LC land
#     cover, VS vegetation structure, SP survey context), plus a
#     random-effects-only model M0: 25 models per response, all
#     fitted to identical rows.
#   - Steps: fit the candidates (Section 4); check flagged fits
#     with lme4::allFit and refit unresolved ones with nAGQ = 0
#     (Section 5); summed Akaike weights per hypothesis and the
#     interaction check (Section 6); a block bootstrap that resamples
#     whole harvest areas, refits all 25 candidates and re-applies
#     the selection rule in each replicate (Sections 7-8);
#     coefficients, the RdNBR effect with and without VS (Section
#     9); grouped cross-validation (Section 10); manuscript tables
#     and figures (Sections 11-12).
#   - Recovery curves come from one model fixed for every response
#     (`curve_model`, H2_LC_VS_SP), with three sensitivity
#     approaches: its interaction form (H3_LC_VS_SP), the additive
#     model without vegetation structure (H2_LC_SP), and the model
#     selected in each replicate from all 25 ("unconditional").
#   - Run from this folder:
#       Rscript harvest_severity_models.R          full analysis
#       Rscript harvest_severity_models.R test     5 replicates,
#                                                  to output_test/
#       Rscript harvest_severity_models.R tables   rebuild tables
#                                                  and figures from
#                                                  saved outputs
#     The full run takes about 15 h with 20 cores, almost all in
#     the bootstrap (Section 7). Fits, allFit results and bootstrap
#     chunks are cached and reused, so an interrupted run resumes;
#     delete output/ to start again from scratch.
#   - Results do not depend on the number of workers: each
#     bootstrap replicate has its own fixed seed.
# ---

# 1. Setup ----

## 1.1 Load packages ----
# Versions are those used for the published results (R 4.5.0).
library(dplyr) # data manipulation (version: 1.2.1)
library(tidyr) # complete cases and reshaping (version: 1.3.2)
library(purrr) # iteration over responses and models (version: 1.0.4)
library(tibble) # tidy tables (version: 3.3.1)
library(lme4) # generalized linear mixed models (version: 1.1.37)
library(MuMIn) # AICc and R2 for GLMMs (version: 1.48.11)
library(ggplot2) # recovery figures (version: 4.0.3)
library(patchwork) # multipanel figures (version: 1.3.2)
library(parallel) # bootstrap and allFit workers (base R 4.5.0)

## 1.2 Run mode and output folders ----
args <- commandArgs(trailingOnly = TRUE)
test_mode <- "test" %in% args
tables_only <- "tables" %in% args
out_dir <- if (test_mode) "output_test" else "output"
out_sub <- c(
  "models", "bootstrap", "tables", "tables/manuscript", "figures",
  "logs"
)
for (s in out_sub) {
  dir.create(file.path(out_dir, s),
    showWarnings = FALSE,
    recursive = TRUE
  )
}
out_file <- function(sub, stem, ext) {
  file.path(out_dir, sub, paste0(stem, ext))
}
log_file <- out_file(
  "logs",
  paste0(
    "harvest_severity_models_", format(Sys.time(), "%Y-%m-%d_%H%M")
  ),
  ".log"
)
sink(log_file, split = TRUE)

## 1.3 Import data ----
# One row per survey location and year (see README.md). Grouping
# IDs are anonymized; predictors other than sampling_intensity are
# z-scores.
data_file <- "model_data.csv"
stopifnot(file.exists(data_file))
data <- read.csv(data_file, stringsAsFactors = FALSE)

# Validate columns, types and missing values before modelling.
id_cols <- c("harvest", "site", "harvested")
resp_cols <- c("richness", "shan", "FRic", "FEve", "FDiv", "FDis")
pred_cols <- c(
  "ss_dst_timelag_nbr", "dNBR_perc", "Coniferous", "Mixedwood",
  "Exposed_Barren_land", "Water", "canopy_standard_deviation",
  "Shrubs", "Herbs", "lat", "dist_to_edge", "sampling_intensity"
)
missing_cols <- setdiff(
  c(id_cols, "survey_year", resp_cols, pred_cols),
  names(data)
)
if (length(missing_cols)) {
  stop("Missing columns: ", paste(missing_cols, collapse = ", "))
}
stopifnot(
  all(vapply(data[c(resp_cols, pred_cols, "survey_year")],
    is.numeric, logical(1)
  )),
  !anyNA(data[c(id_cols, "survey_year", pred_cols)]),
  all(data$sampling_intensity > 0)
)
cat("  rows:", nrow(data), " harvest areas:",
  n_distinct(data$harvest), " sites:", n_distinct(data$site), "\n")

# 2. Parameters ----
# Effort scaling, the a priori model components, and the controls
# for selection, the bootstrap and the convergence check.

## 2.1 Effort and scaling constants ----
# Effort (count x duration) is standardized with the mean and SD
# used in the original analysis. Those were computed before 10
# rows with missing harvest area or covariates were dropped, so
# they differ slightly from this file's mean and SD. Using them
# keeps the optimizer on the same path for the less stable FRic,
# FEve and FDis fits.
si_center <- 956.87289845326166
si_scale <- 522.77717022897878
data <- data %>%
  mutate(si_z = (sampling_intensity - si_center) / si_scale)

# scale() constants of the full data set before filtering (see
# README.md), used to predict on the raw time and RdNBR scales.
scale_attrs <- list(
  ss_dst_timelag_nbr = c(
    center = 7.16759776536313, scale = 7.62956994443385
  ),
  dNBR_perc = c(
    center = 0.385766052922003, scale = 0.296076617244328
  )
)

## 2.2 A priori model components ----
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
base_terms <- c("si_z", "(1 | harvest/survey_year)")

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
  "si_z", "harvest", "survey_year"
))

## 2.3 Selection controls ----
# Selection rule: among eligible models with dAICc < 2, take the one
# with the fewest parameters; ties go to the lowest AICc.
daicc_threshold <- 2
# Rank fits with convergence warnings (flagged, not dropped) before
# the convergence check; Section 5 then removes fits that stay
# unresolved.
include_flagged <- TRUE
# Vegetation structure is partly caused by harvest, so candidates
# containing it form the "mediated" set; the rest are "total".
mediator_group <- "VS"
# Evidence-ratio thresholds for the support labels: ER > e (a
# difference of 2 AICc units) is support, ER >= 1 weak support.
er_supported <- exp(1)
er_weak <- 1
# allFit agreement thresholds; relative differences use a floor on
# the denominator so near-zero estimates do not inflate them.
allfit_fixef_tol <- 1e-3
allfit_rel_floor <- 0.01
allfit_loglik_tol <- 0.01

## 2.4 Recovery-curve models ----
curve_model <- "H2_LC_VS_SP"
curve_models <- c(
  main = curve_model,
  H3 = sub("^H2", "H3", curve_model),
  noVS = "H2_LC_SP"
)
nbr_step <- 0.10 # 10 percentage points of RdNBR for effect sizes

## 2.5 Bootstrap and cross-validation controls ----
group_var <- "harvest" # resampling unit: whole harvest areas
n_boot <- 500 # replicates per response
boot_chunk <- 100 # replicates per saved chunk
boot_seed <- 2026 # per-replicate seeds derive from this
n_workers <- max(1L, parallel::detectCores() - 2L)
max_boot_fail <- 0.05 # stop if fit errors exceed this share
k_folds <- 10 # grouped CV folds (folds are groups of harvest areas)
timelag_grid <- seq(0, 25, by = 0.5) # years since harvest
dnbr_levels <- c(10, 30, 50, 70, 90) # RdNBR bin midpoints (%)
dnbr_labels <- c("0-20", "20-40", "40-60", "60-80", "80-100")
si_z_ref <- 0 # effort at its mean for curves

if (test_mode) {
  n_boot <- 5
  boot_chunk <- 5
}

# 3. Response registry and helpers ----
# Model families, data preparation, fitting, selection, bootstrap,
# cross-validation and output helpers.

## 3.1 Response registry ----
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

#' Filter modelling rows for one response
#'
#' Drops rows with a missing response and, for Gamma responses,
#' rows with a response of zero; then keeps complete cases on every
#' candidate variable, so all candidates share identical rows (AICc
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
  d0 <- data %>% dplyr::filter(!is.na(.data[[resp]]))
  if (positive) {
    d0 <- d0 %>% dplyr::filter(.data[[resp]] > 0)
  }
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
#' f <- fit_model(build_candidates("richness")$formula[[2]], d,
#'   poisson())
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
#' `MuMIn::r.squaredGLMM()`, with an explicit intercept-only null
#' model fitted on the same rows; MuMIn would otherwise refit the
#' null by evaluating the call's `data` symbol, which could resolve
#' to the wrong data frame.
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
#' Saves the fitted list to `models/candidate_fits_<resp>.rds` and
#' reuses that file when it exists.
#'
#' @param resp character. Response name.
#' @param positive logical. Gamma positivity filter.
#' @return list: `table` (selection rows) and `fits`.
#'
#' @example
#' out <- fit_set("richness", FALSE)
#' out$table
fit_set <- function(resp, positive) {
  cand_file <- out_file("models", paste0("candidate_fits_", resp),
    ".rds")
  d <- prep_data_apriori(resp, positive)
  cat(sprintf(
    "  %s: %d rows (%d dropped by complete cases)\n",
    resp, nrow(d), attr(d, "rows_dropped")
  ))
  stopifnot(attr(d, "rows_dropped") == 0)

  if (file.exists(cand_file)) {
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
        paste(resp, "~ 1 + (1 | harvest/survey_year)"),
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

# Saved full-data candidate fits for one response.
load_cand_fits <- function(r) {
  readRDS(out_file("models", paste0("candidate_fits_", r), ".rds"))
}

## 3.5 Selection and hypothesis weights ----

#' Rank candidates by AICc and apply the selection rule
#'
#' dAICc and Akaike weights are computed among eligible models:
#' every fitted model when `flagged_ok` is TRUE, otherwise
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

# Label each candidate as part of the total or mediated set.
model_set <- function(habitat) {
  if_else(grepl(mediator_group, habitat), "mediated", "total")
}

#' Summarise hypothesis support within one candidate set
#'
#' @param tab tibble. Selection table with `set` and `eligible`.
#' @param which_set character. Value of `set` to summarise.
#' @return tibble per response x hypothesis: best model, its dAICc
#'   and R2m, summed Akaike weight, and ER_intensity, the evidence
#'   ratio of H2 + H3 against H1.
#'
#' @example
#' summarise_hypotheses(selection_all, "total")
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

#' Apply the selection rule within one set
#'
#' @param tab tibble. Selection table with `set`.
#' @param which_set character. "total" or "mediated".
#' @return tibble: response and the selected model in that set.
#'
#' @example
#' select_in_set(selection_all, "total")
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

# Label evidence ratios for harvest intensity.
support_label <- function(er) {
  case_when(
    er > er_supported ~ "supported",
    er >= er_weak ~ "weak",
    TRUE ~ "not supported"
  )
}

## 3.6 Convergence check helper ----

#' Classify one allFit result as a false positive or a real failure
#'
#' A convergence warning is a false positive when at least two
#' optimizers succeed and agree on the fixed effects and the
#' log-likelihood.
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

## 3.7 Bootstrap helpers ----

#' Resample whole harvest areas with replacement
#'
#' Duplicated areas get new IDs so random effects stay distinct.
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

#' Build a prediction grid on the raw time and RdNBR scales
#'
#' @param timelag numeric. Years since harvest.
#' @param dnbr numeric. RdNBR values in percent.
#' @return tibble with raw and scaled time and RdNBR, effort at
#'   `si_z_ref`, and every candidate covariate at 0 (its mean).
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
      # Convert RdNBR from percent to proportion before scaling.
      dNBR_perc = (dnbr_raw / 100 - ce_n) / sc_n,
      si_z = si_z_ref
    )
  for (v in unlist(group_vars)) {
    grid[[v]] <- 0
  }
  grid
}
curve_grid <- make_pred_grid(timelag_grid, dnbr_levels)
# RdNBR = 0 edge used for the pre-harvest baseline.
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

# Summarise first and second baseline crossings by RdNBR level.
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
#' Resamples harvest areas, refits all candidates (no optimizer
#' retry), reruns the selection rule, and returns per-model
#' statistics, coefficients, curves and crossing years. Reads
#' `boot_d`, `boot_cands` and `boot_fam`, which are exported to
#' each worker per response.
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

# Bootstrap chunk file for one response and range of replicates.
boot_chunk_file <- function(resp, reps) {
  out_file(
    "bootstrap",
    sprintf("boot_%s_reps%03d-%03d", resp, min(reps), max(reps)),
    ".rds"
  )
}

# Saved chunk files for one response.
chunk_files_for <- function(resp) {
  list.files(
    file.path(out_dir, "bootstrap"),
    pattern = sprintf("^boot_%s_reps.*\\.rds$", resp),
    full.names = TRUE
  )
}

#' Summarise bootstrap crossing years
#'
#' @param conv tibble. Replicate crossing years with `conv_year`,
#'   `conv_year2`, `ref_mean`, grouped as required.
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

#' Summarise the bootstrap for one response
#'
#' Builds curves and recovery years for each model in
#' `curve_models` (fixed in every replicate) and for the
#' unconditional selection (the selection rule re-applied to all 25
#' candidates in each replicate), with bootstrap coefficient
#' intervals, failure rates and the hypothesis frequency of the
#' unconditional selection.
#'
#' @param resp character. Response name.
#' @return list of tibbles: fail, pred, conv, rec_years, coef_ci,
#'   hyp_freq.
#'
#' @example
#' boot_summary("FDiv")
boot_summary <- function(resp) {
  files <- chunk_files_for(resp)
  if (!length(files)) {
    stop("No bootstrap chunks for ", resp, " in ", out_dir)
  }
  chunks <- lapply(files, readRDS)
  pick <- function(x) bind_rows(lapply(chunks, `[[`, x))
  stats <- pick("stats")
  coefs <- pick("coefs")
  pred <- pick("pred")
  conv <- pick("conv")
  rm(chunks)
  miss <- setdiff(curve_models, unique(pred$model))
  if (length(miss)) {
    stop(resp, ": chunks lack models ", paste(miss, collapse = ", "))
  }

  fail <- stats %>%
    filter(model %in% curve_models) %>%
    group_by(model) %>%
    summarise(
      n_reps = n(),
      fit_error_rate = mean(is.na(AICc)),
      conv_warning_rate = mean(!converged & !is.na(AICc)),
      .groups = "drop"
    ) %>%
    mutate(response = resp, .before = 1)

  # Unconditional: the selection rule over all 25 candidates.
  uncond_sel <- purrr::map_dfr(split(stats, stats$rep), function(s) {
    rank_and_select(s, flagged_ok = include_flagged) %>%
      filter(selected) %>%
      select(rep, model, hypothesis)
  })
  reps <- sort(unique(stats$rep))
  selections <- c(
    purrr::map(curve_models, function(m) {
      tibble(rep = reps, model = m)
    }),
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
  # replicate-based intervals.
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
      filter(model %in% curve_models) %>%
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

## 3.8 Cross-validation helpers ----

#' Grouped cross-validation by harvest area
#'
#' @param resp character. Response name.
#' @param positive logical. Gamma positivity filter.
#' @param formula formula. Model to cross-validate.
#' @param k integer. Number of folds.
#' @return tibble of held-out observations and predictions.
#'
#' @example
#' f <- build_candidates("richness")$formula[[2]]
#' cv_block("richness", FALSE, f)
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
#' @param cv_df tibble. Output of `cv_block()`.
#' @return One-row tibble: n, Spearman, RMSE, out-of-sample R2.
#'
#' @example
#' cv_metrics(cv_block("richness", FALSE, f))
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

## 3.9 Output, plot and label helpers ----

#' Format a data frame as a GitHub markdown table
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

#' Write a table as .csv (and optionally .md)
#'
#' @param df data.frame. Table to write.
#' @param sub character. Subfolder of `out_dir`.
#' @param stem character. File stem.
#' @param item character. Title written above the markdown table.
#' @param md logical. Also write a markdown copy.
#' @return The .csv path, invisibly.
#'
#' @example
#' write_table(head(mtcars), "tables", "demo", "Demo", md = TRUE)
write_table <- function(df, sub, stem, item, md = FALSE) {
  csv <- out_file(sub, stem, ".csv")
  write.csv(df, csv, row.names = FALSE)
  if (md) {
    writeLines(
      c(paste0("**", item, "**"), "", md_tab(df)),
      out_file(sub, stem, ".md")
    )
  }
  invisible(csv)
}

#' Save a figure as .png and .pdf
#'
#' @param g ggplot or patchwork object.
#' @param stem character. File stem.
#' @param width,height numeric. Size in inches.
#' @return The .png path, invisibly.
#'
#' @example
#' save_fig(g, "demo", 7, 4)
save_fig <- function(g, stem, width, height) {
  png <- out_file("figures", stem, ".png")
  ggsave(png, g, width = width, height = height, dpi = 300)
  ggsave(out_file("figures", stem, ".pdf"), g,
    width = width, height = height
  )
  invisible(png)
}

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
resp_lab <- function(r) unname(y_labels[r])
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
#' @param pdat tibble. `timelag_raw`, `dnbr_raw`, `pred_med`,
#'   `lwr`, `upr`.
#' @param cdat tibble. Crossing summary with `ref_med`, `ref_lwr`,
#'   `ref_upr`.
#' @param ylab character. y-axis label.
#' @return ggplot object, or NULL when `pdat` is empty.
#'
#' @example
#' plot_recovery(pdat, cdat, "Richness")
plot_recovery <- function(pdat, cdat, ylab) {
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
  p +
    geom_hline(
      yintercept = ref$ref_med, linetype = "dashed",
      colour = "grey30"
    ) +
    geom_ribbon(aes(ymin = lwr, ymax = upr),
      colour = NA,
      alpha = 0.20
    ) +
    geom_line(linewidth = 0.7) +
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
      labels = gsub("-", "–", dnbr_labels),
      drop = FALSE
    ) +
    scale_fill_manual(
      values = nbr_pal, guide = "none",
      limits = as.character(dnbr_levels),
      drop = FALSE
    ) +
    coord_cartesian(xlim = c(0, 25)) +
    labs(x = "Time since harvest (yr)", y = ylab) +
    theme_val
}

# Format a point estimate with its 95 % interval. The point is the
# crossing of the median curve and the interval comes only from
# replicates that crossed, so the point can fall outside it; the
# interval is then dropped, as it does not describe the point.
fmt_ci <- function(pt, lwr, upr) {
  covers <- is.finite(lwr) & is.finite(upr) &
    pt >= round(lwr, 1) & pt <= round(upr, 1)
  ifelse(
    is.na(pt), "—",
    ifelse(covers,
      sprintf("%.1f (%.1f–%.1f)", pt, lwr, upr),
      sprintf("%.1f", pt)
    )
  )
}

# Display names for model terms.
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
    gsub("dNBR_perc", "RΔNBR", .) %>%
    gsub(":", " × ", .)
}

# 4. Fit candidate sets ----
# Fit the 25 candidates per response and rank them by AICc. Fits
# with convergence warnings are kept at this stage and checked in
# Section 5.

## 4.1 Fit candidates ----
cand_out <- purrr::pmap(
  responses %>% select(resp, positive),
  function(resp, positive) fit_set(resp, positive)
)
names(cand_out) <- responses$resp

## 4.2 Rank ----
selection_m3 <- purrr::map_dfr(cand_out, function(x) {
  rank_and_select(x$table)
})
# n_obs must be identical within each response.
n_obs_check <- selection_m3 %>%
  filter(!is.na(n_obs)) %>%
  group_by(response) %>%
  summarise(
    n_distinct = n_distinct(n_obs), n_obs = n_obs[1],
    .groups = "drop"
  )
print(n_obs_check)
stopifnot(all(n_obs_check$n_distinct == 1))
rm(cand_out)

# 5. Convergence check ----
# Refit every flagged candidate with all available optimizers
# (lme4::allFit). A warning is a false positive when the successful
# optimizers agree on the fixed effects and log-likelihood;
# otherwise the model is refitted with nAGQ = 0 and maxfun = 2e5,
# and excluded from ranking and weights if that also fails.

## 5.1 allFit on flagged models ----
flagged <- selection_m3 %>%
  filter(!converged, !is.na(AICc)) %>%
  select(response, model)
cat("  flagged full-data fits:", nrow(flagged), "\n")
allfit_file <- out_file("models", "allfit_flagged", ".rds")
if (file.exists(allfit_file)) {
  af_out <- readRDS(allfit_file)
  cat("  reusing", allfit_file, "\n")
} else if (nrow(flagged)) {
  # Stored calls hold the symbols `family`, `optimizer`, `maxfun`
  # and `nagq` (local to fit_model()), which do not exist on the
  # workers. They are replaced so allFit can re-evaluate each call,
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
} else {
  af_out <- list()
}

## 5.2 Verdicts and nAGQ = 0 refits ----
verdict_file <- out_file("models", "convergence_verdicts", ".rds")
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
  if (!nrow(conv_check)) {
    conv_check <- tibble(
      response = character(), model = character(),
      optimizer = character(), logLik = numeric(),
      max_rel_diff_fixef = numeric(), message = character(),
      verdict = character()
    )
  }
  saveRDS(conv_check, verdict_file)
}
write_table(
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

## 5.3 Selection table with verdicts applied ----
# The nAGQ = 0 refit only decides whether a flagged model stays in
# the ranking; its likelihood is not used. Fits that remain failed
# are excluded from ranking and weights (flagged_ok = FALSE).
verdicts <- conv_check %>% distinct(response, model, verdict)
selection_all <- selection_m3 %>%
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
write_table(
  selection_all %>%
    select(
      response, set, model, hypothesis, habitat, df, logLik,
      AICc, dAICc, weight, R2m, R2c, conv_verdict, converged,
      eligible, in_top_set, selected, n_obs
    ),
  "tables", "selection_all",
  "Selection table with convergence verdicts applied"
)
stopifnot(all(curve_models %in% selection_all$model))

# 6. Hypothesis weights and interaction check ----
# Summed Akaike weights per hypothesis over all 25 models (main
# text) and over the 13 models without vegetation structure
# (sensitivity). ER_intensity is (w_H2 + w_H3) / w_H1.

## 6.1 Hypothesis weights ----
hyp_full <- summarise_hypotheses(
  mutate(selection_all, set = "full"), "full"
) %>%
  left_join(
    selection_all %>%
      filter(selected) %>%
      select(response, selected_in_set = model),
    by = "response"
  ) %>%
  mutate(set = "full", .after = response) %>%
  mutate(support = support_label(ER_intensity))
hyp_total <- summarise_hypotheses(selection_all, "total") %>%
  left_join(select_in_set(selection_all, "total"),
    by = "response"
  ) %>%
  mutate(set = "total", .after = response) %>%
  mutate(support = support_label(ER_intensity))
# Weights must sum to 1 within each response and set.
for (h in list(hyp_full, hyp_total)) {
  w_sum <- h %>%
    group_by(response) %>%
    summarise(w = sum(sum_weight), .groups = "drop")
  stopifnot(all(abs(w_sum$w - 1) < 1e-8))
}
write_table(hyp_full, "tables", "hypothesis_weights_full",
  "Hypothesis weights, all 25 models",
  md = TRUE
)
write_table(hyp_total, "tables", "hypothesis_weights_total",
  "Hypothesis weights, 13 models without vegetation structure",
  md = TRUE
)
print(hyp_full %>% distinct(response, ER_intensity, support))

## 6.2 Interaction check ----
# H3 against H2 with the same covariate groups; the interaction is
# supported where H3 is at least `daicc_threshold` AICc better.
interaction_check <- selection_all %>%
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
write_table(interaction_check, "tables", "interaction_check",
  "Interaction check: AICc of H2 minus H3, same covariate groups",
  md = TRUE
)
print(interaction_check %>% filter(H3_supported | curve_groups))

# 7. Selection-inside-bootstrap ----
# For each response, resample whole harvest areas, refit all 25
# candidates and re-apply the selection rule, in parallel. Each
# chunk is saved as soon as it finishes and existing chunks are
# skipped, so an interrupted run resumes where it stopped. Seeds
# are fixed per replicate (boot_seed + 1000 * response index +
# replicate), so results do not depend on worker scheduling.
if (!tables_only) {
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

    for (s in seq(1, n_boot, by = boot_chunk)) {
      reps <- s:min(s + boot_chunk - 1, n_boot)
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
  cat("  tables mode: summarizing existing bootstrap chunks\n")
}

# 8. Bootstrap summaries ----
# Failure rates, the hypothesis selected per replicate, and recovery
# years (first and second baseline crossings) for the curve model,
# its sensitivity models and the unconditional selection.
boot_res <- purrr::map(setNames(nm = responses$resp), boot_summary)
boot_tab <- function(k) bind_rows(purrr::map(boot_res, k))
fail_tab <- boot_tab("fail")
write_table(fail_tab, "tables", "bootstrap_failure_rates",
  "Bootstrap fit errors and convergence warnings"
)
if (any(fail_tab$fit_error_rate > max_boot_fail)) {
  stop("Bootstrap fit-error rate above ", max_boot_fail)
}
write_table(boot_tab("hyp_freq"), "tables",
  "hypothesis_freq_unconditional",
  "Hypothesis selected per replicate, all 25 models"
)
rec_years <- boot_tab("rec_years")
write_table(
  rec_years %>%
    select(
      response, approach, bin, dnbr_raw, cross1, conv_med,
      conv_lwr, conv_upr, prop_no_recovery, cross2, conv2_med,
      conv2_lwr, conv2_upr, prop_second, ref_med, ref_lwr,
      ref_upr, n_reps
    ),
  "tables", "recovery_years_all",
  "Recovery years, curve model and sensitivity approaches"
)

# 9. Coefficients and the intensity effect ----
# Wald estimates from the full-data fits, with bootstrap intervals
# from the same replicates as the curves; then the RdNBR effect with
# and without vegetation structure.

## 9.1 Coefficients ----
coef_tab <- purrr::map_dfr(responses$resp, function(r) {
  fits <- load_cand_fits(r)$fits
  purrr::map_dfr(curve_models, function(m) {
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
  left_join(boot_tab("coef_ci"),
    by = c("response", "model", "term")
  )
write_table(coef_tab, "tables", "coefficients_all",
  "Coefficients of the curve model and its sensitivity models"
)

## 9.2 Intensity effect with and without VS ----
# Percent change in the response per 10 percentage points of RdNBR
# (log link), with the AICc and R2m gained by adding VS.
sc_n <- scale_attrs$dNBR_perc[["scale"]]
pct_step <- function(b) 100 * (exp(b * nbr_step / sc_n) - 1)
intensity_vs <- purrr::map_dfr(responses$resp, function(r) {
  b <- function(m, col) {
    coef_tab[[col]][coef_tab$response == r & coef_tab$model == m &
      coef_tab$term == "dNBR_perc"]
  }
  s <- function(m, col) {
    selection_all[[col]][selection_all$response == r &
      selection_all$model == m]
  }
  mw <- curve_models[["main"]]
  mo <- curve_models[["noVS"]]
  tibble(
    response = r,
    beta_with_VS = b(mw, "estimate"), se_with_VS = b(mw, "se"),
    boot_lwr_with_VS = b(mw, "boot_lwr"),
    boot_upr_with_VS = b(mw, "boot_upr"),
    beta_without_VS = b(mo, "estimate"),
    se_without_VS = b(mo, "se"),
    boot_lwr_without_VS = b(mo, "boot_lwr"),
    boot_upr_without_VS = b(mo, "boot_upr"),
    pct_per_10pt_with_VS = pct_step(beta_with_VS),
    pct_per_10pt_without_VS = pct_step(beta_without_VS),
    dAICc_add_VS = s(mw, "AICc") - s(mo, "AICc"),
    dR2m_add_VS = s(mw, "R2m") - s(mo, "R2m")
  )
})
write_table(intensity_vs, "tables",
  "intensity_effect_with_without_VS",
  "RdNBR coefficient with and without VS (log link)"
)

# 10. Grouped cross-validation ----
# Out-of-sample skill of the curve model: 10 folds of whole harvest
# areas, marginal predictions (random effects set to zero). Seeds
# are fixed per response (boot_seed + response index).
cv_file <- out_file("tables", "cv_estimation", ".csv")
if (!tables_only || !file.exists(cv_file)) {
  cv_est <- purrr::map_dfr(seq_len(nrow(responses)), function(i) {
    r <- responses$resp[i]
    f <- build_candidates(r) %>%
      filter(model == curve_model) %>%
      pull(formula)
    set.seed(boot_seed + i)
    cv_metrics(cv_block(r, responses$positive[i], f[[1]])) %>%
      mutate(response = r, model = curve_model, .before = 1)
  })
  write_table(cv_est, "tables", "cv_estimation",
    paste0("Grouped CV of ", curve_model)
  )
} else {
  cv_est <- read.csv(cv_file)
}
print(cv_est)

# 11. Manuscript tables ----
# Formatted tables in tables/manuscript/ (.csv + .md). README.md
# maps each file to its table in the manuscript.
ms_tab <- "tables/manuscript"
approach_labels <- c(
  main = paste0(curve_models[["main"]], " (estimation)"),
  H3 = curve_models[["H3"]],
  noVS = paste0(curve_models[["noVS"]], " (no VS)"),
  unconditional = "unconditional (all 25)"
)

## 11.1 Hypothesis support ----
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
write_table(pretty_hyp(hyp_full), ms_tab,
  "hypothesis_weights_full",
  "Hypothesis support, all 25 models",
  md = TRUE
)
write_table(pretty_hyp(hyp_total), ms_tab,
  "hypothesis_weights_total",
  "Hypothesis support, models without vegetation structure",
  md = TRUE
)

## 11.2 Recovery years ----
rec_cells <- rec_years %>%
  mutate(
    first = fmt_ci(cross1, conv_lwr, conv_upr),
    second = fmt_ci(cross2, conv2_lwr, conv2_upr),
    no_cross = sprintf("%.0f", 100 * prop_no_recovery),
    Response = factor(resp_lab(response),
      levels = unname(y_labels)
    )
  )
write_table(
  rec_cells %>%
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
  ms_tab, "recovery_years_main",
  paste0("Recovery years by RdNBR class, ", curve_model),
  md = TRUE
)
write_table(
  rec_cells %>%
    mutate(approach = factor(approach,
      levels = names(approach_labels)
    )) %>%
    arrange(Response, approach, dnbr_raw) %>%
    transmute(Response,
      Approach = unname(approach_labels[as.character(approach)]),
      `RdNBR class` = bin, `First crossing` = first,
      `Second crossing` = second,
      `No first crossing (%)` = no_cross
    ),
  ms_tab, "recovery_years_sensitivity",
  "Recovery years, curve model and sensitivity approaches",
  md = TRUE
)

## 11.3 Coefficients and intensity effect ----
write_table(
  coef_tab %>%
    filter(model %in% curve_models[c("main", "H3")]) %>%
    transmute(
      Response = resp_lab(response), Model = model,
      Term = pretty_term(term), estimate, se, p_value,
      wald_lwr, wald_upr, boot_lwr, boot_upr
    ),
  ms_tab, "coefficients_estimation",
  paste0(
    "Coefficients of ", curve_models[["main"]], " and ",
    curve_models[["H3"]]
  ),
  md = TRUE
)
write_table(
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
  ms_tab, "intensity_effect_with_without_VS",
  "RdNBR coefficient with and without VS",
  md = TRUE
)

## 11.4 Candidate sets, convergence and cross-validation ----
write_table(
  selection_all %>%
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
  ms_tab, "candidate_sets_all",
  "All 25 candidates per response",
  md = TRUE
)
write_table(
  conv_check %>%
    transmute(
      Response = resp_lab(response), Model = model,
      Optimizer = optimizer, logLik,
      `Max rel. diff. fixef` = max_rel_diff_fixef,
      Verdict = verdict
    ),
  ms_tab, "convergence_check",
  "Convergence check of flagged fits",
  md = TRUE
)
write_table(
  cv_est %>%
    transmute(
      Response = resp_lab(response), n,
      Spearman = spearman, RMSE = rmse, R2 = r2_oos
    ),
  ms_tab, "cv_estimation",
  paste0("Grouped CV of ", curve_model),
  md = TRUE
)

# 12. Recovery figures ----
# Curves from the curve model by RdNBR bin (Figures 3 and 4 and a
# six-panel version), plus six-panel figures for the H3 and no-VS
# sensitivity models (Figures S1 and S2).
pred_all <- boot_tab("pred")
conv_all <- boot_tab("conv")
get_ap <- function(tab, r, a) {
  filter(tab, response == r, approach == a)
}
fig_sets <- list(main = list(), H3 = list(), noVS = list())
for (r in responses$resp) {
  for (a in names(fig_sets)) {
    fig_sets[[a]][[r]] <- plot_recovery(
      get_ap(pred_all, r, a), get_ap(conv_all, r, a), y_labels[[r]]
    )
  }
}
fig_stems <- c(
  main = curve_models[["main"]],
  H3 = curve_models[["H3"]],
  noVS = paste0("total_", curve_models[["noVS"]])
)
fig_groups <- list(
  taxonomic = list(resp = c("richness", "shan"), height = 4),
  functional = list(resp = c("FRic", "FEve", "FDiv", "FDis"),
                    height = 8),
  all = list(resp = responses$resp, height = 11)
)
for (fs in names(fig_sets)) {
  # Sensitivity curves are drawn for all six responses only.
  grps <- if (fs == "main") names(fig_groups) else "all"
  for (grp in grps) {
    figs <- fig_sets[[fs]][fig_groups[[grp]]$resp]
    figs[-1] <- lapply(figs[-1], function(g) {
      g + theme(legend.position = "none")
    })
    g <- patchwork::wrap_plots(figs, ncol = 2) +
      patchwork::plot_layout(guides = "collect") +
      patchwork::plot_annotation(tag_levels = "a")
    save_fig(g,
      paste0("recovery_curves_", grp, "_", fig_stems[[fs]]),
      10, fig_groups[[grp]]$height
    )
  }
}

# 13. Session info ----
print(sessionInfo())
sink()

# End of script ----
