# ====================================================================
# 6_validation.R
# Model validation: grouped CV, cluster-bootstrap CIs, and
# selection stability. Companion to 5_GLMMs.Rmd. Uses the _m2 models.
# Author: Brendan Casey
# ====================================================================
#
# PURPOSE
#   Adds three things the reviewer pre-empt audit flagged:
#     A. Grouped (leave-harvest-out) cross-validation of
#        out-of-sample predictive skill.
#     B. Cluster-bootstrap confidence intervals for predictions
#        and recovery/convergence years.
#     C. A dredge-inside-bootstrap loop giving honest predictor
#        selection-stability.
#
# MODEL FORM = _m2
#   Parts A and B use each response's `_m2` model from 5_GLMMs.Rmd,
#   i.e. the models that GENERATED THE PUBLISHED FIGURES
#   (pred_*_m2). Two consequences vs _m1:
#     (i) Effort enters as a COVARIATE (scale(sampling_intensity)),
#         not an offset. CV predicts using each test row's real
#         effort; recovery curves hold effort at its mean.
#     (ii) The _m2 interaction structures are heterogeneous and
#          are preserved exactly:
#            richness : poly(timelag,2,raw) * dNBR_perc
#            shan     : poly(timelag,2,raw) + poly(dNBR_perc,2)
#            FRic     : poly(timelag,2,raw) * dNBR_perc
#            FEve     : poly(timelag,2,raw):dNBR_perc  # interax only
#            FDiv     : timelag * dNBR_perc            # linear x lin
#            FDis     : poly(timelag,2,raw) + dNBR_perc
#   REPORTING IMPLICATION: validating _m2 means the Methods should
#   describe effort as a covariate (not an offset). Reconcile the
#   manuscript text (currently says "offset").
#
# IN-FORMULA scale() FIX
#   scale(sampling_intensity) inside a glmer formula does NOT store
#   centering/scaling, so predict() on newdata would re-scale using
#   the newdata's own mean/sd (wrong). We precompute a standardized
#   effort column `si_z` ONCE on the full data and use it in every
#   formula. Setting si_z = 0 in the grid holds effort at its
#   (full-data) mean, matching ggpredict.
#
# CONFIRMATORY MODEL CAVEAT
#   The _m2 covariate sets came from dredge, so the Part B CIs are
#   CONDITIONAL ON THE SELECTED STRUCTURE and are narrower than a
#   fully post-selection-honest interval. The unconditional
#   selection picture is in Part C (dredge re-run inside every
#   replicate). State this when reporting Part B.
#
# BEFORE RUNNING (search for `## VERIFY`)
#   1. Data path + object name.
#   2. Unharvested/reference indicator (assumed `harvest`, "n").
#   3. Grouping variable (`HFI_ID`) and effort column
#      (`sampling_intensity`).
#   4. Predictor scale/center are captured in `scale_attrs` (used
#      to back-transform the curve grid).
#
# RUNTIME
#   Parts B and C are expensive (glmer refits x hundreds of
#   replicates x 6 responses) and will throw convergence warnings
#   on some replicates. Defaults are small; scale up once
#   confirmed. Run section by section rather than sourcing blindly.
# ====================================================================

# ---- section banner helper -----------------------------------------
# Announce the START / DONE of each numbered section (with a
# timestamp) so a long source() run is easy to follow in the console.
n_sections <- 10L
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

# 1. Libraries -------------------------------------------------------
section_msg(1, "Libraries", "START")
library(dplyr)
library(tidyr)
library(purrr)
library(tibble)
library(lme4)
library(MuMIn)
library(ggplot2)
section_msg(1, "Libraries", "DONE")

# 2. Parameters & data setup -----------------------------------------
section_msg(2, "Parameters & data setup", "START")
## Set project root if needed, e.g.:
# setwd(rprojroot::find_rstudio_root_file())

## VERIFY 1: data
data_file <- file.path(
  "0_data",
  "manual",
  "for_models",
  "bd_cov_processed_scaled_filtered_2023-04-19.rData"
)
load(data_file)
data <- bd_cov_processed_scaled_filtered %>%
  dplyr::filter(n_count <= 5)

## VERIFY 2/3: key columns
group_var <- "HFI_ID" # blocking unit for CV / bootstrap
year_var <- "survey_year"
effort_var <- "sampling_intensity"
ref_flag <- "harvest" # unharvested reference indicator
ref_level <- "n" # value of `ref_flag` = reference

## Precompute standardized effort ONCE on full data (replaces the
## in-formula scale()).
data <- data %>%
  mutate(si_z = as.numeric(scale(.data[[effort_var]])))

## MATRIX-COLUMN FIX. scale() stored the predictors as 1-column
## matrices. lme4's predict() on newdata fails on these ("wrong
## number of columns in new data"), and dplyr filter() warns.
## Capture each scaled predictor's center/scale for back-transform
## (make_grid), THEN coerce every 1-column-matrix column to a plain
## numeric vector so fit + predict behave.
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

## Run controls
set.seed(2026)
run_cv <- FALSE # Part A (Section 4): grouped CV; FALSE to skip
run_bootci <- TRUE # Part B (Section 5): bootstrap CIs; FALSE ->
run_stability <- FALSE # Part C (Section 8): set FALSE to skip it
run_multipanel <- TRUE # Section 7: composite shared-legend figures
run_report <- TRUE # Section 9: splice results into manuscript-ready
# markdown (reads the in-memory objects from the sections above +
# links the figures; skipped parts are simply omitted)
## When run_bootci = FALSE, load pred_ci_all/conv_ci_all from here.
## Defaults to the most recent saved boot_ci_m2_*.rData in the
## validation folder; set an explicit path to load a specific run.
boot_ci_file <- {
  saved <- sort(list.files(
    file.path("3_output", "validation"),
    pattern = "^boot_ci_m2_.*\\.rData$",
    full.names = TRUE
  ))
  if (length(saved)) {
    tail(saved, 1)
  } else {
    file.path(
      "3_output",
      "validation",
      paste0("boot_ci_m2_", Sys.Date(), ".rData")
    )
  }
}
k_folds <- 10 # grouped CV folds (folds are groups of blocks)
n_boot_ci <- 500 # cluster-bootstrap replicates for Part B
n_boot_stab <- 100 # dredge-inside-bootstrap replicates for Part C
timelag_grid <- seq(0, 25, by = 0.5) # yr since harvest, curves
# Severity groupings mirror 8_community_ordination.R: five equal 20%
# dNBR bins (0-20, 20-40, 40-60, 60-80, 80-100 %). Each recovery curve
# is drawn at its bin MIDPOINT (10, 30, 50, 70, 90 %) and labelled by
# the bin range, so both scripts use the same severity groupings.
dnbr_levels <- c(10, 30, 50, 70, 90) # dNBR bin midpoints (%), one curve each
dnbr_labels <- c("0-20", "20-40", "40-60", "60-80", "80-100")
si_z_ref <- 0 # effort at full-data mean for curves (si_z = 0)
section_msg(2, "Parameters & data setup", "DONE")

# 3. Response registry & fitting helpers -----------------------------
section_msg(3, "Response registry & fitting helpers", "START")
# Exact _m2 formulas from 5_GLMMs.Rmd, with
# scale(sampling_intensity) -> si_z.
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
  ~resp      , ~family           , ~positive , ~has_interaction ,
  "richness" , "poisson"         , FALSE     , TRUE             ,
  "shan"     , "Gamma(link=log)" , TRUE      , FALSE            ,
  "FRic"     , "Gamma(link=log)" , TRUE      , TRUE             ,
  "FEve"     , "Gamma(link=log)" , TRUE      , TRUE             ,
  "FDiv"     , "Gamma(link=log)" , TRUE      , TRUE             ,
  "FDis"     , "Gamma(link=log)" , TRUE      , FALSE
)

fit_m2 <- function(resp, dat) {
  fam <- responses %>%
    filter(resp == !!resp) %>%
    pull(family) %>%
    {
      eval(parse(text = .))
    }
  lme4::glmer(
    m2_formulas[[resp]],
    data = dat,
    family = fam,
    na.action = na.fail,
    control = glmerControl(
      optimizer = "bobyqa",
      optCtrl = list(maxfun = 1e9)
    )
  )
}

# Per-response row filter (drop NA response/area; enforce
# positivity for Gamma).
prep_data <- function(resp, positive) {
  d <- data %>%
    dplyr::filter(!is.na(.data[[resp]]), !is.na(area))
  if (positive) {
    d <- d %>% dplyr::filter(.data[[resp]] > 0)
  }
  d
}
section_msg(3, "Response registry & fitting helpers", "DONE")

# 4. Grouped cross-validation (Part A) -------------------------------
section_msg(4, "Grouped cross-validation (Part A)", "START")
# Folds are sets of whole harvest blocks (group_var). Prediction is
# MARGINAL (re.form = NA) -- fixed effects only -- because a new
# harvest block has no estimable random effect operationally.
# Effort (si_z) is a covariate, so test rows keep their real effort.
cv_block <- function(resp, positive, k = k_folds) {
  d <- prep_data(resp, positive)
  blocks <- unique(d[[group_var]])
  fold_of <- setNames(
    sample(rep(seq_len(k), length.out = length(blocks))),
    blocks
  )

  purrr::map_dfr(seq_len(k), function(f) {
    test_blocks <- names(fold_of)[fold_of == f]
    train <- d %>%
      filter(!.data[[group_var]] %in% test_blocks)
    test <- d %>%
      filter(.data[[group_var]] %in% test_blocks)
    m <- tryCatch(fit_m2(resp, train), error = function(e) NULL)
    if (is.null(m)) {
      return(tibble())
    }
    test %>%
      mutate(
        obs = .data[[resp]],
        pred = predict(m, newdata = test, re.form = NA, type = "response"),
        fold = f,
        response = resp
      )
  })
}

cv_metrics <- function(cv_df) {
  cv_df %>%
    summarise(
      n = n(),
      spearman = suppressWarnings(
        cor(obs, pred, method = "spearman")
      ),
      rmse = sqrt(mean((obs - pred)^2)),
      # out-of-sample R2
      r2_oos = 1 -
        sum((obs - pred)^2) /
          sum((obs - mean(obs))^2),
      .groups = "drop"
    )
}

if (run_cv) {
  cv_results <- responses %>%
    transmute(resp, positive) %>%
    pmap_dfr(function(resp, positive) {
      cv_metrics(cv_block(resp, positive)) %>%
        mutate(response = resp, .before = 1)
    })

  print(cv_results)
  save(
    cv_results,
    file = paste0("3_output/validation/cv_results_m2_", Sys.Date(), ".rData")
  )
} else {
  cat("  run_cv = FALSE -> Part A skipped\n")
}
# Given in-sample marginal R2 of 0.05-0.24 (Table 3), expect modest
# r2_oos. Positive, non-trivial r2_oos supports "predictive";
# near-zero argues for reframing as explanatory.
section_msg(4, "Grouped cross-validation (Part A)", "DONE")

# 5. Cluster-bootstrap CIs (Part B) ----------------------------------
section_msg(5, "Cluster-bootstrap CIs (Part B)", "START")
# Resample whole harvest blocks WITH replacement, re-labelling
# duplicates with fresh IDs so the random-effects machinery treats
# repeated draws as distinct clusters.
resample_blocks <- function(d) {
  blocks <- unique(d[[group_var]])
  drawn <- sample(blocks, length(blocks), replace = TRUE)
  purrr::imap_dfr(drawn, function(b, i) {
    d %>%
      filter(.data[[group_var]] == b) %>%
      mutate(!!group_var := paste0(b, "_bs", i))
  })
}

# Curve grid: timelag x dNBR level, effort held at mean
# (si_z = si_z_ref). Back-transform NBR/timelag axes via the
# center/scale captured in `scale_attrs` (the columns themselves
# were coerced to plain numeric and no longer carry attributes).
make_grid <- function(d) {
  ce_t <- scale_attrs$ss_dst_timelag_nbr["center"]
  sc_t <- scale_attrs$ss_dst_timelag_nbr["scale"]
  ce_n <- scale_attrs$dNBR_perc["center"]
  sc_n <- scale_attrs$dNBR_perc["scale"]
  ## VERIFY 4: scale/center captured in `scale_attrs` at load.
  tidyr::expand_grid(
    timelag_raw = timelag_grid,
    dnbr_raw = dnbr_levels
  ) %>%
    mutate(
      ss_dst_timelag_nbr = (timelag_raw - ce_t) / sc_t,
      # dnbr_levels are %, stored as proportion
      dNBR_perc = (dnbr_raw / 100 - ce_n) / sc_n,
      si_z = si_z_ref
    )
}

# Fill any non-interaction covariates the model needs, held at
# scaled mean (0).
add_covar_means <- function(grid, resp) {
  need <- all.vars(m2_formulas[[resp]])
  need <- setdiff(
    need,
    c(
      as.character(m2_formulas[[resp]])[2], # response term
      "ss_dst_timelag_nbr",
      "dNBR_perc",
      "si_z",
      "HFI_ID",
      "survey_year"
    )
  )
  miss <- setdiff(need, names(grid))
  if (length(miss)) {
    grid[miss] <- 0
  }
  grid
}

# Shared crossing detector: ALL grid `x` at which series `y` CROSSES
# the horizontal reference `ref` -- strict SIGN CHANGES of (y - ref)
# between consecutive points -- returning the x just AFTER each
# crossing, in ascending order (empty if it never crosses). Used
# identically for (a) the per-replicate convergence years below and
# (b) the plotted drop-lines (cross_dat) and the report tables, so the
# reported numbers sit on the VISIBLE curve x baseline crossings.
# A curve that merely STARTS above/below `ref` without crossing yields
# no crossing -- so a declining response (e.g. FDiv, which begins
# ABOVE the baseline) is not spuriously reported as "recovered at
# timelag 0", and a high-severity curve that never returns yields NA.
# The 1st element is the recovery-to-baseline crossing; the 2nd (when
# present) is the crossing BACK across the baseline for a humped or
# U-shaped trajectory that overshoots the baseline and returns to it.
crossings <- function(x, y, ref) {
  d <- y - ref
  i <- which(d[-length(d)] * d[-1] < 0)
  if (length(i)) x[i + 1L] else numeric(0)
}

# n-th baseline crossing (NA if there are fewer than n crossings).
nth_crossing <- function(x, y, ref, n = 1L) {
  cr <- crossings(x, y, ref)
  if (length(cr) >= n) cr[n] else NA_real_
}

# Back-compat alias: the first crossing.
first_crossing <- function(x, y, ref) nth_crossing(x, y, ref, 1L)

# Convergence years: the first and (where it exists) SECOND timelag
# (per dNBR level) at which the predicted response CROSSES the
# baseline reference (see ref_baseline). Baseline = the model's
# dNBR = 0 prediction averaged ACROSS the timelag grid, at mean
# covariates and mean effort -- the zero-severity member of the curve
# family, collapsed to one number the SAME way the original
# "pre-harvest" line was built. conv_year is NA (= not recovered
# within the timelag window) when the curve never crosses; conv_year2
# is NA for monotone / single-crossing trajectories (e.g. FDiv) and
# holds the return-to-baseline year for humped / U-shaped ones.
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

# Baseline reference (matches the ORIGINAL "pre-harvest" line):
# predict the model along the dNBR = 0 edge across the full timelag
# grid, at mean covariates and mean effort (si_z = si_z_ref), then
# average over timelag. This is the zero-severity member of the same
# curve family, collapsed to one number the same way the curves are
# built -- i.e. averaged ACROSS timelags, not taken at timelag 0.
# NOTE: the timelag axis is meaningless for never-harvested sites, so
# this baseline embeds the poly(timelag) main effect by construction
# (that is what the original figures did). Range = timelag_grid; the
# original spanned the full observed range (~0-31 yr).
ref_baseline <- function(model, resp) {
  ce_t <- scale_attrs$ss_dst_timelag_nbr["center"]
  sc_t <- scale_attrs$ss_dst_timelag_nbr["scale"]
  ce_n <- scale_attrs$dNBR_perc["center"]
  sc_n <- scale_attrs$dNBR_perc["scale"]
  g0 <- tidyr::expand_grid(timelag_raw = timelag_grid, dnbr_raw = 0) %>%
    mutate(
      ss_dst_timelag_nbr = (timelag_raw - ce_t) / sc_t,
      dNBR_perc = (0 - ce_n) / sc_n, # dNBR = 0 (never-harvested edge)
      si_z = si_z_ref
    ) %>%
    add_covar_means(resp)
  mean(predict(model, newdata = g0, re.form = NA, type = "response"))
}

boot_ci <- function(resp, positive, n_boot = n_boot_ci) {
  d <- prep_data(resp, positive)
  grid <- make_grid(d) %>% add_covar_means(resp)

  draws <- purrr::map(seq_len(n_boot), function(b) {
    bd <- resample_blocks(d)
    m <- tryCatch(fit_m2(resp, bd), error = function(e) NULL)
    if (is.null(m)) {
      return(NULL)
    }
    # per-replicate baseline: dNBR = 0 curve averaged over timelag
    ref_mean <- ref_baseline(m, resp)
    p <- grid %>%
      mutate(pred = predict(m, newdata = ., re.form = NA, type = "response"))
    list(
      pred = p %>%
        select(timelag_raw, dnbr_raw, pred) %>%
        mutate(rep = b),
      conv = convergence_years(p, ref_mean) %>%
        mutate(rep = b, ref_mean = ref_mean)
    )
  }) %>%
    purrr::compact()

  pred_ci <- bind_rows(map(draws, "pred")) %>%
    group_by(timelag_raw, dnbr_raw) %>%
    summarise(
      pred_med = median(pred),
      lwr = quantile(pred, 0.025),
      upr = quantile(pred, 0.975),
      .groups = "drop"
    ) %>%
    mutate(response = resp)

  # ref_* = baseline (dNBR=0, timelag-averaged; summarised over reps)
  conv_ci <- bind_rows(map(draws, "conv")) %>%
    group_by(dnbr_raw) %>%
    summarise(
      conv_med = median(conv_year, na.rm = TRUE),
      conv_lwr = quantile(conv_year, 0.025, na.rm = TRUE),
      conv_upr = quantile(conv_year, 0.975, na.rm = TRUE),
      prop_no_recovery = mean(is.na(conv_year)),
      # second baseline crossing (humped / U-shaped trajectories only)
      conv2_med = median(conv_year2, na.rm = TRUE),
      conv2_lwr = quantile(conv_year2, 0.025, na.rm = TRUE),
      conv2_upr = quantile(conv_year2, 0.975, na.rm = TRUE),
      prop_second = mean(!is.na(conv_year2)),
      ref_med = median(ref_mean, na.rm = TRUE),
      ref_lwr = quantile(ref_mean, 0.025, na.rm = TRUE),
      ref_upr = quantile(ref_mean, 0.975, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(response = resp, n_valid = length(draws))

  list(pred_ci = pred_ci, conv_ci = conv_ci)
}

if (run_bootci) {
  boot_out <- responses %>%
    transmute(resp, positive) %>%
    pmap(function(resp, positive) boot_ci(resp, positive))
  names(boot_out) <- responses$resp

  pred_ci_all <- map_dfr(boot_out, "pred_ci")
  conv_ci_all <- map_dfr(boot_out, "conv_ci")

  # headline: convergence year with 95% CI per response x NBR level
  print(conv_ci_all)
  save(
    pred_ci_all,
    conv_ci_all,
    file = paste0("3_output/validation/boot_ci_m2_", Sys.Date(), ".rData")
  )
} else {
  # Load previously saved bootstrap CIs so Sections 6-7 can run
  # standalone without refitting the (expensive) bootstrap.
  if (!file.exists(boot_ci_file)) {
    stop(
      "run_bootci = FALSE but boot_ci_file not found: ",
      boot_ci_file
    )
  }
  load(boot_ci_file) # restores pred_ci_all, conv_ci_all
  cat("  run_bootci = FALSE -> loaded CIs from", boot_ci_file, "\n")
}
section_msg(5, "Cluster-bootstrap CIs (Part B)", "DONE")

# 6. Bootstrap recovery figures --------------------------------------
section_msg(6, "Bootstrap recovery figures", "START")
# One PNG per response. Each shows, per NBR level: the median
# recovery curve (geom_line) with its 95% bootstrap band
# (geom_ribbon), the pre-harvest baseline (dNBR=0 curve averaged
# over timelag; dashed line + grey band, constant across NBR level),
# and a dotted vertical drop-line, dropped from where the PLOTTED
# median curve first meets the PLOTTED baseline down to the x-axis
# (curve-based crossing -- so the line sits on the visible
# intersection; the reported CI still comes from conv_* in
# conv_ci_all). Legend keys show the coloured line only (no marker).
# Style follows 5_GLMMs.Rmd.
fig_dir <- "3_output/figures/validation"
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# Sequential blue palette, low -> high dNBR bin (one per dnbr_levels).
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
  panel.border = element_rect(color = "black", fill = NA, linewidth = .2),
  axis.title.y = element_text(margin = margin(r = 10)),
  axis.title.x = element_text(margin = margin(t = 10)),
  panel.grid.major = element_blank(),
  panel.grid.minor = element_blank(),
  legend.position = "right"
)

plot_recovery <- function(resp) {
  pdat <- pred_ci_all %>% filter(response == resp)
  cdat <- conv_ci_all %>% filter(response == resp)
  if (!nrow(pdat)) {
    return(NULL)
  }
  # reference is constant across NBR level within a response
  ref <- cdat %>%
    distinct(ref_med, ref_lwr, ref_upr) %>%
    slice(1)

  # Curve-based crossing for the PLOTTED marker: the timelag at which
  # the median curve (pred_med) actually INTERSECTS the median
  # baseline (ref_med), per NBR level, so the drop-line sits on the
  # visible curve x baseline crossing. We detect a strict SIGN CHANGE
  # of (curve - baseline) between consecutive grid points, which finds
  # the true crossing regardless of direction: a recovering curve
  # rising THROUGH the baseline, or a negative/declining response
  # (e.g. FDiv) dropping THROUGH it. Using the sign change (not
  # pred_med >= ref_med) avoids a spurious marker at timelag 0 when the
  # curve merely STARTS above/below the baseline without crossing
  # there. Display-only: the reported convergence CI (conv_med /
  # conv_lwr / conv_upr in conv_ci_all) still comes from the
  # per-replicate crossings and is unchanged.
  cross_dat <- pdat %>%
    group_by(dnbr_raw) %>%
    arrange(timelag_raw, .by_group = TRUE) %>%
    summarise(
      conv_curve = first_crossing(timelag_raw, pred_med, ref$ref_med),
      .groups = "drop"
    ) %>%
    filter(!is.na(conv_curve)) %>%
    mutate(ref_med = ref$ref_med)

  p <- ggplot(
    pdat,
    aes(
      timelag_raw,
      pred_med,
      colour = factor(dnbr_raw),
      fill = factor(dnbr_raw)
    )
  )
  # pre-harvest baseline band (only if interval is finite)
  if (is.finite(ref$ref_lwr) && is.finite(ref$ref_upr)) {
    p <- p +
      annotate(
        "rect",
        xmin = -Inf,
        xmax = Inf,
        ymin = ref$ref_lwr,
        ymax = ref$ref_upr,
        fill = "grey70",
        alpha = 0.30
      )
  }
  p <- p +
    geom_hline(
      yintercept = ref$ref_med,
      linetype = "dashed",
      colour = "grey30"
    ) +
    geom_ribbon(aes(ymin = lwr, ymax = upr), colour = NA, alpha = 0.20) +
    geom_line(linewidth = 0.7) +
    # curve-based crossing marker: a vertical drop-line from the
    # visible curve x baseline intersection down to the x-axis
    # (yend = -Inf draws to the panel's bottom edge without expanding
    # the y-scale). Kept OUT of the legend so partial coverage across
    # panels can't create mismatched keys.
    geom_segment(
      data = cross_dat,
      aes(
        x = conv_curve,
        xend = conv_curve,
        y = ref_med,
        yend = -Inf,
        colour = factor(dnbr_raw)
      ),
      inherit.aes = FALSE,
      linewidth = 0.6,
      linetype = "dotted",
      show.legend = FALSE
    ) +
    scale_colour_manual(
      values = nbr_pal,
      name = expression(R * Delta * "NBR bin (%)"),
      limits = as.character(dnbr_levels),
      labels = dnbr_labels,
      drop = FALSE
    ) +
    scale_fill_manual(
      values = nbr_pal,
      guide = "none",
      limits = as.character(dnbr_levels),
      drop = FALSE
    ) +
    coord_cartesian(xlim = c(0, 25)) +
    labs(
      x = "Time since harvest (yr)",
      y = if (resp %in% names(y_labels)) {
        y_labels[[resp]]
      } else {
        resp
      }
    ) +
    theme_val
  p
}

recovery_figs <- setNames(
  lapply(responses$resp, plot_recovery),
  responses$resp
)
for (resp in names(recovery_figs)) {
  g <- recovery_figs[[resp]]
  if (is.null(g)) {
    next
  }
  fname <- paste0("recovery_", resp, "_m2_", Sys.Date(), ".png")
  ggsave(
    filename = file.path(fig_dir, fname),
    plot = g,
    width = 7,
    height = 4,
    dpi = 300
  )
}
n_written <- sum(!vapply(recovery_figs, is.null, logical(1)))
cat("  wrote", n_written, "figure(s) to", fig_dir, "\n")
section_msg(6, "Bootstrap recovery figures", "DONE")

# 7. Multipanel recovery figures (optional) --------------------------
section_msg(7, "Multipanel recovery figures (optional)", "START")
# Combine the per-response recovery panels (Section 6) into two
# composite figures that SHARE A SINGLE LEGEND:
#   - taxonomic  : richness + Shannon diversity
#   - functional : FRic + FEve + FDiv + FDis
# Requires the `patchwork` package. Toggle with `run_multipanel`.
if (run_multipanel && requireNamespace("patchwork", quietly = TRUE)) {
  library(patchwork)

  panel_groups <- list(
    taxonomic = c("richness", "shan"),
    functional = c("FRic", "FEve", "FDiv", "FDis")
  )

  # Assemble one group into a shared-legend multipanel. Drop any
  # NULL panels (responses with no bootstrap output), collect the
  # (identical) NBR legends into a single legend, and tag panels
  # a, b, c, ... Captions are NOT baked into the PNG; they live in the
  # manuscript markdown (Section 9, via fig_link).
  build_multipanel <- function(resps, ncol = 2) {
    figs <- recovery_figs[resps]
    figs <- figs[!vapply(figs, is.null, logical(1))]
    if (!length(figs)) {
      return(NULL)
    }
    patchwork::wrap_plots(figs, ncol = ncol) +
      patchwork::plot_layout(guides = "collect") +
      patchwork::plot_annotation(tag_levels = "a") &
      theme(legend.position = "right")
  }

  multipanel_figs <- lapply(panel_groups, build_multipanel)

  # width x height (in) per group: functional has more panels.
  panel_dims <- list(
    taxonomic = c(width = 10, height = 4),
    functional = c(width = 10, height = 8)
  )
  for (grp in names(multipanel_figs)) {
    g <- multipanel_figs[[grp]]
    if (is.null(g)) {
      next
    }
    fname <- paste0(
      "recovery_",
      grp,
      "_multipanel_m2_",
      Sys.Date(),
      ".png"
    )
    ggsave(
      filename = file.path(fig_dir, fname),
      plot = g,
      width = panel_dims[[grp]]["width"],
      height = panel_dims[[grp]]["height"],
      dpi = 300
    )
    cat("  wrote", fname, "\n")
  }
} else if (run_multipanel) {
  cat("  patchwork not installed -> multipanel figures skipped\n")
} else {
  cat("  run_multipanel = FALSE -> multipanel figures skipped\n")
}
section_msg(7, "Multipanel recovery figures (optional)", "DONE")

# 8. Selection stability (Part C) ------------------------------------
section_msg(8, "Selection stability (Part C)", "START")
# Global model per response, effort as si_z covariate (consistent
# with the m2 confirmatory models). Forced interaction matches the
# manuscript dredge. NOTE: the original manuscript dredge was
# OFFSET-based; to reproduce that exactly, swap `si_z` for
# `offset(log(sampling_intensity))` below.
global_formula <- function(resp) {
  as.formula(paste(
    resp,
    "~ poly(ss_dst_timelag_nbr, 2, raw = TRUE) *",
    "poly(dNBR_perc, 2, raw = TRUE) +",
    "dist_to_edge + Coniferous + Exposed_Barren_land +",
    "Herbs + Mixedwood + Shrubs + Water +",
    "canopy_standard_deviation + lat + si_z +",
    "(1 | HFI_ID/survey_year)"
  ))
}

candidate_vars <- c(
  "dist_to_edge",
  "Coniferous",
  "Exposed_Barren_land",
  "Herbs",
  "Mixedwood",
  "Shrubs",
  "Water",
  "canopy_standard_deviation",
  "lat",
  "si_z"
)

# Per replicate: refit global model, dredge (interaction forced),
# take lowest-AICc model, record which candidate covariates it
# retained. Inclusion frequency = share of replicates retaining each
# covariate. Honest, unconditional selection-stability estimate.
stability_boot <- function(resp, positive, n_boot = n_boot_stab) {
  d <- prep_data(resp, positive)
  fam <- responses %>%
    filter(resp == !!resp) %>%
    pull(family) %>%
    {
      eval(parse(text = .))
    }
  fform <- global_formula(resp)

  inc <- purrr::map_dfr(seq_len(n_boot), function(b) {
    bd <- resample_blocks(d)
    gm <- tryCatch(
      lme4::glmer(
        fform,
        data = bd,
        family = fam,
        na.action = na.fail,
        control = glmerControl(
          optimizer = "bobyqa",
          optCtrl = list(maxfun = 1e9)
        )
      ),
      error = function(e) NULL
    )
    if (is.null(gm)) {
      return(tibble())
    }
    dr <- tryCatch(
      MuMIn::dredge(
        gm,
        fixed = paste0(
          "poly(ss_dst_timelag_nbr, 2, raw = TRUE):",
          "poly(dNBR_perc, 2, raw = TRUE)"
        ),
        rank = "AICc"
      ),
      error = function(e) NULL
    )
    if (is.null(dr)) {
      return(tibble())
    }
    top <- as.data.frame(dr)[1, , drop = FALSE]
    tibble(
      var = candidate_vars,
      retained = candidate_vars %in%
        names(top)[!is.na(unlist(top[1, ]))],
      rep = b
    )
  })

  inc %>%
    group_by(var) %>%
    summarise(
      inclusion_freq = mean(retained),
      n_reps = n_distinct(rep),
      .groups = "drop"
    ) %>%
    arrange(desc(inclusion_freq)) %>%
    mutate(response = resp)
}

if (run_stability) {
  stability_all <- responses %>%
    transmute(resp, positive) %>%
    pmap_dfr(function(resp, positive) {
      stability_boot(resp, positive)
    })

  print(stability_all)
  save(
    stability_all,
    file = paste0(
      "3_output/validation/stability_m2_",
      Sys.Date(),
      ".rData"
    )
  )
} else {
  cat("  run_stability = FALSE -> Part C skipped\n")
}

# Cheaper alternative you already have: Akaike-weight variable
# importance on the full dredge set (sw()), reusing saved dredge
# objects from 5_GLMMs.Rmd:
#   load("2_pipeline/store/models/richness_dredge_<date>.rData")
#   as.data.frame(MuMIn::sw(richness_dredge))
section_msg(8, "Selection stability (Part C)", "DONE")

# 9. Manuscript results (markdown) ----------------------------------
section_msg(9, "Manuscript results (markdown)", "START")
# Splices the validation results (Part A grouped CV, Part B bootstrap
# convergence years, Part C selection stability) into manuscript-ready
# markdown prose, with links to the recovery figures, and writes one
# .md file to 3_output/validation/. Reads the IN-MEMORY objects from
# the sections above (cv_results, conv_ci_all, stability_all), each
# guarded by exists() so a partial run degrades gracefully. Style
# follows the report sections in 8_/9_*ordination.R.
if (run_report) {
  d_tag <- Sys.Date()
  fdir <- if (exists("fig_dir")) fig_dir else "3_output/figures/validation"

  ## helpers ----
  # GitHub-markdown table; integer-valued numeric columns print without
  # decimals, fractional ones at `digits` places.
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
      paste0("| ", paste(rep("---", length(cols)), collapse = " | "), " |"),
      vapply(
        seq_len(nrow(body)),
        function(i) paste0("| ", paste(body[i, ], collapse = " | "), " |"),
        character(1)
      )
    )
  }
  # Embed a figure and ALWAYS print a visible, sequentially numbered
  # caption beneath it ("**Figure N.** ..."). The caption is part of
  # the manuscript text, so it is written whether or not the PNG
  # exists; a missing PNG is replaced by a placeholder line but the
  # numbered caption still appears. fig_num advances on every call so
  # numbering is stable regardless of which images were generated.
  fig_num <- 0L
  fig_link <- function(fname, cap) {
    fig_num <<- fig_num + 1L
    p <- file.path(fdir, paste0(fname, "_", d_tag, ".png"))
    img <- if (file.exists(p)) {
      sprintf("![Figure %d. %s](%s)", fig_num, cap, p)
    } else {
      sprintf("_(figure not written: %s)_", p)
    }
    c(
      img,
      "",
      sprintf("**Figure %d.** %s", fig_num, cap)
    )
  }
  join_and <- function(x) {
    x <- x[nzchar(x)]
    if (length(x) == 0) {
      ""
    } else if (length(x) == 1) {
      x
    } else if (length(x) == 2) {
      paste(x, collapse = " and ")
    } else {
      paste0(paste(x[-length(x)], collapse = ", "), ", and ", x[length(x)])
    }
  }
  resp_lab <- function(r) {
    ifelse(r %in% names(y_labels), unname(y_labels[r]), r)
  }

  rep_md <- c(
    "# Songbird diversity model validation -- results",
    sprintf(
      "_Auto-generated %s by 6_validation.R (the _m2 models; effort as a covariate). Numbers are spliced from the section outputs; verify against the console diagnostics before submission._",
      d_tag
    )
  )
  add <- function(...) rep_md <<- c(rep_md, "", ...)

  ## 1. Out-of-sample predictive skill (grouped CV) ----
  if (exists("cv_results") && nrow(cv_results) > 0) {
    cv <- cv_results
    best <- cv$response[which.max(cv$r2_oos)]
    worst <- cv$response[which.min(cv$r2_oos)]
    near0 <- cv$response[cv$r2_oos < 0.05]
    cv_tab <- data.frame(
      Response = resp_lab(cv$response),
      n = cv$n,
      Spearman = cv$spearman,
      RMSE = cv$rmse,
      R2_oos = cv$r2_oos,
      stringsAsFactors = FALSE
    )
    add(
      "## Out-of-sample predictive skill (leave-harvest-out CV)",
      sprintf(
        paste0(
          "Out-of-sample skill was assessed by grouped cross-validation ",
          "(k = %d folds, each a set of whole harvest blocks; marginal ",
          "fixed-effects predictions, so a held-out block contributes no ",
          "random effect). Out-of-sample R^2 ranged from %.3f (%s) to ",
          "%.3f (%s), and Spearman rank correlations between observed and ",
          "predicted values from %.2f to %.2f.%s"
        ),
        k_folds,
        min(cv$r2_oos, na.rm = TRUE),
        resp_lab(worst),
        max(cv$r2_oos, na.rm = TRUE),
        resp_lab(best),
        min(cv$spearman, na.rm = TRUE),
        max(cv$spearman, na.rm = TRUE),
        if (length(near0)) {
          sprintf(
            " Near-zero out-of-sample R^2 for %s indicates these metrics are better framed as explanatory than predictive.",
            join_and(resp_lab(near0))
          )
        } else {
          ""
        }
      ),
      "",
      "**Table.** Grouped cross-validation performance by response.",
      "",
      md_tab(cv_tab, digits = 3)
    )
  }

  ## 2. Recovery to the pre-harvest baseline (bootstrap) ----
  if (exists("conv_ci_all") && nrow(conv_ci_all) > 0) {
    cc <- conv_ci_all
    cc$bin <- dnbr_labels[match(cc$dnbr_raw, dnbr_levels)]
    cc$resp_lab <- factor(resp_lab(cc$response), levels = unname(y_labels))
    # Convergence years for the TABLE are read off the PLOTTED median
    # curves (pred_med vs the median baseline ref_med) with the SAME
    # crossing rule as the figure drop-lines (first_crossing), so the
    # table and the recovery figures agree by construction. "NR" = the
    # median curve does not cross the baseline within the timelag
    # window (e.g. high-severity richness that never returns, or a
    # curve that stays on one side of the baseline). This deliberately
    # supersedes conv_med (the median of per-replicate threshold
    # crossings), which could report a finite year -- or a spurious 0
    # for curves that START above the baseline, like FDiv -- even when
    # the plotted median curve never crosses. conv_med / conv_lwr /
    # conv_upr remain in conv_ci_all for the per-replicate CIs.
    if (exists("pred_ci_all") && nrow(pred_ci_all) > 0) {
      conv_curve_tab <- pred_ci_all %>%
        dplyr::left_join(
          conv_ci_all %>% dplyr::distinct(response, ref_med),
          by = "response"
        ) %>%
        dplyr::group_by(response, dnbr_raw) %>%
        dplyr::arrange(timelag_raw, .by_group = TRUE) %>%
        dplyr::summarise(
          conv_curve = nth_crossing(timelag_raw, pred_med, ref_med[1], 1L),
          conv_curve2 = nth_crossing(timelag_raw, pred_med, ref_med[1], 2L),
          .groups = "drop"
        )
      cc <- cc %>%
        dplyr::left_join(conv_curve_tab, by = c("response", "dnbr_raw"))
    } else {
      cc$conv_curve <- cc$conv_med
      cc$conv_curve2 <- if ("conv2_med" %in% names(cc)) {
        cc$conv2_med
      } else {
        NA_real_
      }
    }
    # Cell = curve-based point estimate with the 95% percentile
    # interval from the per-replicate bootstrap crossing distribution
    # (conv_lwr/conv_upr, the 2.5/97.5 quantiles), e.g. "8.5 (6.0-12.5)".
    # "NR" when the median curve never crosses (point is NA); the CI is
    # dropped only if both bounds are non-finite (all replicates NR).
    fmt_conv <- function(pt, lwr, upr) {
      if (is.na(pt)) {
        return("NR")
      }
      if (is.finite(lwr) && is.finite(upr)) {
        sprintf("%.1f (%.1f–%.1f)", pt, lwr, upr)
      } else {
        sprintf("%.1f", pt)
      }
    }
    cc$conv_cell <- mapply(
      fmt_conv,
      cc$conv_curve,
      cc$conv_lwr,
      cc$conv_upr
    )
    # wide: response (rows) x dNBR bin (cols), cell = median conv year
    conv_wide <- cc %>%
      dplyr::select(resp_lab, bin, conv_cell) %>%
      tidyr::pivot_wider(names_from = bin, values_from = conv_cell) %>%
      dplyr::arrange(resp_lab)
    bin_cols <- intersect(dnbr_labels, names(conv_wide))
    conv_wide <- conv_wide[, c("resp_lab", bin_cols), drop = FALSE]
    names(conv_wide)[1] <- "Response"

    # --- SECOND baseline crossing (humped / U-shaped trajectories) ---
    # Same point-estimate + percentile-interval convention as the first
    # table, but for the return-to-baseline crossing (conv_curve2 off
    # the median curve; conv2_lwr/conv2_upr from the per-replicate
    # distribution, present only after a bootstrap re-run with the
    # updated convergence_years). A dash marks bins whose median curve
    # crosses the baseline at most once (monotone / single-crossing,
    # e.g. the declining FDiv trajectories). The table lists only the
    # responses that have a second crossing in at least one bin.
    dash <- "—"
    has_ci2 <- all(c("conv2_lwr", "conv2_upr") %in% names(cc))
    fmt_conv2 <- function(pt, lwr, upr) {
      if (is.na(pt)) {
        return(dash)
      }
      if (is.finite(lwr) && is.finite(upr)) {
        sprintf("%.1f (%.1f–%.1f)", pt, lwr, upr)
      } else {
        sprintf("%.1f", pt)
      }
    }
    cc$conv2_cell <- if (has_ci2) {
      mapply(fmt_conv2, cc$conv_curve2, cc$conv2_lwr, cc$conv2_upr)
    } else {
      vapply(cc$conv_curve2, function(pt) fmt_conv2(pt, NA, NA), character(1))
    }
    resp_with_2nd <- cc %>%
      dplyr::group_by(resp_lab) %>%
      dplyr::summarise(any2 = any(!is.na(conv_curve2)), .groups = "drop") %>%
      dplyr::filter(any2) %>%
      dplyr::pull(resp_lab)
    if (length(resp_with_2nd)) {
      conv2_wide <- cc %>%
        dplyr::filter(resp_lab %in% resp_with_2nd) %>%
        dplyr::select(resp_lab, bin, conv2_cell) %>%
        tidyr::pivot_wider(names_from = bin, values_from = conv2_cell) %>%
        dplyr::arrange(resp_lab)
      bin_cols2 <- intersect(dnbr_labels, names(conv2_wide))
      conv2_wide <- conv2_wide[, c("resp_lab", bin_cols2), drop = FALSE]
      names(conv2_wide)[1] <- "Response"
      second_tbl_md <- c(
        "",
        "## Second crossing of the pre-harvest baseline (humped / U-shaped trajectories)",
        sprintf(
          paste0(
            "Some trajectories cross the baseline TWICE: they recover to ",
            "the pre-harvest baseline (first crossing, table above), over- ",
            "or undershoot it, then cross back a second time as they decline ",
            "from a mid-succession peak. The table below reports that SECOND ",
            "crossing (years since harvest, same point-estimate and 95%% ",
            "percentile-interval convention) for the responses where it ",
            "occurs (%s). A dash (%s) marks a bin whose median curve crosses ",
            "the baseline at most once -- monotone or single-crossing ",
            "trajectories such as the declining functional-divergence curves ",
            "-- and monotone responses are omitted entirely.%s"
          ),
          join_and(as.character(resp_with_2nd)),
          dash,
          if (!has_ci2) {
            paste0(
              " Second-crossing confidence intervals require re-running the ",
              "bootstrap (Section 5, run_bootci = TRUE) with the updated ",
              "convergence_years; until then only the point estimate is shown."
            )
          } else {
            ""
          }
        ),
        "",
        sprintf(
          "**Table.** Second baseline crossing (years since harvest) by response and dNBR bin; %s = no second crossing within the %g-yr window.",
          dash,
          max(timelag_grid)
        ),
        "",
        md_tab(conv2_wide)
      )
    } else {
      second_tbl_md <- character(0)
    }

    # response x bin cells that fail to recover in most replicates
    norec <- cc %>%
      dplyr::filter(prop_no_recovery > 0.5) %>%
      dplyr::mutate(
        txt = sprintf(
          "%s at %s%% dNBR (no recovery in %.0f%% of replicates)",
          resp_lab,
          bin,
          100 * prop_no_recovery
        )
      ) %>%
      dplyr::pull(txt)
    nvalid <- if ("n_valid" %in% names(cc)) {
      sprintf(
        " Estimates use %d-%d valid bootstrap replicates per response.",
        min(cc$n_valid),
        max(cc$n_valid)
      )
    } else {
      ""
    }

    add(
      "## Compositional recovery to the pre-harvest baseline",
      sprintf(
        paste0(
          "Cluster-bootstrap recovery curves (%d replicates, resampling ",
          "whole harvest blocks with replacement) estimated the time ",
          "since harvest at which each diversity metric returns to its ",
          "modelled pre-harvest baseline (the dNBR = 0 curve averaged over ",
          "the successional gradient, at mean effort and covariates). ",
          "Median convergence years by response and dNBR severity bin are ",
          "below, read off the median recovery curves so they match ",
          "the figures (NR = the median curve does not cross the ",
          "baseline within the %g-yr window).%s%s These confidence ",
          "intervals are ",
          "CONDITIONAL on the selected _m2 model structure (Part C ",
          "quantifies unconditional selection stability), and because the ",
          "_m2 models treat survey effort as a covariate, the Methods ",
          "should describe effort as a covariate rather than an offset."
        ),
        n_boot_ci,
        max(timelag_grid),
        if (length(norec)) {
          sprintf(
            " High-severity communities frequently failed to recover: %s.",
            join_and(norec)
          )
        } else {
          ""
        },
        nvalid
      ),
      "",
      "**Table.** Convergence year (years since harvest) by response and dNBR bin, as point estimate (crossing of the median recovery curve) with the 95% bootstrap percentile interval in parentheses, e.g. 8.5 (6.0-12.5). NR = the median curve does not cross the baseline within the window; non-recovery proportions are in conv_ci_all / the saved boot_ci_m2 object.",
      "",
      md_tab(conv_wide),
      second_tbl_md,
      "",
      fig_link(
        "recovery_taxonomic_multipanel_m2",
        "Recovery curves for taxonomic diversity (richness, Shannon) with 95% bootstrap bands and pre-harvest baseline."
      ),
      "",
      fig_link(
        "recovery_functional_multipanel_m2",
        "Recovery curves for functional diversity (FRic, FEve, FDiv, FDis) with 95% bootstrap bands and pre-harvest baseline."
      ),
      "",
      sprintf(
        "Per-response recovery panels (one PNG each) are in `%s/recovery_<response>_m2_%s.png`.",
        fdir,
        d_tag
      )
    )
  }

  ## 3. Predictor selection stability (Part C) ----
  if (exists("stability_all") && nrow(stability_all) > 0) {
    st <- stability_all
    # mean inclusion frequency per predictor across responses
    st_summ <- st %>%
      dplyr::group_by(var) %>%
      dplyr::summarise(mean_incl = mean(inclusion_freq), .groups = "drop") %>%
      dplyr::arrange(dplyr::desc(mean_incl))
    robust <- st_summ$var[st_summ$mean_incl >= 0.9]
    unstable <- st_summ$var[st_summ$mean_incl < 0.5]
    st_wide <- st %>%
      dplyr::mutate(resp_lab = resp_lab(response)) %>%
      dplyr::select(var, resp_lab, inclusion_freq) %>%
      tidyr::pivot_wider(names_from = resp_lab, values_from = inclusion_freq)
    names(st_wide)[1] <- "Predictor"
    add(
      "## Predictor selection stability (dredge-inside-bootstrap)",
      sprintf(
        paste0(
          "Re-running all-subsets selection inside %d block-bootstrap ",
          "replicates gives the share of replicates retaining each ",
          "candidate predictor (inclusion frequency). Predictors retained ",
          "in >=90%% of replicates (%s) are robust; those retained in ",
          "<50%% (%s) are unstable and should not be over-interpreted."
        ),
        n_boot_stab,
        if (length(robust)) join_and(robust) else "none",
        if (length(unstable)) join_and(unstable) else "none"
      ),
      "",
      "**Table.** Predictor inclusion frequency by response.",
      "",
      md_tab(st_wide, digits = 2)
    )
  }

  ## write ----
  out_dir <- file.path("3_output", "validation")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  rep_file <- file.path(
    out_dir,
    paste0("manuscript_results_validation_", d_tag, ".md")
  )
  writeLines(rep_md, rep_file)
  cat("  wrote manuscript results to", rep_file, "\n")
} else {
  cat("  run_report = FALSE -> Section 9 skipped\n")
}
section_msg(9, "Manuscript results (markdown)", "DONE")

# 10. Session info ---------------------------------------------------
section_msg(10, "Session info", "START")
sessionInfo()
section_msg(10, "Session info", "DONE")

# ====================================================================
# REPORTING CHECKLIST (maps outputs to the audit)
#   - Part A cv_results    -> pre-empts "predictive framing without
#     out-of-sample validation". Near-zero r2_oos for a response ->
#     reframe it as explanatory.
#   - Part B conv_ci_all   -> 95% CIs on the "recovered within 25
#     years" claims; prop_no_recovery quantifies how often a metric
#     fails to converge. STATE that these CIs are conditional on the
#     selected _m2 structure.
#   - Part B figures       -> 3_output/figures/validation/
#     recovery_<resp>_m2_<date>.png: median recovery curve + 95%
#     bootstrap band per NBR level, pre-harvest baseline (dNBR=0
#     curve averaged over timelag; dashed line/grey band),
#     convergence-year point. Candidate supplementary figures.
#   - Part C stability_all -> pre-empts "all-subsets dredge is
#     unstable"; report inclusion freqs; predictors near 100% are
#     robust, mid-range ones are not.
#   - Report block-bootstrap / dredge convergence-failure rate
#     (n_valid, n_reps).
#   - Because _m2 treats effort as a covariate, update the Methods to
#     describe effort as a covariate (not an offset) to match the
#     models validated here.
# ====================================================================
