# ---
# title: Model validation for grouped CV, bootstrap CIs, and
#   selection stability
# author: Brendan Casey
# created: 2023-07-01
# inputs:
#   - 0_data/manual/for_models/
#     bd_cov_processed_scaled_filtered_2023-04-19.rData
#   - in-memory model objects and bootstrap outputs reused by later
#     sections when available
# outputs:
#   - 3_output/validation/cv_results_m2_<date>.rData
#   - 3_output/validation/boot_ci_m2_<date>.rData
#   - 3_output/validation/stability_m2_<date>.rData
#   - 3_output/validation/manuscript_results_validation_<date>.md
#   - 3_output/figures/validation/recovery_*_m2_<date>.png
# notes:
#   - Companion validation script for the published _m2 models.
# ---

# Helper: section banner ----
# Print section start and end timestamps.
n_sections <- 8L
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
section_msg(1, "Setup", "START")

## 1.1 Load packages ----
# Load packages used for wrangling, modelling, and plotting.
library(dplyr) # data manipulation
library(tidyr) # rectangular data tools
library(purrr) # iteration helpers
library(tibble) # tidy table tools
library(lme4) # mixed-effects models
library(MuMIn) # model selection utilities
library(ggplot2) # figures and themes

## 1.2 Import data ----
# Load the modelling data and apply the count filter.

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
section_msg(1, "Setup", "DONE")

# 2. Parameters and preprocessing ----
section_msg(2, "Parameters & preprocessing", "START")

## VERIFY 2/3: key columns
group_var <- "HFI_ID" # blocking unit for CV / bootstrap
year_var <- "survey_year"
effort_var <- "sampling_intensity"
ref_flag <- "harvest" # unharvested reference indicator
ref_level <- "n" # value of `ref_flag` = reference

## Standardise effort once for reuse in all models.
data <- data %>%
  mutate(si_z = as.numeric(scale(.data[[effort_var]])))

## Store scale attributes, then coerce matrix-columns to numeric.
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
run_multipanel <- TRUE # Section 7: composite shared-legend figures
## Fallback bootstrap file when run_bootci = FALSE.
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
timelag_grid <- seq(0, 25, by = 0.5) # yr since harvest, curves
# Severity bins match 8_community_ordination.R.
dnbr_levels <- c(10, 30, 50, 70, 90) # dNBR midpoints (%), one curve
dnbr_labels <- c("0-20", "20-40", "40-60", "60-80", "80-100")
si_z_ref <- 0 # effort at full-data mean for curves (si_z = 0)
section_msg(2, "Parameters & preprocessing", "DONE")

# 3. Response registry and fitting helpers ----
section_msg(3, "Response registry & fitting helpers", "START")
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

# Filter rows and enforce Gamma positivity.
prep_data <- function(resp, positive) {
  d <- data %>%
    dplyr::filter(!is.na(.data[[resp]]), !is.na(area))
  if (positive) {
    d <- d %>% dplyr::filter(.data[[resp]] > 0)
  }
  d
}
section_msg(3, "Response registry & fitting helpers", "DONE")

# 4. Grouped cross-validation (Part A) ----
section_msg(4, "Grouped cross-validation (Part A)", "START")
# Cross-validate by harvest block using marginal predictions.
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
        pred = predict(
          m,
          newdata = test,
          re.form = NA,
          type = "response"
        ),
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
      # Out-of-sample R2.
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
    file = paste0(
      "3_output/validation/cv_results_m2_",
      Sys.Date(),
      ".rData"
    )
  )
} else {
  cat("  run_cv = FALSE -> Part A skipped\n")
}
# Interpret out-of-sample R2 against the in-sample benchmarks.
section_msg(4, "Grouped cross-validation (Part A)", "DONE")

# 5. Cluster-bootstrap CIs (Part B) ----
section_msg(5, "Cluster-bootstrap CIs (Part B)", "START")
# Resample whole harvest blocks and relabel duplicated draws.
resample_blocks <- function(d) {
  blocks <- unique(d[[group_var]])
  drawn <- sample(blocks, length(blocks), replace = TRUE)
  purrr::imap_dfr(drawn, function(b, i) {
    d %>%
      filter(.data[[group_var]] == b) %>%
      mutate(!!group_var := paste0(b, "_bs", i))
  })
}

# Build the prediction grid at mean effort.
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
      # Convert dNBR bin midpoints from percent to proportion.
      dNBR_perc = (dnbr_raw / 100 - ce_n) / sc_n,
      si_z = si_z_ref
    )
}

# Fill other model covariates at their scaled mean.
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

# Back-compatible alias for the first crossing.
first_crossing <- function(x, y, ref) nth_crossing(x, y, ref, 1L)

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

# Compute the dNBR = 0 baseline across the timelag grid.
ref_baseline <- function(model, resp) {
  ce_t <- scale_attrs$ss_dst_timelag_nbr["center"]
  sc_t <- scale_attrs$ss_dst_timelag_nbr["scale"]
  ce_n <- scale_attrs$dNBR_perc["center"]
  sc_n <- scale_attrs$dNBR_perc["scale"]
  g0 <- tidyr::expand_grid(
    timelag_raw = timelag_grid,
    dnbr_raw = 0
  ) %>%
    mutate(
      ss_dst_timelag_nbr = (timelag_raw - ce_t) / sc_t,
      dNBR_perc = (0 - ce_n) / sc_n, # dNBR = 0 reference edge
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
    # Compute the replicate-specific baseline.
    ref_mean <- ref_baseline(m, resp)
    p <- grid %>%
      mutate(
        pred = predict(
          m,
          newdata = .,
          re.form = NA,
          type = "response"
        )
      )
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

  # Summarise baseline and convergence across replicates.
  conv_ci <- bind_rows(map(draws, "conv")) %>%
    group_by(dnbr_raw) %>%
    summarise(
      conv_med = median(conv_year, na.rm = TRUE),
      conv_lwr = quantile(conv_year, 0.025, na.rm = TRUE),
      conv_upr = quantile(conv_year, 0.975, na.rm = TRUE),
      prop_no_recovery = mean(is.na(conv_year)),
      # Second crossing for humped or U-shaped trajectories.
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

  # Print convergence summaries by response and dNBR level.
  print(conv_ci_all)
  save(
    pred_ci_all,
    conv_ci_all,
    file = paste0(
      "3_output/validation/boot_ci_m2_",
      Sys.Date(),
      ".rData"
    )
  )
} else {
  # Load saved bootstrap outputs for downstream sections.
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

# 6. Bootstrap recovery figures ----
section_msg(6, "Bootstrap recovery figures", "START")
# Write one recovery plot per response.
fig_dir <- "3_output/figures/validation"
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# Sequential palette for dNBR bins.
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
    color = "black",
    fill = NA,
    linewidth = .2
  ),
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
  # The baseline is constant within each response.
  ref <- cdat %>%
    distinct(ref_med, ref_lwr, ref_upr) %>%
    slice(1)

  # Find the plotted crossing of each median curve and baseline.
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
  # Add the baseline interval band when finite.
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
    geom_ribbon(
      aes(ymin = lwr, ymax = upr),
      colour = NA,
      alpha = 0.20
    ) +
    geom_line(linewidth = 0.7) +
    # Draw vertical markers at the visible curve crossings.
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

# 7. Multipanel recovery figures (optional) ----
section_msg(7, "Multipanel recovery figures (optional)", "START")
# Combine per-response recovery plots into shared-legend panels.
if (run_multipanel && requireNamespace("patchwork", quietly = TRUE)) {
  library(patchwork)

  panel_groups <- list(
    taxonomic = c("richness", "shan"),
    functional = c("FRic", "FEve", "FDiv", "FDis")
  )

  # Assemble one shared-legend multipanel per response group.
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

  # Set output dimensions for each multipanel figure.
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

# 8. Session info ----
section_msg(8, "Session info", "START")
sessionInfo()
section_msg(8, "Session info", "DONE")

# End of script ----
