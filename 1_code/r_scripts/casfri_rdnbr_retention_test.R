# ---
# title: Does RdNBR decrease with retention across CAS-FRI classes?
# author: Brendan Casey
# created: 2026-10-16
# inputs:
#   - 1_code/r_scripts/utils/casfri_rdnbr_blocks.R
#   - 0_data/manual/for_models/
#       bd_cov_processed_scaled_filtered_2023-04-19.rData
#   - 0_data/manual/spatial/ss_xy_harvest_df_2023-03-16.rData
#   - 0_data/manual/spatial/bird/ss_xy.rData
#   - 0_data/external/natural_regions_subregions_of_alberta/
#       natural_regions_subregions_of_alberta.shp
# outputs:
#   - 3_output/tables/study_design/
#       casfri_rdnbr_retention_trend.csv (trend tests per subset)
#       casfri_rdnbr_retention_steps.csv (adjacent-class contrasts)
#   - 3_output/figures/casfri_rdnbr_retention.png / .pdf
#       (Figure SX: RdNBR by CAS-FRI class, ordered by retention)
# notes:
#   Tests the methods assertion that RdNBR is an inverse proxy for
#   retention: harvests that retain more structure (lower CAS-FRI
#   disturbance extent) should have lower RdNBR.
#   - Retention is ordinal: CAS-FRI classes ranked from least
#     retention (96-100 % canopy removed) to most (1-25 %). A
#     class-midpoint % retained is also used for an interpretable
#     slope.
#   - Unit of analysis is the harvest area (HFI_ID), built with the
#     same helper as casfri_rdnbr_calibration.R.
#   - Primary subset is year-matched pairs (|NBR_yod - CAS-FRI
#     year| <= 1), where RdNBR and CAS-FRI describe the same event.
#     Sensitivity: all classified areas, and year-matched areas
#     without the 1-25 % class (n = 4).
#   - Tests: Spearman rho (bootstrap 95 % CI), Jonckheere-Terpstra
#     test for a decreasing ordered trend (permutation p),
#     Kruskal-Wallis (any difference), OLS slope of RdNBR per
#     10 points of retention (bootstrap CI), and one-sided Wilcoxon
#     tests between adjacent classes (Holm-adjusted).
#   - Caveat: CAS-FRI classes are themselves interpreted from
#     imagery and are dominated by 96-100 % (about two thirds of
#     areas), so low-retention classes are thinly sampled.
# ---

# 1. Setup ----

## 1.1 Load packages ----
library(dplyr) # data manipulation (version: 1.1.4)
library(sf) # spatial joins (version: 1.1.2)
library(ggplot2) # plotting (version: 3.5.1)

## 1.2 Parameters ----
data_file <- paste0(
  "0_data/manual/for_models/",
  "bd_cov_processed_scaled_filtered_2023-04-19.rData"
)
casfri_file <- paste0(
  "0_data/manual/spatial/",
  "ss_xy_harvest_df_2023-03-16.rData"
)
xy_file <- "0_data/manual/spatial/bird/ss_xy.rData"
regions_file <- paste0(
  "0_data/external/natural_regions_subregions_of_alberta/",
  "natural_regions_subregions_of_alberta.shp"
)
table_dir <- "3_output/tables/study_design"
figure_dir <- "3_output/figures"

max_counts <- 5 # n_count filter used by the models
study_regions <- c("Boreal", "Foothills")
year_tol <- 1 # max |NBR_yod - CAS-FRI year| for a matched pair
n_boot <- 2000 # bootstrap resamples for CIs
n_perm <- 9999 # permutations for the Jonckheere-Terpstra test
seed <- 42

# CAS-FRI disturbance-extent upper bound -> class (% canopy removed)
casfri_classes <- c(
  "25" = "1–25", "50" = "26–50", "75" = "51–75",
  "95" = "76–95", "100" = "96–100"
)

# Classes ordered from least to most retention, with the midpoint
# of % canopy retained (100 - midpoint of % removed)
retention_order <- unname(casfri_classes[c(
  "100", "95", "75", "50", "25"
)])
retained_mid <- c(
  "96–100" = 2, "76–95" = 14.5, "51–75" = 37,
  "26–50" = 62, "1–25" = 87
)

## 1.3 Import data ----
load(data_file) # bd_cov_processed_scaled_filtered
load(casfri_file) # ss_xy_harvest_df
load(xy_file) # ss_xy
nat_regions <- st_read(regions_file, quiet = TRUE) %>%
  st_transform(3400)

source("1_code/r_scripts/utils/casfri_rdnbr_blocks.R")

# 2. Harvest-area data ----
# One row per classified harvest area with RdNBR, CAS-FRI class,
# retention rank (1 = least retention) and midpoint % retained.

blocks <- build_casfri_rdnbr_blocks(
  bd_cov_processed_scaled_filtered, ss_xy_harvest_df, ss_xy,
  nat_regions, casfri_classes,
  max_counts = max_counts, study_regions = study_regions,
  year_tol = year_tol
)

classified <- blocks %>%
  filter(!is.na(casfri_class)) %>%
  mutate(
    casfri_class = factor(casfri_class, levels = retention_order),
    retention_rank = as.integer(casfri_class),
    pct_retained = unname(retained_mid[as.character(casfri_class)])
  )
stopifnot(!anyNA(classified$rdnbr_pct),
          !anyNA(classified$retention_rank))

subsets <- list(
  "Year-matched" = filter(classified, year_match),
  "All classified" = classified,
  "Year-matched, excl. 1–25" = filter(
    classified, year_match, casfri_class != "1–25"
  )
)

# 3. Trend tests ----
# Does RdNBR decline as retention increases?

## 3.1 Jonckheere-Terpstra helper ----
#' Jonckheere-Terpstra test for a decreasing ordered trend
#'
#' Counts, over every pair of ordered groups (i < j), the
#' observations in the higher group that are lower than those in
#' the lower group (ties count 0.5). The p-value is from permuting
#' group labels, which avoids normal-approximation tie corrections.
#'
#' @param x numeric. Response (RdNBR).
#' @param g integer. Ordered group (retention rank).
#' @param n_perm integer. Number of permutations.
#' @return list: J statistic, its expectation under H0, and the
#'   one-sided permutation p-value.
#'
#' @example
#' jt_decreasing(c(5, 4, 3, 2), c(1, 1, 2, 2), 999)
jt_decreasing <- function(x, g, n_perm) {
  stopifnot(length(x) == length(g), !anyNA(x), !anyNA(g))
  grp <- sort(unique(g))
  j_stat <- function(gg) {
    total <- 0
    for (i in seq_along(grp)[-length(grp)]) {
      xi <- x[gg == grp[i]]
      for (j in grp[grp > grp[i]]) {
        xj <- x[gg == j]
        cmp <- outer(xj, xi, "-")
        total <- total + sum(cmp < 0) + 0.5 * sum(cmp == 0)
      }
    }
    total
  }
  obs <- j_stat(g)
  perm <- vapply(seq_len(n_perm), function(k) j_stat(sample(g)),
                 numeric(1))
  n_g <- table(g)
  list(
    J = obs,
    J_expected = (length(x)^2 - sum(n_g^2)) / 4,
    p = (1 + sum(perm >= obs)) / (n_perm + 1)
  )
}

## 3.2 Trend summary helper ----
#' Test for a decline in RdNBR with retention
#'
#' @param d data.frame. Harvest areas with rdnbr_pct,
#'   retention_rank, pct_retained, casfri_class.
#' @return One-row data.frame of n, Spearman rho (bootstrap CI),
#'   Jonckheere-Terpstra J and p, Kruskal-Wallis chi-squared and p,
#'   and the OLS slope of RdNBR per 10 points retained
#'   (bootstrap CI).
#'
#' @example
#' trend_tests(subsets[["Year-matched"]])
trend_tests <- function(d) {
  rho_fn <- function(dd) {
    cor(dd$retention_rank, dd$rdnbr_pct, method = "spearman")
  }
  slope_fn <- function(dd) {
    10 * coef(lm(rdnbr_pct ~ pct_retained, data = dd))[[2]]
  }

  # Resample harvest areas; both statistics share resamples
  set.seed(seed)
  boot <- t(replicate(n_boot, {
    dd <- d[sample(nrow(d), replace = TRUE), ]
    c(rho = rho_fn(dd), slope = slope_fn(dd))
  }))

  set.seed(seed)
  jt <- jt_decreasing(d$rdnbr_pct, d$retention_rank, n_perm)
  kw <- kruskal.test(rdnbr_pct ~ casfri_class, data = d)

  data.frame(
    n = nrow(d),
    n_classes = n_distinct(d$casfri_class),
    spearman_rho = rho_fn(d),
    rho_lo = quantile(boot[, "rho"], 0.025, names = FALSE),
    rho_hi = quantile(boot[, "rho"], 0.975, names = FALSE),
    jt_J = jt$J,
    jt_J_expected = jt$J_expected,
    jt_p = jt$p,
    kw_chisq = unname(kw$statistic),
    kw_df = unname(kw$parameter),
    kw_p = kw$p.value,
    slope_per_10pct_retained = slope_fn(d),
    slope_lo = quantile(boot[, "slope"], 0.025, names = FALSE),
    slope_hi = quantile(boot[, "slope"], 0.975, names = FALSE)
  )
}

## 3.3 Run ----
trend <- bind_rows(lapply(subsets, trend_tests), .id = "subset")

# 4. Adjacent-class contrasts ----
# Where along the retention gradient does RdNBR step down? One-sided
# Wilcoxon (H1: the higher-retention class has lower RdNBR).

#' Contrast adjacent retention classes
#'
#' @param d data.frame. Harvest areas with casfri_class, rdnbr_pct.
#' @return data.frame, one row per adjacent pair: n per class,
#'   median RdNBR per class, median difference (more minus less
#'   retention), and Wilcoxon p (raw and Holm-adjusted).
#'
#' @example
#' adjacent_steps(subsets[["Year-matched"]])
adjacent_steps <- function(d) {
  lv <- levels(droplevels(d$casfri_class))
  out <- lapply(seq_len(length(lv) - 1), function(i) {
    lo_ret <- d$rdnbr_pct[d$casfri_class == lv[i]]
    hi_ret <- d$rdnbr_pct[d$casfri_class == lv[i + 1]]
    wt <- wilcox.test(hi_ret, lo_ret, alternative = "less",
                      exact = FALSE)
    data.frame(
      less_retention = lv[i],
      more_retention = lv[i + 1],
      n_less = length(lo_ret),
      n_more = length(hi_ret),
      median_less = median(lo_ret),
      median_more = median(hi_ret),
      median_diff = median(hi_ret) - median(lo_ret),
      wilcox_p = wt$p.value
    )
  })
  bind_rows(out) %>%
    mutate(wilcox_p_holm = p.adjust(wilcox_p, method = "holm"))
}

steps <- bind_rows(lapply(subsets, adjacent_steps), .id = "subset")

# 5. Figure SX ----
# RdNBR by CAS-FRI class, ordered left to right by increasing
# retention, for the primary (year-matched) and all-classified
# subsets. Boxes show quartiles; points are harvest areas; the line
# joins class medians.

## 5.1 Plot data ----
fig_subsets <- c("Year-matched", "All classified")

fig_data <- bind_rows(subsets[fig_subsets], .id = "subset") %>%
  mutate(subset = factor(subset, levels = fig_subsets))

fig_medians <- fig_data %>%
  group_by(subset, casfri_class) %>%
  summarise(median = median(rdnbr_pct), n = n(), .groups = "drop")

fig_labels <- trend %>%
  filter(subset %in% fig_subsets) %>%
  mutate(
    subset = factor(subset, levels = fig_subsets),
    label = sprintf(
      paste0("Spearman ρ = %.2f (95%% CI %.2f to %.2f)\n",
             "Jonckheere–Terpstra p %s"),
      spearman_rho, rho_lo, rho_hi,
      ifelse(jt_p < 0.001, "< 0.001", sprintf("= %.3f", jt_p))
    )
  )

## 5.2 Build plot ----
y_floor <- floor(min(fig_data$rdnbr_pct) / 10) * 10 - 8

p <- ggplot(fig_data, aes(casfri_class, rdnbr_pct)) +
  geom_jitter(width = 0.18, height = 0, size = 1.2,
              alpha = 0.35, colour = "#5b7fa6") +
  geom_boxplot(width = 0.5, outlier.shape = NA, fill = NA,
               colour = "grey20", linewidth = 0.4) +
  geom_line(data = fig_medians, aes(y = median, group = 1),
            colour = "grey20", linewidth = 0.6,
            linetype = "dashed") +
  geom_text(data = fig_medians,
            aes(y = y_floor, label = paste0("n = ", n)),
            size = 3, colour = "grey35") +
  geom_text(data = fig_labels,
            aes(x = 5.45, y = 113, label = label),
            hjust = 1, vjust = 1, size = 3, colour = "grey15",
            inherit.aes = FALSE) +
  facet_wrap(~subset, nrow = 1) +
  scale_y_continuous(limits = c(y_floor - 2, 113),
                     breaks = seq(20, 100, 20)) +
  labs(
    x = paste0("CAS-FRI disturbance extent (% canopy removed)\n",
               "less retention → more retention"),
    y = "RΔNBR (%)"
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "grey95"),
    axis.title.x = element_text(lineheight = 1.1)
  )

# 6. Export ----
dir.create(table_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(figure_dir, showWarnings = FALSE, recursive = TRUE)

readr::write_excel_csv(
  trend %>% mutate(across(where(is.double), ~ signif(.x, 4))),
  file.path(table_dir, "casfri_rdnbr_retention_trend.csv")
)
readr::write_excel_csv(
  steps %>% mutate(across(where(is.double), ~ signif(.x, 4))),
  file.path(table_dir, "casfri_rdnbr_retention_steps.csv")
)

fig_file <- file.path(figure_dir, "casfri_rdnbr_retention")
ggsave(paste0(fig_file, ".png"), p, width = 8, height = 4.2,
       dpi = 300)
ggsave(paste0(fig_file, ".pdf"), p, width = 8, height = 4.2,
       device = cairo_pdf)

# 7. Report ----
# Console summary and a draft sentence for the methods placeholder.
print(trend %>% mutate(across(where(is.double), ~ signif(.x, 3))),
      row.names = FALSE)
print(steps %>% mutate(across(where(is.double), ~ signif(.x, 3))),
      row.names = FALSE)

primary <- trend %>% filter(subset == "Year-matched")
cat(sprintf(paste0(
  "\nDraft: RΔNBR decreased with retention across CAS-FRI ",
  "harvest intensity classes (Figure SX; Spearman ρ = %.2f, ",
  "95%% CI %.2f to %.2f; Jonckheere–Terpstra p %s; ",
  "n = %d year-matched harvest areas), with median RΔNBR ",
  "falling from %.0f%% in the 96–100%% class to %.0f%% in ",
  "the 1–25%% class.\n"
),
primary$spearman_rho, primary$rho_lo, primary$rho_hi,
ifelse(primary$jt_p < 0.001, "< 0.001",
       sprintf("= %.3f", primary$jt_p)),
primary$n,
median(subsets[["Year-matched"]]$rdnbr_pct[
  subsets[["Year-matched"]]$casfri_class == "96–100"]),
median(subsets[["Year-matched"]]$rdnbr_pct[
  subsets[["Year-matched"]]$casfri_class == "1–25"])
))

# End of script ----
