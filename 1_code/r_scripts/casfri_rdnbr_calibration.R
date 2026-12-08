# ---
# title: Can RdNBR stand in for CAS-FRI harvest-intensity classes?
# author: Brendan Casey
# created: 2026-10-15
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
#       casfri_rdnbr_by_class.csv (RdNBR summary per CAS-FRI class)
#       casfri_rdnbr_cv.csv (cross-validated class prediction)
#       casfri_rdnbr_year_match.csv (year agreement summary)
# notes:
#   Tests whether RdNBR could fill gaps in the CAS-FRI categorical
#   harvest-intensity classes (the "Not classified" harvests, and
#   the low-intensity classes such as 1-25 %), using harvest areas
#   that have both a CAS-FRI class and an RdNBR value.
#   - RdNBR and CAS-FRI must describe the same harvest event. A
#     calibration pair is kept only when the LandTrendr year of
#     disturbance (NBR_yod) is within year_tol years of the CAS-FRI
#     disturbance year (dist_yr_1). CAS-FRI years coded < 0
#     (unknown) are excluded. Results are reported for all pairs
#     and for year-matched pairs.
#   - Unit of analysis is the harvest area (HFI_ID): RdNBR is a
#     per-polygon value; where a block has stations in more than
#     one CAS-FRI class, the most common class is used.
#   - Prediction skill is from 10-fold cross-validation of an
#     ordinal (polr) or logistic model of class on RdNBR, at three
#     class resolutions. Kappa and balanced accuracy are reported
#     because the 96-100 % class dominates.
#   - Uses the same station subset as study_design_table.R
#     (model rows, Boreal and Foothills only).
# ---

# 1. Setup ----

## 1.1 Load packages ----
library(dplyr) # data manipulation (version: 1.1.4)
library(sf) # spatial joins (version: 1.1.2)
library(MASS, include.only = "polr") # ordinal regression (7.3+)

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
out_dir <- "3_output/tables/study_design"

max_counts <- 5 # n_count filter used by the models
study_regions <- c("Boreal", "Foothills")
year_tol <- 1 # max |NBR_yod - CAS-FRI year| for a matched pair
k_folds <- 10
seed <- 42

# CAS-FRI disturbance-extent upper bound -> class (% canopy removed)
casfri_classes <- c(
  "25" = "1–25", "50" = "26–50", "75" = "51–75",
  "95" = "76–95", "100" = "96–100"
)

## 1.3 Import data ----
load(data_file) # bd_cov_processed_scaled_filtered
load(casfri_file) # ss_xy_harvest_df
load(xy_file) # ss_xy
nat_regions <- st_read(regions_file, quiet = TRUE) %>%
  st_transform(3400)

# 2. Harvest-area calibration data ----
# One row per harvest area with its RdNBR, LandTrendr year of
# disturbance, CAS-FRI class and CAS-FRI disturbance year. The
# preparation steps are documented in utils/casfri_rdnbr_blocks.R.
source("1_code/r_scripts/utils/casfri_rdnbr_blocks.R")

blocks <- build_casfri_rdnbr_blocks(
  bd_cov_processed_scaled_filtered, ss_xy_harvest_df, ss_xy,
  nat_regions, casfri_classes,
  max_counts = max_counts, study_regions = study_regions,
  year_tol = year_tol
)

message("Harvest areas: ", nrow(blocks),
        "; with CAS-FRI class: ", sum(!is.na(blocks$casfri_class)),
        "; year-matched (|diff| <= ", year_tol, "): ",
        sum(blocks$year_match & !is.na(blocks$casfri_class)))

# 3. Year agreement ----
# How often the NBR-detected harvest and the CAS-FRI disturbance are
# the same event.
classified <- blocks %>%
  filter(!is.na(casfri_class))

year_summary <- classified %>%
  mutate(
    year_status = case_when(
      is.na(casfri_year) ~ "CAS-FRI year unknown",
      abs(year_diff) <= year_tol ~
        paste0("Match (|diff| <= ", year_tol, " yr)"),
      abs(year_diff) <= 5 ~ "Diff 2-5 yr",
      TRUE ~ "Diff > 5 yr"
    )
  ) %>%
  count(casfri_class, year_status) %>%
  tidyr::pivot_wider(names_from = year_status, values_from = n,
                     values_fill = 0) %>%
  arrange(match(casfri_class, casfri_classes))

# 4. RdNBR by CAS-FRI class ----
#' Summarise RdNBR by class
#'
#' @param d data.frame. Harvest areas with casfri_class, rdnbr_pct.
#' @param subset_label character. Label for the subset.
#' @return data.frame of n and RdNBR quantiles per class.
#'
#' @example
#' rdnbr_by_class(classified, "All classified")
rdnbr_by_class <- function(d, subset_label) {
  d %>%
    group_by(casfri_class) %>%
    summarise(
      n = n(),
      min = min(rdnbr_pct),
      q25 = quantile(rdnbr_pct, 0.25),
      median = median(rdnbr_pct),
      q75 = quantile(rdnbr_pct, 0.75),
      max = max(rdnbr_pct),
      n_below_30 = sum(rdnbr_pct < 30),
      .groups = "drop"
    ) %>%
    mutate(
      subset = subset_label,
      across(min:max, ~ round(.x, 1))
    ) %>%
    arrange(match(casfri_class, casfri_classes)) %>%
    relocate(subset)
}

matched <- classified %>%
  filter(year_match)

by_class <- bind_rows(
  rdnbr_by_class(classified, "All classified"),
  rdnbr_by_class(matched, "Year-matched"),
  blocks %>%
    filter(is.na(casfri_class)) %>%
    mutate(casfri_class = "Not classified") %>%
    rdnbr_by_class("Not classified")
)

# 5. Cross-validated class prediction ----
# Can a harvest area's CAS-FRI class be predicted from its RdNBR?

## 5.1 Class schemes ----
low3 <- casfri_classes[c("25", "50", "75")]
schemes <- list(
  "5 classes" = function(x) {
    factor(x, levels = unname(casfri_classes), ordered = TRUE)
  },
  "3 classes (1-75, 76-95, 96-100)" = function(x) {
    factor(if_else(x %in% low3, "1–75", x),
           levels = c("1–75", casfri_classes[c("95", "100")]),
           ordered = TRUE)
  },
  "2 classes (1-95, 96-100)" = function(x) {
    factor(if_else(x == casfri_classes["100"], x, "1–95"),
           levels = c("1–95", casfri_classes["100"]),
           ordered = TRUE)
  }
)

## 5.2 CV helper ----
#' Cross-validate prediction of CAS-FRI class from RdNBR
#'
#' @param d data.frame. Harvest areas with casfri_class, rdnbr_pct.
#' @param to_factor function. Maps class labels to an ordered factor.
#' @param k integer. Number of folds.
#' @return Named numeric vector: n, accuracy, no-information rate,
#'   balanced accuracy, Cohen's kappa, Spearman rho.
#'
#' @example
#' cv_class(matched, schemes[[1]])
cv_class <- function(d, to_factor, k = k_folds) {
  y <- droplevels(to_factor(d$casfri_class))
  x <- d$rdnbr_pct
  set.seed(seed)
  fold <- sample(rep(seq_len(k), length.out = length(y)))
  pred <- factor(rep(NA, length(y)), levels = levels(y))
  for (f in seq_len(k)) {
    tr <- fold != f
    trn <- data.frame(y = y[tr], x = x[tr])
    tst <- data.frame(x = x[!tr])
    if (nlevels(y) == 2) {
      m <- glm(y ~ x, family = binomial, data = trn)
      p <- predict(m, tst, type = "response")
      pred[!tr] <- levels(y)[1 + (p > 0.5)]
    } else {
      m <- polr(y ~ x, data = trn)
      pred[!tr] <- predict(m, tst)
    }
  }
  tab <- table(y, pred)
  acc <- sum(diag(tab)) / sum(tab)
  pe <- sum(rowSums(tab) * colSums(tab)) / sum(tab)^2
  c(
    n = length(y),
    accuracy = acc,
    no_information = max(table(y)) / length(y),
    balanced_accuracy = mean(diag(tab) / rowSums(tab)),
    kappa = (acc - pe) / (1 - pe),
    spearman = cor(x, as.numeric(y), method = "spearman")
  )
}

## 5.3 Run ----
cv_results <- bind_rows(lapply(
  list("All classified" = classified, "Year-matched" = matched),
  function(d) {
    bind_rows(lapply(names(schemes), function(s) {
      as.data.frame(t(cv_class(d, schemes[[s]]))) %>%
        mutate(scheme = s)
    }))
  }
), .id = "subset") %>%
  relocate(subset, scheme) %>%
  mutate(across(accuracy:spearman, ~ round(.x, 2)))

# 6. Export ----
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
outputs <- list(
  casfri_rdnbr_by_class = by_class,
  casfri_rdnbr_cv = cv_results,
  casfri_rdnbr_year_match = year_summary
)
for (nm in names(outputs)) {
  readr::write_excel_csv(
    outputs[[nm]], file.path(out_dir, paste0(nm, ".csv")), na = ""
  )
}

print(as.data.frame(year_summary), row.names = FALSE)
print(as.data.frame(by_class), row.names = FALSE)
print(as.data.frame(cv_results), row.names = FALSE)

# End of script ----
