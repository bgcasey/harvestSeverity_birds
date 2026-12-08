# ---
# title: Methods descriptives for the CJFR revision (v2)
# author: Brendan Casey
# created: 2026-11-10
# inputs:
#   - 0_data/manual/for_models/
#     bd_cov_processed_scaled_filtered_2023-04-19.rData
#     (modelling data; one row per station x survey year)
#   - 0_data/manual/spatial/bird/ss_xy.rData (station locations)
#   - 0_data/external/natural_regions_subregions_of_alberta/
#     natural_regions_subregions_of_alberta.shp
# outputs:
#   - 3_output/cjfm_revisions/v2/tables/methods_descriptives.csv
#   - 3_output/cjfm_revisions/v2/tables/methods_descriptives.md
# notes:
#   Computes the sample sizes, ranges and summary statistics quoted
#   in the Methods of 4_manuscript/manuscript.md (Study area, Forest
#   harvest data, Bird data and Model covariates), so every number
#   there comes from code rather than a one-off calculation.
#   - Rows match the v2 design table (T2b, designTable) and the
#     model n: n_count <= 5, non-missing harvest area, and stations
#     wholly inside the Boreal or Foothills Natural Regions (the
#     rule of apriori_models_pipeline.R Section 1.4).
#   - Harvest-area statistics use one value per harvest area
#     (HFI_ID), from harvested rows only. Reference rows carry a
#     neighbouring HFI_ID for model grouping and are excluded.
#   - Pre-disturbance NBR is not stored in the modelling data. It is
#     recovered as dNBR / dNBR_perc, because dNBR_perc = dNBR /
#     preDistMean (4_prepareData_for_GLMM.Rmd:83). NBR is stored
#     x 1000 (GEE integer scaling), so it is divided by 1000.
#   - Each output row carries the value printed in the manuscript
#     (manuscript_value) and whether the computed value matches it,
#     so a rerun flags any text that needs updating.
#   - Study area is the summed polygon area of the Boreal and
#     Foothills Natural Regions in EPSG:3400. It replaced an earlier
#     413,161 km2 that could not be reproduced from this layer;
#     survey years (1993-2022) likewise replaced 1995-2021.
# ---

# 1. Setup ----

## 1.1 Load packages ----
library(dplyr) # data manipulation (version: 1.1.4)
library(sf) # spatial joins and polygon areas (version: 1.1.2)
library(readr) # UTF-8 CSV export (version: 2.1.5)

## 1.2 Parameters ----
data_file <- paste0(
  "0_data/manual/for_models/",
  "bd_cov_processed_scaled_filtered_2023-04-19.rData"
)
xy_file <- "0_data/manual/spatial/bird/ss_xy.rData"
regions_file <- paste0(
  "0_data/external/natural_regions_subregions_of_alberta/",
  "natural_regions_subregions_of_alberta.shp"
)
out_dir <- file.path("3_output", "cjfm_revisions", "v2", "tables")
out_stem <- "methods_descriptives"

max_counts <- 5 # n_count filter used by the models
study_regions <- c("Boreal", "Foothills")
nbr_scale <- 1000 # NBR stored as integer x 1000

## 1.3 Import data ----
stopifnot(
  file.exists(data_file), file.exists(xy_file),
  file.exists(regions_file)
)
load(data_file) # bd_cov_processed_scaled_filtered
xy_env <- new.env()
load(xy_file, envir = xy_env) # ss_xy
nat_regions <- st_read(regions_file, quiet = TRUE) %>%
  st_transform(3400)

# 2. Prepare station-year data ----
# Back-transform the scaled columns, then apply the model filters
# and the Boreal and Foothills restriction.

## 2.1 Back-transform helper ----
#' Undo scale() on a column
#'
#' @param x numeric. A column scaled with scale(), carrying the
#'   "scaled:center" and "scaled:scale" attributes.
#' @return numeric vector on the original scale.
#'
#' @example
#' z <- scale(c(1, 2, 3))
#' unscale(z) # 1 2 3
unscale <- function(x) {
  ce <- attr(x, "scaled:center")
  sc <- attr(x, "scaled:scale")
  stopifnot(!is.null(ce), !is.null(sc))
  as.numeric(x) * sc + ce
}

## 2.2 Model subset ----
# area is in m2 (stored as a one-column matrix by scale());
# dNBR_perc is a proportion.
design <- bd_cov_processed_scaled_filtered %>%
  ungroup() %>%
  filter(n_count <= max_counts, !is.na(as.numeric(area))) %>%
  mutate(
    area_ha = unscale(area) / 1e4,
    timelag = unscale(ss_dst_timelag_nbr),
    dnbr = unscale(dNBR),
    rdnbr_prop = unscale(dNBR_perc),
    method = if_else(tolower(surveyType) == "aru", "ARU", "Human"),
    status = if_else(harvest == "y", "Harvested", "Reference")
  )

## 2.3 Restrict to Boreal and Foothills ----
# A station on a region boundary can match two polygons; it must
# fall wholly in the study regions to be kept (as in the pipeline).
station_keep <- xy_env$ss_xy %>%
  ungroup() %>%
  distinct(SS, geometry) %>%
  filter(SS %in% design$SS) %>%
  st_transform(3400) %>%
  st_join(nat_regions["NRNAME"]) %>%
  st_drop_geometry() %>%
  group_by(SS) %>%
  summarise(
    keep = all(!is.na(NRNAME) & NRNAME %in% study_regions),
    .groups = "drop"
  )

n_before <- nrow(design)
design <- design %>%
  filter(SS %in% station_keep$SS[station_keep$keep])
message("Station-years kept: ", nrow(design), " of ", n_before)
stopifnot(nrow(design) > 0, !anyNA(design$method))

harvested <- design %>%
  filter(status == "Harvested")

## 2.4 One row per harvest area ----
# Area and NBR are harvest-area attributes, so each must take a
# single value per HFI_ID.
harvest_areas <- harvested %>%
  distinct(HFI_ID, area_ha, dnbr, rdnbr_prop) %>%
  mutate(nbr_pre = dnbr / rdnbr_prop / nbr_scale)
stopifnot(!anyDuplicated(harvest_areas$HFI_ID))

# Survey method is a station attribute; check it is unique.
station_method <- design %>%
  distinct(SS, method)
stopifnot(!anyDuplicated(station_method$SS))

# 3. Compute descriptives ----
# Each value is formatted as printed in the manuscript.

## 3.1 Formatting helpers ----
#' Format a number with thousands separators
#'
#' @param x numeric. Value to format.
#' @param digits integer. Decimal places.
#' @param big_mark character. Thousands separator ("" for years).
#' @return character.
#'
#' @example
#' fmt(8494) # "8,494"
fmt <- function(x, digits = 0, big_mark = ",") {
  formatC(x, format = "f", digits = digits, big.mark = big_mark)
}

#' Format a range as "min–max"
#'
#' @param x numeric. Values to summarize.
#' @param digits integer. Decimal places.
#' @param big_mark character. Thousands separator ("" for years).
#' @return character.
#'
#' @example
#' fmt_range(c(1, 31)) # "1–31"
fmt_range <- function(x, digits = 0, big_mark = ",") {
  paste0(
    fmt(min(x), digits, big_mark), "–",
    fmt(max(x), digits, big_mark)
  )
}

## 3.2 Study area ----
region_area_km2 <- nat_regions %>%
  filter(NRNAME %in% study_regions) %>%
  st_area() %>%
  as.numeric() %>%
  sum() / 1e6

## 3.3 Harvest areas ----
area_q <- quantile(harvest_areas$area_ha, c(0.25, 0.5, 0.75))

## 3.4 Assemble table ----
# manuscript_value is the text as printed in manuscript.md.
descriptives <- tribble(
  ~section, ~quantity, ~value, ~manuscript_value, ~definition,
  "Study area", "Study area (km2)",
  fmt(region_area_km2), "447,478",
  "Summed area of the Boreal and Foothills Natural Regions",

  "Forest harvest data", "Harvest-area size range (ha)",
  fmt_range(harvest_areas$area_ha, 1), "2.2–677.6",
  "Min and max area per harvest area",

  "Forest harvest data", "Harvest-area size median (ha)",
  fmt(area_q[["50%"]], 1), "20.6",
  "Median area per harvest area",

  "Forest harvest data", "Harvest-area size IQR (ha)",
  paste0(
    fmt(area_q[["25%"]], 1), "–", fmt(area_q[["75%"]], 1)
  ),
  "11.8–42.1",
  "25th and 75th percentiles of area per harvest area",

  "Bird data", "Survey years",
  fmt_range(design$survey_year, big_mark = ""), "1993–2022",
  "Range of survey_year over modelled station-years",

  "Bird data", "Point counts",
  fmt(sum(design$n_count)), "8,494",
  "Sum of n_count (visits) over station-years",

  "Bird data", "Survey locations",
  fmt(n_distinct(design$SS)), "1,604",
  "Distinct stations (SS)",

  "Bird data", "Harvest areas",
  fmt(nrow(harvest_areas)), "610",
  "Distinct HFI_ID among harvested rows",

  "Bird data", "Years after harvest",
  fmt_range(harvested$timelag), "1–31",
  "Range of time since harvest, harvested rows",

  "Bird data", "Human point-count locations",
  fmt(sum(station_method$method == "Human")), "1,069",
  "Stations surveyed by human observers",

  "Bird data", "ARU locations",
  fmt(sum(station_method$method == "ARU")), "535",
  "Stations surveyed by autonomous recording units",

  "Bird data", "Visits per location per year",
  fmt_range(design$n_count), "1–5",
  "Range of n_count per station-year",

  "Bird data", "Visits per location per year, median",
  fmt(median(design$n_count)), "3",
  "Median n_count per station-year",

  "Model covariates", "Pre-disturbance NBR, mean",
  fmt(mean(harvest_areas$nbr_pre), 2), "0.67",
  "Mean of dNBR / dNBR_perc / 1000 per harvest area",

  "Model covariates", "Pre-disturbance NBR, SD",
  fmt(sd(harvest_areas$nbr_pre), 2), "0.04",
  "SD of dNBR / dNBR_perc / 1000 per harvest area",

  "Model evaluation", "Observed RdNBR range (%)",
  fmt_range(100 * harvested$rdnbr_prop, 1), "29.5–99.4",
  "Range of RdNBR (%) over harvested rows"
) %>%
  mutate(matches_text = value == manuscript_value)

# 4. Export ----
# CSV for reuse; Markdown for quick reading.

## 4.1 Write files ----
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
csv_file <- file.path(out_dir, paste0(out_stem, ".csv"))
md_file <- file.path(out_dir, paste0(out_stem, ".md"))

write_excel_csv(descriptives, csv_file)

md_lines <- c(
  "**Methods descriptives (v2, Boreal and Foothills)**",
  "",
  paste0("Generated by `1_code/cjfm_revisions/methods_",
         "descriptives.R` on ", Sys.Date(), "."),
  "",
  paste0("| ", paste(names(descriptives), collapse = " | "), " |"),
  paste0("|", strrep(" --- |", ncol(descriptives))),
  apply(descriptives, 1, function(r) {
    paste0("| ", paste(trimws(r), collapse = " | "), " |")
  })
)
writeLines(md_lines, md_file, useBytes = TRUE)

## 4.2 Console summary ----
print(as.data.frame(descriptives[, c("quantity", "value",
                                     "manuscript_value",
                                     "matches_text")]),
      row.names = FALSE)
n_diff <- sum(!descriptives$matches_text)
message(n_diff, " value(s) differ from the manuscript text")

# End of script ----
