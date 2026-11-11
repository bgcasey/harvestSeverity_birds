# ---
# title: Cumulative harvest area by RdNBR bin (CJFR revision, v2)
# author: Brendan Casey
# created: 2026-11-11
# inputs:
#   - 0_data/manual/for_models/
#     bd_cov_processed_scaled_filtered_2023-04-19.rData
#     (modelling data; one row per station x survey year)
#   - 0_data/manual/spatial/bird/ss_xy.rData (station locations)
#   - 0_data/external/natural_regions_subregions_of_alberta/
#     natural_regions_subregions_of_alberta.shp
# outputs:
#   - 3_output/cjfm_revisions/v2/tables/
#     harvest_area_by_rdnbr_bin.csv
# notes:
#   Responds to the reviewer comment that a mean harvest-area size
#   is given but not whether the five harvest-intensity categories
#   were equally represented by cumulative area. Sums harvest-area
#   size (ha) per RdNBR bin and reports count, share of areas,
#   share of cumulative area, and size summaries.
#   - Model subset matches methods_descriptives.R: n_count <= 5,
#     non-missing harvest area, stations wholly inside the Boreal
#     or Foothills Natural Regions.
#   - One row per harvest area (HFI_ID), harvested rows only.
#     RdNBR and area are harvest-area attributes, so each HFI_ID
#     falls in exactly one bin.
#   - Bins match T2b (study_design_table.R) and the recovery
#     curves: [0,20), [20,40), [40,60), [60,80), [80,100] %, with
#     values outside 0-100 % placed in the end bins.
# ---

# 1. Setup ----

## 1.1 Load packages ----
library(dplyr) # data manipulation (version: 1.1.4)
library(sf) # spatial join to natural regions (version: 1.1.2)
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
out_file <- file.path(
  "3_output", "cjfm_revisions", "v2", "tables",
  "harvest_area_by_rdnbr_bin.csv"
)

max_counts <- 5 # n_count filter used by the models
study_regions <- c("Boreal", "Foothills")
rdnbr_breaks <- c(-Inf, 20, 40, 60, 80, Inf)
rdnbr_labels <- c("0–20", "20–40", "40–60", "60–80", "80–100")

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

# 2. Prepare harvest areas ----
# Back-transform area (m2) and RdNBR (proportion), apply the model
# filters and the Boreal and Foothills restriction, then keep one
# row per harvest area.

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
design <- bd_cov_processed_scaled_filtered %>%
  ungroup() %>%
  filter(n_count <= max_counts, !is.na(as.numeric(area))) %>%
  mutate(
    area_ha = unscale(area) / 1e4,
    rdnbr_pct = 100 * unscale(dNBR_perc)
  )

## 2.3 Restrict to Boreal and Foothills ----
# Same rule as methods_descriptives.R: a station must fall wholly
# in the study regions to be kept.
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

design <- design %>%
  filter(SS %in% station_keep$SS[station_keep$keep])

## 2.4 One row per harvest area ----
harvest_areas <- design %>%
  filter(harvest == "y") %>%
  distinct(HFI_ID, area_ha, rdnbr_pct) %>%
  mutate(
    rdnbr_bin = cut(rdnbr_pct, rdnbr_breaks, rdnbr_labels,
                    right = FALSE)
  )
stopifnot(
  !anyDuplicated(harvest_areas$HFI_ID),
  !anyNA(harvest_areas$area_ha),
  !anyNA(harvest_areas$rdnbr_bin)
)

# 3. Summarize by bin ----
# Cumulative area and its share show whether bins are equally
# represented by area as well as by number of harvest areas.

## 3.1 Summary table ----
summarise_area <- function(d) {
  d %>%
    summarise(
      n_harvest_areas = n(),
      cumulative_area_ha = sum(area_ha),
      mean_area_ha = mean(area_ha),
      median_area_ha = median(area_ha),
      min_area_ha = min(area_ha),
      max_area_ha = max(area_ha),
      .groups = "drop"
    )
}

area_by_bin <- bind_rows(
  harvest_areas %>%
    group_by(rdnbr_bin = as.character(rdnbr_bin)) %>%
    summarise_area(),
  harvest_areas %>%
    summarise_area() %>%
    mutate(rdnbr_bin = "Total")
) %>%
  mutate(
    pct_of_harvest_areas = 100 * n_harvest_areas /
      n_harvest_areas[rdnbr_bin == "Total"],
    pct_of_cumulative_area = 100 * cumulative_area_ha /
      cumulative_area_ha[rdnbr_bin == "Total"],
    across(where(is.double), ~ round(.x, 1))
  ) %>%
  relocate(pct_of_harvest_areas, .after = n_harvest_areas) %>%
  relocate(pct_of_cumulative_area, .after = cumulative_area_ha)

# 4. Export ----
dir.create(dirname(out_file), showWarnings = FALSE,
           recursive = TRUE)
write_excel_csv(area_by_bin, out_file)
print(as.data.frame(area_by_bin), row.names = FALSE)

# End of script ----
