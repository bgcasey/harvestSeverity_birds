# ---
# title: Study design table - survey effort by natural region and
#   harvest intensity (reviewer comments 2a, 2b, 3a; table T2)
# author: Brendan Casey
# created: 2026-10-02
# inputs:
#   - 0_data/manual/for_models/
#       bd_cov_processed_scaled_filtered_2023-04-19.rData
#       (modelling data; one row per station x survey year)
#   - 0_data/manual/spatial/ss_xy_harvest_df_2023-03-16.rData
#       (CAS-FRI disturbance extent class per station x year)
#   - 0_data/manual/spatial/bird/ss_xy.rData (station locations)
#   - 0_data/external/natural_regions_subregions_of_alberta/
#       natural_regions_subregions_of_alberta.shp
# outputs:
#   - 3_output/tables/study_design/
#       T2a_design_by_region_casfri_class.csv
#       T2b_design_by_region_rdnbr_bin.csv
#       T2c_effort_by_region.csv
#       T2_reference_casfri_check.csv
# notes:
#   Counts the survey locations, harvest areas, reference locations
#   and station-years used in the models, by Natural Region (Boreal
#   and Foothills) and by harvest intensity, to show how survey
#   effort was distributed in the study design.
#   - Data subset matches the models: n_count <= 5 (5_GLMMs.Rmd,
#     6_validation.R) and non-missing harvest area, giving the
#     3,054 rows in model_data.csv. Individual responses drop
#     further rows (e.g. FRic NA), so per-model n can be lower.
#   - All modelled stations are tabulated, so totals match the
#     models (627 harvest areas). Most lie in the Boreal and
#     Foothills regions; 17 harvest areas lie in the adjacent Rocky
#     Mountain region and are reported as their own row
#     (study_regions). Any station outside study_regions is dropped
#     and the number excluded is printed when the script runs.
#   - Harvest intensity is reported two ways: (a) the CAS-FRI
#     categorical disturbance-extent class (% canopy removed), and
#     (b) the RdNBR bins used for the recovery curves (0-20 ...
#     80-100 %). Harvests outside CAS-FRI coverage have no class
#     and are reported as "Not classified".
#   - Reference surveys are those with no NBR-detected disturbance
#     (harvest == "n"). They are reported as survey counts only
#     (locations and station-years); the Reference cell of the
#     Harvest areas rows is left blank. Reference locations lie
#     outside harvest polygons, in unharvested mature forest 500 to
#     1000 m from the sampled harvests; they carry the HFI_ID of a
#     neighbouring harvest area for model grouping only. As a data
#     check, any reference station-years that match a CAS-FRI cut
#     class are listed in T2_reference_casfri_check.csv for review.
#   - A harvest area is counted in every region where it has
#     surveyed stations; the number spanning regions is reported.
#   Region is assigned by point-in-polygon of station coordinates
#   against the Alberta natural regions layer.
# ---

# 1. Setup ----

## 1.1 Load packages ----
library(dplyr) # data manipulation (version: 1.1.4)
library(tidyr) # reshaping (version: 1.3.1)
library(sf) # spatial joins (version: 1.1.2)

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
# Natural regions reported in the tables, in row order. Rocky
# Mountain is included because 17 modelled harvest areas lie there.
study_regions <- c("Boreal", "Foothills", "Rocky Mountain")

# CAS-FRI disturbance-extent upper bounds -> class labels (% canopy
# removed), ordered from most to least intense as in the Methods.
# Labels use an en dash (–) so Excel does not read "1-25" as a
# date.
casfri_classes <- c(
  "100" = "96–100", "95" = "76–95", "75" = "51–75",
  "50" = "26–50", "25" = "1–25"
)
# RdNBR bins (%) as used for the recovery curves (6_validation.R).
rdnbr_breaks <- c(-Inf, 20, 40, 60, 80, Inf)
rdnbr_labels <- c(
  "0–20", "20–40", "40–60", "60–80", "80–100"
)

## 1.3 Import data ----
load(data_file) # bd_cov_processed_scaled_filtered
load(casfri_file) # ss_xy_harvest_df
load(xy_file) # ss_xy

nat_regions <- st_read(regions_file, quiet = TRUE) %>%
  st_transform(3400)

# 2. Prepare station-year data ----
# One row per station x survey year, as modelled, with region,
# survey method, harvest intensity class and RdNBR bin.

## 2.1 Model subset ----
# RdNBR is stored as a z-score; recover percent with the scaling
# attributes saved by scale().
rdnbr_scale <- attr(bd_cov_processed_scaled_filtered$dNBR_perc,
                    "scaled:scale")
rdnbr_center <- attr(bd_cov_processed_scaled_filtered$dNBR_perc,
                     "scaled:center")
stopifnot(!is.null(rdnbr_scale), !is.null(rdnbr_center))

design <- bd_cov_processed_scaled_filtered %>%
  ungroup() %>%
  filter(n_count <= max_counts, !is.na(area)) %>%
  mutate(
    rdnbr_pct = 100 *
      (as.numeric(dNBR_perc) * rdnbr_scale + rdnbr_center),
    method = if_else(tolower(surveyType) == "aru", "ARU", "Human"),
    status = if_else(harvest == "y", "Harvested", "Reference")
  ) %>%
  select(SS, HFI_ID, survey_year, n_count, sampling_intensity,
         method, status, rdnbr_pct)

message("Model rows: ", nrow(design))

## 2.2 CAS-FRI class ----
# Join on station, year and harvest block. A few station-years
# intersect more than one CAS-FRI polygon; keep the most intense
# class so each row has one class.
casfri <- ss_xy_harvest_df %>%
  st_drop_geometry() %>%
  as.data.frame() %>%
  select(SS, survey_year, HFI_ID, dist_ext_upper_1) %>%
  filter(!is.na(dist_ext_upper_1)) %>%
  group_by(SS, survey_year, HFI_ID) %>%
  summarise(ext_upper = max(dist_ext_upper_1), .groups = "drop")

n_rows <- nrow(design)
design <- design %>%
  left_join(casfri, by = c("SS", "survey_year", "HFI_ID")) %>%
  mutate(
    casfri_class = unname(casfri_classes[as.character(ext_upper)])
  )

# The join must not add rows, and every extent value must map to a
# class label.
stopifnot(
  nrow(design) == n_rows,
  all(is.na(design$ext_upper) | !is.na(design$casfri_class))
)

## 2.3 Natural region ----
station_region <- ss_xy %>%
  ungroup() %>%
  distinct(SS, geometry) %>%
  filter(SS %in% design$SS) %>%
  st_transform(3400) %>%
  st_join(nat_regions["NRNAME"]) %>%
  st_drop_geometry() %>%
  distinct(SS, region = NRNAME)

stopifnot(!anyDuplicated(station_region$SS))

design <- design %>%
  left_join(station_region, by = "SS")

stopifnot(!anyNA(design$region))

# Keep the study regions only; report what is dropped.
dropped <- design %>%
  filter(!region %in% study_regions)
message(
  "Excluded (outside ", paste(study_regions, collapse = "/"), "): ",
  n_distinct(dropped$SS), " locations, ", nrow(dropped),
  " station-years (",
  paste(sort(unique(dropped$region)), collapse = ", "), ")"
)
design <- design %>%
  filter(region %in% study_regions)

## 2.4 Intensity labels ----
# Harvested rows get a CAS-FRI class (or "Not classified") and an
# RdNBR bin; reference rows get "Reference" in both.
design <- design %>%
  mutate(
    casfri_label = case_when(
      status == "Reference" ~ "Reference",
      is.na(casfri_class) ~ "Not classified",
      TRUE ~ casfri_class
    ),
    rdnbr_bin = if_else(
      status == "Reference", "Reference",
      as.character(cut(rdnbr_pct, rdnbr_breaks, rdnbr_labels,
                       right = FALSE))
    )
  )

# Region order in the tables.
region_levels <- study_regions

# 3. Build tables ----

## 3.1 Count helper ----
#' Count design units by region and an intensity grouping
#'
#' Survey locations (stations), station-years and harvest areas per
#' region x group, with region totals and an overall total.
#'
#' @param data data.frame. Station-year design data from section 2.
#' @param group character. Column holding the intensity grouping.
#' @param group_levels character. Column order for the grouping.
#' @return A data.frame in long format: region, group, measure, n.
#'
#' @example
#' count_design(design, "casfri_label", casfri_levels)
count_design <- function(data, group, group_levels) {
  data <- data %>% rename(grp = all_of(group))
  # Harvest areas are counted for harvested rows only; reference
  # rows carry a neighbouring block ID used for model grouping.
  tally <- function(d) {
    d %>%
      summarise(
        `Survey locations` = n_distinct(SS),
        `Station-years` = n(),
        `Harvest areas` = n_distinct(HFI_ID[status == "Harvested"]),
        .groups = "drop"
      )
  }
  by_cell <- data %>%
    group_by(region, grp) %>%
    tally()
  by_region <- data %>%
    group_by(region) %>%
    tally() %>%
    mutate(grp = "Total")
  by_group <- data %>%
    group_by(grp) %>%
    tally() %>%
    mutate(region = "Total")
  overall <- data %>%
    tally() %>%
    mutate(region = "Total", grp = "Total")

  bind_rows(by_cell, by_region, by_group, overall) %>%
    pivot_longer(
      c(`Survey locations`, `Station-years`, `Harvest areas`),
      names_to = "measure", values_to = "n"
    ) %>%
    mutate(
      region = factor(region, c(region_levels, "Total")),
      grp = factor(grp, c(group_levels, "Total"))
    ) %>%
    arrange(measure, region, grp) %>%
    rename_with(~group, .cols = "grp")
}

#' Reshape long counts to a wide region x group table
#'
#' @param long data.frame. Output of count_design().
#' @param group character. Name of the grouping column.
#' @return A data.frame with one row per measure x region and one
#'   column per group; empty cells are 0. The Reference cell of the
#'   Harvest areas rows is NA (written blank): reference surveys are
#'   not harvest areas, so they are reported as survey counts only
#'   (Survey locations and Station-years rows).
#'
#' @example
#' widen_design(t2a_long, "casfri_label")
widen_design <- function(long, group) {
  long %>%
    pivot_wider(
      names_from = all_of(group), values_from = n,
      values_fill = 0, names_expand = TRUE
    ) %>%
    mutate(
      Reference = if_else(measure == "Harvest areas", NA_integer_,
                          Reference)
    ) %>%
    arrange(measure, region)
}

## 3.2 T2a: region x CAS-FRI class ----
casfri_levels <- c(unname(casfri_classes), "Not classified",
                   "Reference")
t2a_long <- count_design(design, "casfri_label", casfri_levels)
t2a <- widen_design(t2a_long, "casfri_label")

## 3.3 T2b: region x RdNBR bin ----
rdnbr_levels <- c(rdnbr_labels, "Reference")
t2b_long <- count_design(design, "rdnbr_bin", rdnbr_levels)
t2b <- widen_design(t2b_long, "rdnbr_bin")

## 3.4 T2c: survey effort by region ----
# Addresses whether effort was spread evenly across regions: counts
# by survey method, total visits and survey time, and density of
# survey locations per 1,000 km2 of each region.
region_area <- nat_regions %>%
  mutate(area_km2 = as.numeric(st_area(.)) / 1e6) %>%
  st_drop_geometry() %>%
  group_by(region = NRNAME) %>%
  summarise(area_km2 = sum(area_km2), .groups = "drop")

effort_tally <- function(d) {
  d %>%
    summarise(
      survey_locations = n_distinct(SS),
      aru_locations = n_distinct(SS[method == "ARU"]),
      human_locations = n_distinct(SS[method == "Human"]),
      reference_locations = n_distinct(SS[status == "Reference"]),
      reference_surveys = sum(status == "Reference"),
      harvest_areas = n_distinct(HFI_ID[status == "Harvested"]),
      station_years = n(),
      point_count_visits = sum(n_count),
      survey_hours = round(sum(sampling_intensity) / 3600, 1),
      .groups = "drop"
    )
}

t2c <- bind_rows(
  design %>% group_by(region) %>% effort_tally(),
  design %>% effort_tally() %>% mutate(region = "Total")
) %>%
  left_join(region_area, by = "region") %>%
  mutate(
    area_km2 = if_else(region == "Total",
                       sum(area_km2[region != "Total"]), area_km2),
    locations_per_1000km2 = round(
      1000 * survey_locations / area_km2, 2
    ),
    area_km2 = round(area_km2),
    pct_of_locations = round(
      100 * survey_locations /
        survey_locations[region == "Total"], 1
    ),
    region = factor(region, c(region_levels, "Total"))
  ) %>%
  arrange(region) %>%
  relocate(pct_of_locations, .after = survey_locations)

## 3.5 Checks for the table notes ----
# Harvest areas whose stations fall in more than one region (so
# they are counted in each).
blocks_multi_region <- design %>%
  filter(status == "Harvested") %>%
  group_by(HFI_ID) %>%
  summarise(n_regions = n_distinct(region), .groups = "drop") %>%
  filter(n_regions > 1)

# Data check: reference locations should lie outside harvest
# polygons, so list any reference station-years that match a
# CAS-FRI cut class for review.
ref_in_casfri <- design %>%
  filter(status == "Reference", !is.na(casfri_class)) %>%
  select(SS, survey_year, region, casfri_class) %>%
  arrange(region, SS, survey_year)

# Harvested RdNBR values outside 0-100 % (binned into end bins).
rdnbr_out <- design %>%
  filter(status == "Harvested",
         rdnbr_pct < 0 | rdnbr_pct > 100)

# 4. Export ----
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

outputs <- list(
  T2a_design_by_region_casfri_class = t2a,
  T2b_design_by_region_rdnbr_bin = t2b,
  T2c_effort_by_region = t2c,
  T2_reference_casfri_check = ref_in_casfri
)
# write_excel_csv adds a UTF-8 byte-order mark so Excel shows the
# en-dash labels correctly.
for (nm in names(outputs)) {
  readr::write_excel_csv(
    outputs[[nm]],
    file.path(out_dir, paste0(nm, ".csv")),
    na = ""
  )
}

## 4.1 Console summary ----
message("Harvest areas spanning >1 region: ",
        nrow(blocks_multi_region))
message("Reference station-years inside CAS-FRI cuts: ",
        nrow(ref_in_casfri), " (",
        n_distinct(ref_in_casfri$SS), " locations)")
message("Harvested station-years with RdNBR outside 0-100%: ",
        nrow(rdnbr_out))

print(as.data.frame(t2a), row.names = FALSE)
print(as.data.frame(t2b), row.names = FALSE)
print(as.data.frame(t2c), row.names = FALSE)

# End of script ----
