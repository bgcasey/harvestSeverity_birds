# ---
# title: Join bird, harvest, NBR and land-cover data for modelling
# author: Brendan Casey
# created: 2023-03-16 (as 4_prepareData_for_GLMM.Rmd); converted
#   2026-12-18
# inputs:
#   - 0_data/processed/bird/bd_community.rData (01_01)
#   - 0_data/processed/spatial/ss_xy_harvest_df.rData (01_02)
#   - 0_data/processed/gee_landcover.rData (02_01)
#   - 0_data/processed/gee_tables/finalFullTable_flag.rData (02_01)
# outputs:
#   - 0_data/processed/for_models/
#     bd_cov_processed_scaled_filtered.rData (model data; one row
#     per station x survey year, covariates scaled)
# notes:
#   Joins the community metrics to land cover, harvest-polygon
#   attributes and NBR metrics; keeps the survey with the greatest
#   effort per station-year; drops surveys in the year of harvest
#   and NBR records with low pixel or year-of-disturbance
#   confidence; and standardizes the covariates with scale().
#   - Converted from the notebook 4_prepareData_for_GLMM.Rmd
#     (archived). Run from these inputs, it reproduces
#     bd_cov_processed_scaled_filtered_2023-04-19.rData, the model
#     data of record, which is kept read only in
#     0_data/reference/model_data/ and checked before saving.
#   - Factor levels of SS and surveyType follow the string
#     collation (as.data.frame(stringsAsFactors = TRUE)). The 2023
#     file was built on macOS; Section 1.2 sets ICU collation so
#     the levels sort the same way on Windows.
#   - Reference (unharvested) rows have NBR_yod = NA; the filters
#     in Section 3 apply only to harvested rows.
# ---

# 1. Setup ----

## 1.1 Load packages ----
library(dplyr) # data manipulation (version: 1.1.4)
library(tidyr) # replace_na() (version: 1.3.1)
library(stringr) # column renaming (version: 1.5.1)

## 1.2 String collation ----
# Sort strings with ICU (en_US) so factor levels and aggregate()
# groups follow the order of the original macOS run on any OS
# (Windows' default collation puts ":" before "_"). Row order
# matters: the bootstrap draws harvest areas in order of first
# appearance.
icuSetCollate(locale = "en_US")

## 1.3 Paths ----
community_file <- "0_data/processed/bird/bd_community.rData"
harvest_file <- "0_data/processed/spatial/ss_xy_harvest_df.rData"
landcover_file <- "0_data/processed/gee_landcover.rData"
nbr_file <- "0_data/processed/gee_tables/finalFullTable_flag.rData"
out_file <- paste0(
  "0_data/processed/for_models/",
  "bd_cov_processed_scaled_filtered.rData"
)
reference_file <- paste0(
  "0_data/reference/model_data/",
  "bd_cov_processed_scaled_filtered_2023-04-19.rData"
)
# FALSE stops before saving if the result differs from the file of
# record; TRUE saves it anyway, with a warning.
accept_reference_mismatch <- FALSE

source("1_code/r/utils/check_against_reference.R")

## 1.4 Import data ----
load(landcover_file) # gee_landcover
gee_landcover <- gee_landcover %>%
  dplyr::rename(survey_year = srvy_yr)
load(harvest_file) # ss_xy_harvest_df
load(community_file) # bd_community
load(nbr_file) # nbr_flagData

# 2. Join and clean ----

## 2.1 Join bird and spatial data ----
# Time since harvest uses the LandTrendr year of disturbance
# (NBR_yod); the CAS-FRI year (dist_yr_1) is kept for comparison.
bd_cov <- bd_community %>%
  left_join(gee_landcover, by = c("SS", "survey_year")) %>%
  distinct() %>%
  left_join(ss_xy_harvest_df) %>%
  left_join(nbr_flagData) %>%
  mutate(sampling_intensity = MAXDUR * n_count) %>%
  rename_with(~ stringr::str_replace_all(.x, "_mean", "")) %>%
  mutate(NBR_yod = round(yod)) %>%
  mutate(ss_dst_timelag = survey_year - round(dist_yr_1, 0)) %>%
  mutate(ss_dst_timelag_nbr = survey_year - round(NBR_yod, 0)) %>%
  mutate(dist_date_dif = ss_dst_timelag_nbr - ss_dst_timelag)

## 2.2 Keep model columns ----
# One row per station-year (the survey with the greatest effort).
# dNBR_perc is RdNBR as a proportion: dNBR / pre-disturbance NBR.
# Reference rows get dNBR, RdNBR and dNBR_perc of 0 and a time
# since harvest of -1 (flagged by harvest == "n"). Surveys in the
# year of harvest are dropped, since they may predate the harvest.
nbr_cols <- c("dNBR", "RdNBR", "dNBR_perc")
bd_cov_processed <- bd_cov %>%
  dplyr::select(
    SS, HFI_ID, survey_year, YEAR, NBR_yod, ss_dst_timelag_nbr,
    MAXDUR, n_count, sampling_intensity, surveyType, richness,
    menhIndx, margIndx, shan, brill, simp, pilou, hill, nbsp,
    sing.sp, FRic, qual.FRic, FEve, FDiv, FDis, RaoQ, Broadleaf,
    Bryoids, Coniferous, Exposed_Barren_land, Herbs, Mixedwood,
    Rock_Rubble, Shrubs, Snow_Ice, Unclassified, Water, Wetland,
    "Wetland-treed", canopy_height, canopy_standard_deviation, lat,
    dist_to_edge, perimeter, area, pa_ratio, preDistMean,
    totDistb, relDistbVal, yodConf, sumConf, flag_pixels
  ) %>%
  rename(Wetland_treed = "Wetland-treed") %>%
  distinct() %>%
  group_by(SS, survey_year) %>%
  rename(c(dNBR = totDistb, RdNBR = relDistbVal)) %>%
  mutate(dNBR_perc = dNBR / preDistMean) %>%
  dplyr::select(-preDistMean) %>%
  top_n(1, sampling_intensity) %>%
  ungroup() %>%
  mutate(across(all_of(nbr_cols), ~ replace_na(., 0))) %>%
  mutate(across(ss_dst_timelag_nbr, ~ replace_na(., -1))) %>%
  mutate(harvest = ifelse(is.na(NBR_yod), "n", "y")) %>%
  filter(ss_dst_timelag_nbr != 0) %>%
  mutate(across(
    all_of(nbr_cols),
    ~ ifelse(ss_dst_timelag_nbr < 0, 0, .)
  ))
bd_cov_processed$ss_dst_timelag_nbr[
  bd_cov_processed$ss_dst_timelag_nbr < 0
] <- 0

# 3. Filter NBR records ----
# Harvested rows need a known distance to edge, a survey after the
# harvest, enough unmasked pixels (flag_pixels == "n"), a
# year-of-disturbance confidence > 3, fewer than 10 visits and
# RdNBR <= 100 %.
bd_cov_processed_filtered <- bd_cov_processed %>%
  filter(!is.na(dist_to_edge)) %>%
  filter(is.na(NBR_yod) |
    (survey_year > NBR_yod & flag_pixels == "n")) %>%
  filter(is.na(NBR_yod) | (survey_year > NBR_yod & yodConf > 3)) %>%
  filter(is.na(NBR_yod) | n_count < 10) %>%
  filter(is.na(NBR_yod) | (dNBR_perc <= 1))

# 4. Scale covariates ----
# Character columns become factors; every covariate except IDs,
# effort, responses and confidence flags is standardized. scale()
# keeps its centre and scale as attributes, which later scripts
# use to back-transform.
p1 <- bd_cov_processed_filtered
p1$dist_to_edge <- as.numeric(p1$dist_to_edge)
p2 <- as.data.frame(unclass(p1), stringsAsFactors = TRUE)
bd_cov_processed_scaled_filtered <- p2 %>%
  ungroup() %>%
  mutate(across(
    -c(
      SS:NBR_yod, MAXDUR:RaoQ, "yodConf", "sumConf",
      "flag_pixels", "harvest"
    ),
    scale
  ))

# 5. Check and save ----
# Must match the model data of record (2023-04-19) exactly.
check_against_reference(bd_cov_processed_scaled_filtered,
  reference_file,
  accept_mismatch = accept_reference_mismatch
)
dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)
save(bd_cov_processed_scaled_filtered, file = out_file)

# End of script ----
