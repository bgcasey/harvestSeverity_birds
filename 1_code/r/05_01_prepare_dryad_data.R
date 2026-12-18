# ---
# title: Build the anonymized Dryad dataset for the CJFR revision
# author: Brendan Casey
# created: 2026-12-16
# inputs:
#   - 0_data/processed/for_models/
#     bd_cov_processed_scaled_filtered.rData
#     (modelling data; one row per station x survey year)
#   - 0_data/processed/spatial/bird/ss_xy.rData (station locations)
#   - 0_data/external/natural_regions_subregions_of_alberta/
#     natural_regions_subregions_of_alberta.shp
# outputs:
#   - 5_dryad/model_data.csv (anonymized, model-ready; for Dryad)
#   - 2_pipeline/dryad/id_key_<date>.csv (original <-> anonymized
#     IDs; private, never shared)
#   - 2_pipeline/dryad/scaling_constants_<date>.csv (scale()
#     centre and scale of each standardized predictor)
# notes:
#   - Not part of the Dryad package: it reads private data
#     (station coordinates, original IDs). It applies the cleaning
#     steps of 04_01_apriori_models_pipeline.R Sections 1.3-1.4
#     and the complete-case rule of prep_data_apriori(), so the
#     shared CSV holds exactly the v2 modelling rows.
#   - Row order is kept as in the source data. The bootstrap and the
#     grouped CV draw harvest areas from unique() in order of first
#     appearance, so the same order and seeds give the same
#     resamples and folds as the pipeline.
#   - Harvest-area IDs (HFI_ID, random GUIDs) are replaced with
#     zero-padded labels numbered in the sorted order of the GUIDs.
#     lme4 orders random-effect levels by sorting their labels, so
#     the new labels give the same level order as the originals;
#     for the poorly identified FRic and FEve fits, a different
#     order sends the optimizer to a different solution. The rank
#     of a random GUID carries no identifying information.
#   - Site IDs (SS, not a model term) are replaced with labels
#     numbered by first appearance in row order.
#   - Scaled predictors (including lat) are exported unrounded as
#     z-scores; no longitude or other coordinate is exported.
#   - The private ID key and scaling constants go to 2_pipeline/,
#     which is gitignored.
# ---

# 1. Setup ----

## 1.1 Load packages ----
library(dplyr) # data manipulation (version: 1.1.4)
library(sf) # natural-region spatial join (version: 1.1.2)
# readr (version: 2.1.5) is called as readr::write_csv(), which
# writes the shortest decimal that reads back to the same double.

## 1.2 Paths ----
data_file <- file.path(
  "0_data", "processed", "for_models",
  "bd_cov_processed_scaled_filtered.rData"
)
xy_file <- "0_data/processed/spatial/bird/ss_xy.rData"
regions_file <- paste0(
  "0_data/external/natural_regions_subregions_of_alberta/",
  "natural_regions_subregions_of_alberta.shp"
)
dryad_dir <- "5_dryad"
key_dir <- file.path("2_pipeline", "dryad")
stopifnot(
  file.exists(data_file), file.exists(xy_file),
  file.exists(regions_file)
)
dir.create(dryad_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(key_dir, showWarnings = FALSE, recursive = TRUE)

## 1.3 Import data ----
# Same object and count filter as 04_01_apriori_models_pipeline.R 1.3;
# n_count is visits per station-year.
load(data_file) # bd_cov_processed_scaled_filtered
data <- bd_cov_processed_scaled_filtered %>%
  filter(n_count <= 5)
cat("rows after n_count <= 5:", nrow(data), "\n")

# 2. Restrict to Boreal and Foothills ----
# Copied from 04_01_apriori_models_pipeline.R 1.4: a station is
# kept only if it falls wholly inside the study regions.
study_regions <- c("Boreal", "Foothills")
xy_env <- new.env()
load(xy_file, envir = xy_env) # ss_xy
nat_regions <- sf::st_read(regions_file, quiet = TRUE)
station_keep <- xy_env$ss_xy %>%
  ungroup() %>%
  distinct(SS, geometry) %>%
  filter(SS %in% data$SS) %>%
  sf::st_transform(sf::st_crs(nat_regions)) %>%
  sf::st_join(nat_regions["NRNAME"]) %>%
  sf::st_drop_geometry() %>%
  distinct(SS, region = NRNAME) %>%
  group_by(SS) %>%
  summarise(
    keep = all(!is.na(region) & region %in% study_regions),
    .groups = "drop"
  )
data <- data %>%
  filter(SS %in% station_keep$SS[station_keep$keep])
cat("rows after region filter:", nrow(data), "\n")
rm(xy_env)

# 3. Modelling rows ----
# The pipeline's prep_data() drops rows without a harvest area, and
# prep_data_apriori() keeps complete cases on every candidate
# variable. Response-specific filters (missing values, Gamma
# positivity) are left to the analysis script.
scaled_vars <- c(
  "ss_dst_timelag_nbr", "dNBR_perc", "Coniferous", "Mixedwood",
  "Exposed_Barren_land", "Water", "canopy_standard_deviation",
  "Shrubs", "Herbs", "lat", "dist_to_edge"
)
candidate_vars <- c(
  scaled_vars, "sampling_intensity", "HFI_ID", "survey_year"
)
data <- data %>%
  filter(!is.na(area)) %>%
  tidyr::drop_na(all_of(candidate_vars))
cat("rows after area and complete-case filters:", nrow(data), "\n")
# 03_02_methods_descriptives.R reports 2,964 v2 station-years.
stopifnot(nrow(data) == 2964)

## 3.1 Scaling constants ----
# Every predictor was standardized with scale() on the full data
# before filtering; the attributes give the back-transformation.
scaling <- tibble(
  column = scaled_vars,
  center = vapply(scaled_vars, function(v) {
    as.numeric(attr(data[[v]], "scaled:center"))
  }, numeric(1)),
  scale = vapply(scaled_vars, function(v) {
    as.numeric(attr(data[[v]], "scaled:scale"))
  }, numeric(1))
)
stopifnot(!anyNA(scaling$center), !anyNA(scaling$scale))
print(as.data.frame(scaling), digits = 6)

# 4. Anonymize identifiers ----
# Harvest labels follow the sorted GUIDs, so they sort (and so
# enter lme4) in the original level order; zero-padding keeps that
# true for the bootstrap's "<label>_bs<i>" relabels. Every GUID has
# the same length, so those relabels sort the same way as before.
# Site labels follow first appearance in row order.
make_key <- function(ids, prefix) {
  setNames(
    sprintf("%s_%04d", prefix, seq_along(ids)),
    ids
  )
}
hfi_ids <- as.character(data$HFI_ID)
stopifnot(length(unique(nchar(hfi_ids))) == 1)
harvest_key <- make_key(sort(unique(hfi_ids)), "harvest")
site_key <- make_key(unique(as.character(data$SS)), "site")

# The source column `harvest` (y/n) becomes `harvested`, so the
# anonymized harvest-area ID can take the name `harvest`.
model_data <- data %>%
  rename(harvested = harvest) %>%
  transmute(
    harvest = unname(harvest_key[as.character(HFI_ID)]),
    site = unname(site_key[as.character(SS)]),
    survey_year = as.integer(survey_year),
    harvested,
    richness, shan, FRic, FEve, FDiv, FDis,
    across(all_of(scaled_vars), as.numeric),
    sampling_intensity = as.numeric(sampling_intensity)
  )

## 4.1 Checks ----
# The anonymized grouping must match the original one-to-one, and
# no original identifier may survive in the shared table.
stopifnot(
  n_distinct(model_data$harvest) == n_distinct(data$HFI_ID),
  n_distinct(model_data$site) == n_distinct(data$SS),
  n_distinct(paste(model_data$harvest, model_data$survey_year)) ==
    n_distinct(paste(data$HFI_ID, data$survey_year)),
  identical(
    match(model_data$harvest, unique(model_data$harvest)),
    match(hfi_ids, unique(hfi_ids))
  ),
  # Labels must sort in the same order as the original IDs, as
  # factor levels do.
  identical(
    match(model_data$harvest, sort(unique(model_data$harvest))),
    match(hfi_ids, levels(droplevels(data$HFI_ID)))
  ),
  !any(as.character(data$SS) %in% unlist(model_data)),
  all(model_data$harvested %in% c("y", "n"))
)

# 5. Write outputs ----
# Full precision, so refits match the pipeline's fits exactly.
readr::write_csv(model_data, file.path(dryad_dir, "model_data.csv"),
  na = "NA"
)
# Every value must read back exactly (integers may come back as
# integer rather than double, which is not a change in value).
reread <- read.csv(file.path(dryad_dir, "model_data.csv"))
stopifnot(
  identical(names(reread), names(model_data)),
  all(vapply(names(model_data), function(v) {
    a <- model_data[[v]]
    b <- reread[[v]]
    if (is.numeric(a)) {
      identical(is.na(a), is.na(b)) &&
        all(as.numeric(a) == as.numeric(b), na.rm = TRUE)
    } else {
      identical(as.character(a), as.character(b))
    }
  }, logical(1)))
)
id_key <- bind_rows(
  tibble(
    type = "harvest", original = names(harvest_key),
    anonymized = unname(harvest_key)
  ),
  tibble(
    type = "site", original = names(site_key),
    anonymized = unname(site_key)
  )
)
write.csv(id_key,
  file.path(key_dir, paste0("id_key_", Sys.Date(), ".csv")),
  row.names = FALSE
)
write.csv(scaling,
  file.path(
    key_dir, paste0("scaling_constants_", Sys.Date(), ".csv")
  ),
  row.names = FALSE
)

## 5.1 Summary for the README ----
# Counts and ranges quoted in 5_dryad/README.md.
cat("\nrows:", nrow(model_data), " columns:", ncol(model_data), "\n")
cat("harvest areas:", n_distinct(model_data$harvest), "\n")
cat("sites:", n_distinct(model_data$site), "\n")
cat("harvested rows:\n")
print(table(model_data$harvested))
cat("missing values per column:\n")
print(colSums(is.na(model_data)))
cat(
  "shan == 0:", sum(model_data$shan == 0, na.rm = TRUE),
  " FDis == 0:", sum(model_data$FDis == 0, na.rm = TRUE), "\n"
)
cat("ranges:\n")
num_cols <- names(model_data)[vapply(model_data, is.numeric, TRUE)]
print(t(vapply(num_cols, function(v) {
  range(model_data[[v]], na.rm = TRUE)
}, numeric(2))), digits = 4)

# End of script ----
