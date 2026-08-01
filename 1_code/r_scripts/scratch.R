# ABMI NBR

abmi_nbr <- st_read(
  "0_data/external/ABMI_HarvAreaSpecRegn2019_v1/ABMI_HarvestArea_SpectralRegeneration_2019_v1.shp"
)


bd_xy <- bd[1:3]
bd_xy <- distinct(bd_xy)

bd_xy_sf <- st_as_sf(bd_xy, coords = c("x", "y"), crs = 4326)

bd_xy_sf_tr <- st_transform(bd_xy_sf, st_crs(abmi_nbr))

bd_xy_cas <- st_join(bd_xy_sf_tr, abmi_nbr)

bd_filter <- bd_xy_cas %>%
  filter(YEAR > hrvYr_m & hrvYr_m > 0) %>%
  na.omit()

nrow(as.data.frame(unique(bd_cov_f$SS)))


bd_abmi <- left_join(bd_filter, bird_response_variables) %>%
  mutate(dNBR_perc = nbrDstb_m / preNBR_m)


load(
  "0_data/manual/for_models/bd_cov_processed_scaled_filtered_2023-04-19.rData"
)
data <- bd_cov_processed_scaled_filtered %>% filter(n_count <= 5)

# Keep only rows used in modelling (used by at least one model): complete
# modelling predictors, non-missing `area`, and at least one available response.
# `!is.na(area)` mirrors every response's data prep in 5_GLMMs.Rmd. This retains
# the 246 species-poor sites where the functional indices (FRic/FEve/FDiv) are
# NA, because the taxonomic and dispersion models still used those rows.
model_predictors <- c(
  "ss_dst_timelag_nbr",
  "dNBR_perc",
  "dist_to_edge",
  "Coniferous",
  "Exposed_Barren_land",
  "Herbs",
  "Mixedwood",
  "Shrubs",
  "Water",
  "canopy_standard_deviation",
  "lat",
  "sampling_intensity"
)
model_responses <- c("richness", "shan", "FRic", "FEve", "FDiv", "FDis")

keep <- complete.cases(as.data.frame(data)[, model_predictors]) &
  !is.na(as.numeric(data$area)) &
  rowSums(!is.na(as.data.frame(data)[, model_responses])) > 0
cat(sum(!keep), "rows removed;", sum(keep), "retained\n")
data <- data[keep, ]

# Anonymize the site (SS) and harvest-block (HFI_ID) identifiers with generic
# labels (site_1..site_n, harvest_1..harvest_m), one label per unique original
# value, so grouping structure is preserved without exposing real IDs.
data$site <- paste0("site_", as.integer(factor(data$SS)))
data$harvest <- paste0("harvest_", as.integer(factor(data$HFI_ID)))

# Keep only columns used in the models: the anonymized grouping identifiers
# (harvest block, site, survey year -> the random effects) plus the six
# responses and the fixed-effect predictors. `lat` was a model predictor but is
# omitted here to reduce re-identification risk (latitude localizes sites); it
# stays in the row filter above (it is complete, so this does not drop rows).
model_cols <- c(
  "harvest", "site", "survey_year", model_responses,
  setdiff(model_predictors, "lat")
)
data <- data[, model_cols]

# Export as CSV. The scaled predictors are stored as one-column matrices
# (from scale()); coerce them to plain numeric vectors so the CSV is flat.
data_out <- data
data_out[] <- lapply(data_out, function(x) {
  if (is.matrix(x)) as.numeric(x) else x
})
write.csv(
  data_out,
  file = "0_data/manual/for_models/model_data.csv",
  row.names = FALSE
)
