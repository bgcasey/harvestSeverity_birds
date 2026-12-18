# ---
# title: Process harvest polygons and join them to survey stations
# author: Brendan Casey
# created: 2023-02-09
# inputs:
#   - 0_data/external/casfri/alberta_geo.gdb (CAS-FRI polygons,
#     layer alberta_geo) and alberta_dst.csv (CAS-FRI disturbance
#     table); only when build_polygons is TRUE
#   - 0_data/external/hfi_2019/HFI_2019_v2.gdb (ABMI Wall-to-Wall
#     Human Footprint Inventory 2019, layer
#     o18_HarvestAreas_HFI_2019); only when build_polygons is TRUE
#   - 0_data/processed/spatial/bird/ss_xy.rData (01_01)
# outputs:
#   - 0_data/processed/spatial/harvest/casfri_harvest.shp (CAS-FRI
#     clearcut and partial-cut polygons)
#   - 0_data/processed/spatial/harvest/
#     o18_HarvestAreas_HFI_2019_noHoles.shp (repaired HFI harvest
#     areas, holes removed)
#   - 0_data/processed/spatial/harvest/
#     o18_HarvestAreas_HFI_2019_buff_neg30_surveyed_simp_20220315.shp
#     (surveyed harvest areas, -30 m buffer, simplified; uploaded to
#     Earth Engine for 1_code/javascript/NBR_landtrendr.js)
#   - 0_data/processed/spatial/ss_xy_harvest_df.rData (CAS-FRI and
#     HFI attributes, distance to edge and perimeter-area ratio per
#     station x survey year)
# notes:
#   Builds CAS-FRI clearcut and partial-cut polygons and repaired
#   HFI harvest areas, then attaches harvest attributes, distance to
#   edge and perimeter-area ratio to each station-year.
#   - The raw geodatabases are licensed provincial data and are not
#     in the repository. With build_polygons = FALSE (default),
#     Sections 2-3 are skipped and Section 4 uses the processed
#     polygons in 0_data/processed/spatial/harvest/.
#   - Section 5 compares the result with the file of record in
#     0_data/reference/harvest/ and stops on any difference unless
#     accept_reference_mismatch = TRUE. Current sf/GEOS versions
#     break distance-0 ties in st_nearest_feature() differently for
#     stations inside overlapping HFI polygons, changing
#     dist_to_edge at 3 stations, so the check stops and the file
#     of record is kept.
#   - The "_20220315" file name matches the Earth Engine asset and
#     its export (HA_Polys_ABMI2021_20220315.csv).
# ---

# 1. Setup ----

## 1.1 Load packages ----
library(dplyr) # data manipulation (version: 1.1.4)
library(sf) # vector processing (version: 1.1.2)
# nngeo (version: 0.4.8) is called as nngeo::st_remove_holes() in
# Section 3, only when the polygons are rebuilt.

## 1.2 Paths and run controls ----
casfri_gdb <- "0_data/external/casfri/alberta_geo.gdb"
casfri_dst_csv <- "0_data/external/casfri/alberta_dst.csv"
hfi_gdb <- "0_data/external/hfi_2019/HFI_2019_v2.gdb"
xy_file <- "0_data/processed/spatial/bird/ss_xy.rData"
harvest_dir <- "0_data/processed/spatial/harvest"
casfri_shp <- file.path(harvest_dir, "casfri_harvest.shp")
hfi_shp <- file.path(
  harvest_dir, "o18_HarvestAreas_HFI_2019_noHoles.shp"
)
gee_shp <- file.path(
  harvest_dir,
  "o18_HarvestAreas_HFI_2019_buff_neg30_surveyed_simp_20220315.shp"
)
out_file <- "0_data/processed/spatial/ss_xy_harvest_df.rData"

reference_file <- paste0(
  "0_data/reference/harvest/",
  "ss_xy_harvest_df_2023-03-16.rData"
)

# TRUE rebuilds the polygons from the raw geodatabases.
build_polygons <- FALSE
# FALSE stops before saving if the result differs from the file of
# record (see notes); TRUE saves it anyway, with a warning.
accept_reference_mismatch <- FALSE

source("1_code/r/utils/check_against_reference.R")

dir.create(harvest_dir, showWarnings = FALSE, recursive = TRUE)

# 2. CAS-FRI harvest polygons ----
# Keep CAS-FRI polygons whose first disturbance is a clearcut (CO)
# or partial cut (PC).
if (build_polygons) {
  casfri <- st_read(casfri_gdb, layer = "alberta_geo") %>%
    dplyr::select(cas_id)
  cas_dst <- read.csv(casfri_dst_csv)
  cas_dst_2 <- cas_dst %>%
    dplyr::filter(dist_1 == "CO" | dist_1 == "PC")
  casfri_harvest <- casfri %>%
    inner_join(cas_dst_2, by = "cas_id")
  st_write(casfri_harvest, casfri_shp, delete_dsn = TRUE)
}

# 3. HFI harvest polygons ----
# Repair geometries and remove holes ("doughnut" polygons); then,
# for Earth Engine, buffer by -30 m to limit edge pixels, keep
# surveyed polygons and simplify with a 5 m tolerance.
if (build_polygons) {
  abmi <- st_read(hfi_gdb, layer = "o18_HarvestAreas_HFI_2019")
  abmi$uniqueID <- 1:nrow(abmi)
  # Multisurface geometries are not supported downstream.
  abmi <- st_cast(abmi, "MULTIPOLYGON")
  abmi_2 <- st_make_valid(abmi)
  abmi_3 <- nngeo::st_remove_holes(abmi_2)
  st_write(abmi_3, hfi_shp, delete_dsn = TRUE)

  abmi_buff <- st_buffer(abmi_3, dist = -30)
  abmi_buff <- st_cast(abmi_buff, "MULTIPOLYGON")

  load(xy_file) # ss_xy
  ss_xy <- st_transform(ss_xy, crs = 3400)
  surveyed <- st_filter(abmi_buff, ss_xy)
  surveyed_2 <- st_simplify(surveyed, dTolerance = 5)
  st_write(surveyed_2, gee_shp, delete_dsn = TRUE)
}

# 4. Join harvest polygons to stations ----

## 4.1 Import ----
casfri_harvest <- st_read(casfri_shp)
abmi_harvest <- st_read(hfi_shp)
load(xy_file) # ss_xy
casfri_harvest <- st_transform(casfri_harvest, crs = 3400)
ss_xy <- st_transform(ss_xy, crs = 3400)

## 4.2 Distance to the nearest harvest edge ----
# Distance from each station to the boundary of its nearest HFI
# harvest polygon.
pb <- st_boundary(abmi_harvest)
nearest <- st_nearest_feature(ss_xy, abmi_harvest)
dist <- st_distance(ss_xy, pb[nearest, ], by_element = TRUE)
bd_xy_edge <- cbind(ss_xy, st_drop_geometry(pb)[nearest, ])
bd_xy_edge$dist_to_edge <- dist
bd_xy_edge <- bd_xy_edge %>%
  as.data.frame() %>%
  dplyr::select(survey_year, SS, HFI_ID, dist_to_edge)

## 4.3 Perimeter-area ratio ----
abmi_paRatio <- abmi_harvest %>%
  mutate(
    perimeter = st_length(st_cast(geometry, "MULTILINESTRING"))
  ) %>%
  mutate(area = st_area(geometry)) %>%
  mutate(pa_ratio = perimeter / area)

## 4.4 Join ----
# Stations inside a CAS-FRI or HFI harvest polygon get its
# attributes; stations in neither are dropped here and later become
# reference sites. CAS-FRI years of -1111 mean "unknown".
ss_xy_harvest <- st_join(ss_xy, casfri_harvest) %>%
  st_join(abmi_paRatio) %>%
  dplyr::filter(!is.na(cas_id) | !is.na(HFI_ID))

bd_xy_edge2 <- bd_xy_edge %>%
  dplyr::select(SS, dist_to_edge) %>%
  distinct()

ss_xy_harvest_df <- ss_xy_harvest %>%
  dplyr::select(c(
    "SS", "survey_year", "cas_id", "dist_1", "dst_y_1",
    "dst_xt_p_1", "dist_2", "dst_y_2", "dst_xt_p_2", "HFI_ID",
    "uniquID", "YEAR", "Mdfr_Yr", "perimeter", "area", "pa_ratio"
  )) %>%
  dplyr::mutate(dst_y_2 = replace(dst_y_2, dst_y_2 == -1111, NA)) %>%
  dplyr::mutate(dist_1_2_diff = dst_y_2 - dst_y_1) %>%
  dplyr::rename(c(
    dist_yr_1 = dst_y_1, dist_yr_2 = dst_y_2,
    dist_ext_upper_1 = dst_xt_p_1, dist_ext_upper_2 = dst_xt_p_2
  )) %>%
  as.data.frame() %>%
  left_join(bd_xy_edge2, by = c("SS")) %>%
  dplyr::select(c(
    "SS", "survey_year", "dist_to_edge", "cas_id", "dist_1",
    "dist_yr_1", "dist_ext_upper_1", "dist_2", "dist_yr_2",
    "dist_ext_upper_2", "dist_1_2_diff", "HFI_ID", "uniquID",
    "YEAR", "Mdfr_Yr", "perimeter", "area", "pa_ratio"
  )) %>%
  mutate(perimeter = as.numeric(perimeter)) %>%
  mutate(area = as.numeric(area)) %>%
  mutate(pa_ratio = perimeter / area)

# 5. Check and save ----
check_against_reference(ss_xy_harvest_df, reference_file,
  accept_mismatch = accept_reference_mismatch
)
save(ss_xy_harvest_df, file = out_file)

# End of script ----
