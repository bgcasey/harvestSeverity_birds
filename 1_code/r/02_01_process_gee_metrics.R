# ---
# title: Process Google Earth Engine land-cover and NBR metrics
# author: Brendan Casey
# created: 2023-03-16 (as 3_GEE_metrics.Rmd); converted 2026-12-18
# inputs:
#   - 0_data/processed/gee_tables/gee_metrics.csv (land cover and
#     canopy metrics per station x year; exported by
#     1_code/javascript/landcover_metrics.js)
#   - 0_data/processed/gee_tables/HA_Polys_ABMI2021_20220315.csv
#     (LandTrendr NBR metrics per harvest area; exported by
#     1_code/javascript/NBR_landtrendr.js)
#   - 0_data/processed/spatial/bird/ss_xy.rData (01_01)
# outputs:
#   - 0_data/processed/gee_landcover.rData (land cover + latitude
#     per station x survey year)
#   - 0_data/processed/gee_tables/finalFullTable_flag.rData (NBR
#     metrics, confidence scores and pixel flag per harvest area)
# notes:
#   - Land cover: keeps the land-cover year that matches the survey
#     year; surveys from 2020 on use 2019, the last year available.
#   - NBR: reshapes the GEE export to one row per harvest area,
#     scores confidence (0 very low to 6 very high) from pixel
#     counts and within-polygon variability, following J. Hird's
#     ABMI harvest-recovery scheme ("JHird_ABMI_HArecovery_
#     overview&prelimStats_20191004.pdf") [citation needed], and
#     flags records with too few usable pixels (flag_pixels == "y").
#   - Converted from the notebook 3_GEE_metrics.Rmd (archived). The
#     cut-offs are unchanged; the repeated which() blocks are
#     written as rule tables. Verified 2026-12-18: both outputs
#     are identical to the 2023-03-16 files of record, which the
#     script checks before saving.
#   - The pixel filters keep >= 20 % unmasked, >= 5 unmasked and
#     >= 5 connected pixels; the notebook's comments mentioned 50 %
#     and 9 pixels, but the code (kept here) used these values.
#   - finalFullTable_flag.rData of record (2023-03-16 09:26) was
#     made with the pixel filters only. The notebook as committed
#     later that day also dropped yodConf < 4 and sumConf < 6.9
#     from the unflagged set and added a highConf column; that
#     version was never used for the model data, so it is not
#     reproduced here.
# ---

# 1. Setup ----

## 1.1 Load packages ----
library(dplyr) # data manipulation (version: 1.1.4)
library(readr) # read the land-cover export (version: 2.1.5)
library(data.table) # fread() for the NBR export (version: 1.17.8)
library(sf) # station coordinates (version: 1.1.2)

## 1.2 Paths ----
landcover_csv <- "0_data/processed/gee_tables/gee_metrics.csv"
nbr_csv <- paste0(
  "0_data/processed/gee_tables/",
  "HA_Polys_ABMI2021_20220315.csv"
)
xy_file <- "0_data/processed/spatial/bird/ss_xy.rData"
out_landcover <- "0_data/processed/gee_landcover.rData"
out_nbr <- "0_data/processed/gee_tables/finalFullTable_flag.rData"
ref_landcover <- "0_data/reference/gee/gee_landcover_2023-03-16.rData"
ref_nbr <- "0_data/reference/gee/finalFullTable_flag_2023-03-16.rData"
# FALSE stops before saving if a result differs from its file of
# record; TRUE saves it anyway, with a warning.
accept_reference_mismatch <- FALSE

source("1_code/r/utils/check_against_reference.R")

#' Assign confidence scores by interval
#'
#' Scores start at 0; each rule sets the score of values inside
#' its interval. Values outside every interval, and NA, stay 0.
#' Infinite bounds are always closed, so -Inf and Inf are scored.
#'
#' @param x numeric. Metric values.
#' @param lower,upper numeric. Interval bounds (use -Inf / Inf).
#' @param score numeric. Score for each interval.
#' @param lower_closed,upper_closed logical. Whether each bound is
#'   included; recycled. Default is [lower, upper).
#' @return numeric vector of scores, same length as x.
#'
#' @example
#' interval_score(c(0.5, 5, 50), c(-Inf, 1), c(1, Inf), c(0, 6))
#' # 0 6 6
interval_score <- function(x, lower, upper, score,
                           lower_closed = TRUE,
                           upper_closed = FALSE) {
  out <- rep(0, length(x))
  n <- length(score)
  lower_closed <- rep_len(lower_closed, n)
  upper_closed <- rep_len(upper_closed, n)
  for (i in seq_len(n)) {
    lo_in <- lower_closed[i] || is.infinite(lower[i])
    up_in <- upper_closed[i] || is.infinite(upper[i])
    above <- if (lo_in) x >= lower[i] else x > lower[i]
    below <- if (up_in) x <= upper[i] else x < upper[i]
    out[which(above & below)] <- score[i]
  }
  out
}

# 2. Land-cover metrics ----
gee_metrics <- read_csv(landcover_csv)

gee_metrics_2 <- gee_metrics %>%
  dplyr::select(-c(
    histogram, "system:time_start", ".geo", "system:index", "count"
  )) %>%
  dplyr::select(SS, 17:18, 1:7, 9:16) %>%
  dplyr::filter(landcover_yr == srvy_yr | srvy_yr >= 2020) %>%
  mutate(
    landcover_yr_2 = ifelse(srvy_yr >= 2020, 2019, landcover_yr)
  ) %>%
  filter(landcover_yr_2 == landcover_yr) %>%
  dplyr::select(-landcover_yr) %>%
  dplyr::rename(landcover_yr = landcover_yr_2)

# Add station latitude (and longitude) from the WGS 84 locations.
load(xy_file) # ss_xy
ss_xy <- ss_xy %>%
  ungroup() %>%
  dplyr::mutate(
    lon = sf::st_coordinates(.)[, 1],
    lat = sf::st_coordinates(.)[, 2]
  ) %>%
  as.data.frame() %>%
  dplyr::select(-geometry) %>%
  rename(srvy_yr = survey_year)

gee_landcover <- dplyr::left_join(
  gee_metrics_2, ss_xy,
  by = c("SS", "srvy_yr")
)
check_against_reference(gee_landcover, ref_landcover,
  accept_mismatch = accept_reference_mismatch
)
save(gee_landcover, file = out_landcover)

# 3. NBR metrics ----

## 3.1 Reshape to one row per harvest area ----
# The export has one row per harvest area (OBJECTID) x metric, with
# its mean and SD; flag columns repeat on every row.
thisDat <- fread(nbr_csv, data.table = FALSE)
OIDs <- sort(unique(thisDat$OBJECTID), decreasing = FALSE)
surv <- unique(thisDat[c(1:4)]) # survey and harvest-area IDs

metricList <- as.character(unique(thisDat$METRIC))
fullMetricCols <- list()
for (n in 1:length(metricList)) {
  meanName <- paste0(metricList[n], "_mean")
  stdevName <- paste0(metricList[n], "_stdev")
  fullMetricCols <- c(fullMetricCols, meanName, stdevName)
}

# One mean and SD column per metric, ordered by OBJECTID.
outMetTable <- data.frame("OBJECTID" = OIDs)
for (j in 1:length(metricList)) {
  colData <- subset(thisDat, METRIC == metricList[j],
    select = c("OBJECTID", "METRIC_MEAN", "METRIC_STDEV")
  )
  colData <- colData[order(colData$OBJECTID), ]
  outData <- subset(colData,
    select = c("METRIC_MEAN", "METRIC_STDEV")
  )
  metricPos <- which(fullMetricCols == paste0(metricList[j], "_mean"))
  colnames(outData) <- fullMetricCols[c(metricPos, metricPos + 1)]
  outMetTable <- cbind(outMetTable, outData)
}

# Flag columns from the first row of each OBJECTID.
flagCols <- c(
  "TOT_PIXELS", "PERC_UNMSKD", "UNMSKD_PIXELS", "MAX_CONNCTDPIX",
  "PERC_NOHARVEST", "PERC_MULTIDISTB", "PERC_OUTOFRANGE",
  "PERC_NOREGEN", "PERC_NO5REGEN", "PERC_NO10REGEN",
  "PERC_NO15REGEN", "PERC_NO20REGEN"
)
# Stored as double, as the notebook's rbind() onto a zero row did.
flagData <- thisDat[match(OIDs, thisDat[, "OBJECTID"]), flagCols]
flagData[] <- lapply(flagData, as.numeric)
rownames(flagData) <- NULL
outMetTable <- cbind(outMetTable, flagData)

outMetTable_fin <- left_join(outMetTable, surv) %>%
  dplyr::select(
    OBJECTID, HFI_ID, uniquID, YEAR,
    preDistMean_mean:PERC_NO20REGEN
  )
fullData <- outMetTable_fin[order(outMetTable_fin$OBJECTID), ]

## 3.2 Confidence scores ----
# Each score runs from 0 (very low) to 6 (very high).
confTable <- fullData[c(
  "OBJECTID", "TOT_PIXELS", "UNMSKD_PIXELS", "PERC_UNMSKD",
  "MAX_CONNCTDPIX", "yod_stdev", "lengthDistb_stdev",
  "totDistb_stdev", "totRegen_stdev", "yrTo80_stdev",
  "regen5yr_stdev"
)]

# Total pixels: <1, 1-10, 11-19, 20-29, 30-99, 100-199, >=200.
confTable$sizeConf <- interval_score(
  confTable$TOT_PIXELS,
  lower = c(-Inf, 1, 11, 20, 30, 100, 200),
  upper = c(1, 11, 20, 30, 100, 200, Inf),
  score = 0:6
)
# % unmasked: <50, then 10-point steps, and exactly 100.
confTable$availPixConf <- interval_score(
  confTable$PERC_UNMSKD,
  lower = c(-Inf, 50, 60, 70, 80, 90, 100),
  upper = c(50, 60, 70, 80, 90, 100, 100),
  score = 0:6,
  upper_closed = c(rep(FALSE, 6), TRUE)
)
# Largest connected patch: <=0, (0,2], ..., (8,10], >=11 pixels.
confTable$contgPixConf <- interval_score(
  confTable$MAX_CONNCTDPIX,
  lower = c(-Inf, 0, 2, 4, 6, 8, 11),
  upper = c(0, 2, 4, 6, 8, 10, Inf),
  score = 0:6,
  lower_closed = c(rep(FALSE, 6), TRUE),
  upper_closed = c(rep(TRUE, 6), FALSE)
)
# Within-polygon SDs: higher SD, lower confidence.
sd_score <- function(x, cuts) {
  # cuts: descending thresholds for scores 0 to 5.
  interval_score(x,
    lower = c(cuts, -Inf),
    upper = c(Inf, cuts),
    score = 0:6
  )
}
confTable$yodConf <- sd_score(
  confTable$yod_stdev, c(3, 2.5, 2, 1.5, 1, 0.5)
)
confTable$t2regenConf <- sd_score(
  confTable$lengthDistb_stdev, c(3, 2, 1.5, 1, 0.75, 0.25)
)
confTable$distbConf <- sd_score(
  confTable$totDistb_stdev, c(200, 150, 125, 115, 100, 75)
)
confTable$regenConf <- sd_score(
  confTable$totRegen_stdev, c(30, 25, 20, 15, 10, 6)
)
# Years to 80 % recovery: the 1.5-2 class scores 4 and 0.5-1.5
# scores 5 (one 1-year-wide class, as in the original scheme).
confTable$y2r80Conf <- sd_score(
  confTable$yrTo80_stdev, c(3.5, 3, 2.5, 2, 1.5, 0.5)
)
confTable$reg5yrConf <- sd_score(
  confTable$regen5yr_stdev, c(30, 25, 20, 15, 10, 5)
)

conf_cols <- c(
  "sizeConf", "availPixConf", "contgPixConf", "yodConf",
  "t2regenConf", "distbConf", "regenConf", "y2r80Conf",
  "reg5yrConf"
)
confTable$sumConf <- apply(confTable[, conf_cols], 1, sum)

fullData <- fullData[order(fullData$OBJECTID), ]
confTable <- confTable[order(confTable$OBJECTID), ]
finalFullTable <- cbind(
  fullData,
  confTable[c(conf_cols, "sumConf")]
)

## 3.3 Flag records with too few usable pixels ----
# Harvest areas with < 20 % unmasked pixels, < 5 unmasked pixels
# or a largest connected patch < 5 pixels get flag_pixels == "y".
# Confidence scores are not used here: 02_02 drops harvested rows
# with yodConf <= 3.
cleanData <- finalFullTable
cleanData <- cleanData[which(cleanData$PERC_UNMSKD >= 20), ]
cleanData <- cleanData[which(cleanData$UNMSKD_PIXELS >= 5), ]
cleanData <- cleanData[which(cleanData$MAX_CONNCTDPIX >= 5), ]

flagged <- anti_join(finalFullTable, cleanData,
  by = c("OBJECTID", "HFI_ID", "YEAR")
) %>%
  mutate(flag_pixels = "y")
cleanData$flag_pixels <- "n"

nbr_flagData <- rbind(cleanData, flagged)
check_against_reference(nbr_flagData, ref_nbr,
  accept_mismatch = accept_reference_mismatch
)
save(nbr_flagData, file = out_nbr)

# End of script ----
