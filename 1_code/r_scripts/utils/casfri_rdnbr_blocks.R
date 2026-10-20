#' Build harvest-area table of RdNBR and CAS-FRI class
#'
#' Pairs each harvest area (HFI_ID) in the model subset with its
#' RdNBR, LandTrendr year of disturbance, CAS-FRI harvest-intensity
#' class and CAS-FRI disturbance year. Shared by
#' casfri_rdnbr_calibration.R and casfri_rdnbr_retention_test.R so
#' both use identical calibration data.
#'
#' Steps: (1) harvested station-years in the model subset
#' (n_count <= max_counts) with RdNBR back-transformed to percent;
#' (2) restricted to study_regions; (3) joined to the most intense
#' intersecting CAS-FRI polygon; (4) collapsed to harvest areas
#' (median RdNBR, modal class); (5) flagged as year-matched when
#' |NBR_yod - CAS-FRI year| <= year_tol.
#'
#' @param bd_cov data.frame. bd_cov_processed_scaled_filtered, with
#'   scaled dNBR_perc carrying "scaled:center"/"scaled:scale".
#' @param harvest_df sf. ss_xy_harvest_df (CAS-FRI attributes).
#' @param xy sf. ss_xy station locations.
#' @param regions sf. Natural regions with an NRNAME column.
#' @param casfri_classes named character. Upper bound of CAS-FRI
#'   disturbance extent -> class label.
#' @param max_counts numeric. Maximum n_count kept (model filter).
#' @param study_regions character. Natural regions to keep.
#' @param year_tol numeric. Max year difference for a matched pair.
#' @return data.frame, one row per harvest area: HFI_ID, region,
#'   rdnbr_pct, nbr_yod, casfri_class, casfri_year, year_diff,
#'   year_match.
#'
#' @example
#' blocks <- build_casfri_rdnbr_blocks(
#'   bd_cov_processed_scaled_filtered, ss_xy_harvest_df, ss_xy,
#'   nat_regions, casfri_classes
#' )
build_casfri_rdnbr_blocks <- function(bd_cov, harvest_df, xy,
                                      regions, casfri_classes,
                                      max_counts = 5,
                                      study_regions = c("Boreal",
                                                        "Foothills"),
                                      year_tol = 1) {
  # Step 1: harvested station-years, RdNBR back on the % scale
  rdnbr_scale <- attr(bd_cov$dNBR_perc, "scaled:scale")
  rdnbr_center <- attr(bd_cov$dNBR_perc, "scaled:center")
  stopifnot(!is.null(rdnbr_scale), !is.null(rdnbr_center))

  harvested <- bd_cov %>%
    ungroup() %>%
    filter(n_count <= max_counts, !is.na(area), harvest == "y") %>%
    mutate(
      rdnbr_pct = 100 *
        (as.numeric(dNBR_perc) * rdnbr_scale + rdnbr_center),
      nbr_yod = as.numeric(NBR_yod)
    ) %>%
    dplyr::select(SS, HFI_ID, survey_year, rdnbr_pct, nbr_yod)

  # Step 2: restrict to study regions
  station_region <- xy %>%
    ungroup() %>%
    distinct(SS, geometry) %>%
    filter(SS %in% harvested$SS) %>%
    st_transform(st_crs(regions)) %>%
    st_join(regions["NRNAME"]) %>%
    st_drop_geometry() %>%
    distinct(SS, region = NRNAME)

  harvested <- harvested %>%
    left_join(station_region, by = "SS") %>%
    filter(region %in% study_regions)

  # Step 3: attach CAS-FRI class and year. Several CAS-FRI polygons
  # can intersect one station-year; keep the most intense.
  casfri <- harvest_df %>%
    st_drop_geometry() %>%
    as.data.frame() %>%
    filter(!is.na(dist_ext_upper_1)) %>%
    group_by(SS, survey_year, HFI_ID) %>%
    slice_max(dist_ext_upper_1, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    transmute(
      SS, survey_year, HFI_ID,
      casfri_class = unname(
        casfri_classes[as.character(dist_ext_upper_1)]
      ),
      casfri_year = if_else(dist_yr_1 > 0, dist_yr_1, NA_real_)
    )

  n_rows <- nrow(harvested)
  harvested <- harvested %>%
    left_join(casfri, by = c("SS", "survey_year", "HFI_ID"))
  stopifnot(nrow(harvested) == n_rows)

  # Step 4: collapse to harvest areas (RdNBR is a per-polygon value)
  mode_value <- function(x) {
    x <- x[!is.na(x)]
    if (length(x) == 0) return(NA)
    names(sort(table(x), decreasing = TRUE))[1]
  }

  blocks <- harvested %>%
    group_by(HFI_ID) %>%
    summarise(
      region = mode_value(region),
      rdnbr_pct = median(rdnbr_pct),
      nbr_yod = median(nbr_yod),
      casfri_class = mode_value(casfri_class),
      casfri_year = suppressWarnings(
        as.numeric(mode_value(casfri_year))
      ),
      .groups = "drop"
    ) %>%
    # Step 5: flag pairs describing the same harvest event
    mutate(
      year_diff = nbr_yod - casfri_year,
      year_match = !is.na(year_diff) & abs(year_diff) <= year_tol
    )

  return(blocks)
}
