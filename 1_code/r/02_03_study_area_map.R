# ---
# title: Study area map with inset harvest blocks (Figure 1)
# author: Brendan Casey
# created: 2026-10-02
# inputs:
#   - 0_data/processed/spatial/bird/ss_xy.rData (station locations)
#   - 0_data/processed/for_models/
#       bd_cov_processed_scaled_filtered.rData
#       (modelled stations; supplies survey method)
#   - 0_data/processed/spatial/harvest/
#       o18_HarvestAreas_HFI_2019_noHoles.shp (harvest polygons)
#   - 0_data/external/natural_regions_subregions_of_alberta/
#       natural_regions_subregions_of_alberta.shp
#   - 0_data/external/hillshade.tif (optional). If absent, a
#     hillshade is derived from an elevatr DEM (z = 6) and cached at
#     2_pipeline/hillshade_alberta.tif.
#   - Esri World Imagery tiles (downloaded by maptiles, cached in
#     2_pipeline/tile_cache/)
# outputs:
#   - 3_output/v2/maps/study_area_map.png
# notes:
#   Replaces the tmap v3 / read_osm figure code in
#   the original data-prep notebook (archived), which no longer
#   runs under tmap >= 4 and required the OpenStreetMap package.
#   Changes made in response to reviewer comments 15 and 37:
#   - Main map is panel A; insets are panels B-E, and the callout
#     labels on the main map use the same letters.
#   - Stations are small semi-transparent filled points, so dense
#     areas read as density rather than merged black crosses.
#   - Survey method (ARU vs human point count) is shown by colour and
#     shape in the main map and insets, and appears in the legend.
#   - Inset locations are marked on the main map by open callout
#     boxes, distinct from the station symbols.
#   - Insets are chosen by station ID (not by hclust cluster number,
#     which changes with row order). The previous figure showed the
#     same Foothills block (RETNO-1-6) in both panels A and D, so the
#     Boreal Calling Lake inset labelled "A" on the main map never
#     appeared. Insets B and D keep the original locations and
#     extents; C (ABCAWAWEST:122:3) and E (Calling Lake) are Boreal,
#     giving two Boreal and two Foothills insets (reviewer 15d).
#   Layout follows the original figure: hillshaded natural regions,
#   location letters, graticule labels without grid lines, a plain
#   tick scale bar, and insets with outlined harvest blocks and
#   small projected coordinate labels. Colours depart from the
#   original (Dark2 regions, red labels and outlines) to be
#   colour-blind safe; see 1.2.
#   The main map shows only stations in the Boreal and Foothills
#   regions (2.4); analysed stations elsewhere are not plotted.
#   The Alberta outline is the dissolved natural-regions layer, so no
#   separate provincial boundary file is needed.
# ---

# 1. Setup ----

## 1.1 Load packages ----
library(dplyr) # data manipulation (version: 1.1.4)
library(sf) # vector spatial data (version: 1.1.2)
library(terra) # imagery and hillshade rasters (version: 1.9.46)
library(maptiles) # satellite imagery tiles (version: 0.10.0)
library(ggplot2) # plotting (version: 3.5+)
library(tidyterra) # plotting SpatRasters in ggplot (version: 0.7.2)
library(ggspatial) # scale bars (version: 1.1.9)
library(ggnewscale) # second fill scale for hillshade (version: 0.5.1)
library(elevatr) # DEM for hillshade if no file (version: 0.99.0)
library(cowplot) # place main map and insets (version: 1.1.3)

## 1.2 Parameters ----
# Insets: one row per panel, lettered B-E in row order. Each is
# defined by its focal station(s); the inset frames the harvest
# blocks containing them. B and D are the original figure's insets
# B and D; C is a northern Boreal block that replaces the original
# C (RETNO-1-12, Foothills) to balance regions; E is the Boreal
# Calling Lake block that the original inset A was meant to show
# (the original A was a duplicate of D). label_dx /
# label_dy offset the callout letter from its box on the main map
# (m), to keep letters clear of dense station clusters.
inset_spec <- tibble::tribble(
  ~focal_ss,                                ~region,
  ~label_dx, ~label_dy,
  "RETNO-3-3",                              "Foothills",
  30000, 0,
  "ABCAWAWEST:122:3",                       "Boreal",
  -30000, 0,
  c("RETNO-1-6", "RETNO-1-7", "RETNO-1-9"), "Foothills",
  -30000, 0,
  "CL:F-001-2:1",                           "Boreal",
  -30000, 0
) %>%
  mutate(panel = LETTERS[2:(n() + 1)])

# Map colours, chosen to be colour-blind safe. Each was checked by
# simulating deuteranopia, protanopia and tritanopia
# (colorspace::deutan/protan/tritan) and comparing CIEDE2000
# differences (farver).
# - Natural regions: Okabe-Ito colour-blind palette
#   (ggthemes::colorblind_pal), lightened 15% towards white, minus
#   black (used for stations). The assignment was searched to keep
#   Boreal vs Foothills apart (dE2000 >= 19.9 in all simulations;
#   they differ on the blue-yellow axis, which red-green colour
#   blindness preserves) while keeping the regions with stations
#   dark enough (L* <= 82) for white symbols. Min pairwise dE2000 is
#   9.7, between regions that barely touch (e.g. Foothills vs
#   Grassland under deuteranopia). Fills are opaque so legend keys
#   match the map; the hillshade is drawn over them.
# - Stations are achromatic, so they cannot be confused under any
#   colour vision: black circles with a white outline (human) and
#   white triangles with a black outline (ARU). Fills of regions with
#   stations are mid-light (L* 53-75), so both read. Shape is a
#   redundant cue.
# - Callout boxes and letters are black. Harvest outlines on the
#   imagery are tangerine. Tested against colours clustered from the
#   inset imagery, pure red fell to dE2000 12.7 under protanopia
#   (protanopes see red as dark, like forest); tangerine stays
#   >= 18.9 in all simulations, close to the best orange (20.0)
#   while staying at the red end of the range.
region_fill <- c(
  "Boreal" = "#26AD88", # bluish green
  "Foothills" = "#EAAD26", # orange
  "Rocky Mountain" = "#2687BE", # blue
  "Canadian Shield" = "#DB7626", # vermillion
  "Grassland" = "#F2E85E", # yellow
  "Parkland" = "#D48DB4" # reddish purple
)
hillshade_alpha <- 0.3 # hillshade overlay on the region fills
method_col <- c("ARU" = "white", "Human" = "black")
method_outline <- c("ARU" = "black", "Human" = "white")
method_shape <- c("ARU" = 24, "Human" = 21)
method_lab <- c(
  "ARU" = "Autonomous recording unit",
  "Human" = "Human point count"
)
callout_col <- "black" # main-map callout boxes and letters
harvest_col <- "#FF6A00" # inset harvest-block outlines

callout_side <- 25000 # main-map callout box side (m)
# Inset side = inset_pad x mean side of the focal blocks' bounding
# box, as in the original figure (buffer of 0.75 x mean side).
inset_pad <- 1.5
tile_zoom <- 16 # imagery zoom level for insets

# Fixed name: the manuscript and its build script read this file.
out_file <- file.path("3_output", "v2", "maps", "study_area_map.png")
hillshade_path <- "0_data/external/hillshade.tif"
hillshade_cache <- "2_pipeline/hillshade_alberta.tif"

## 1.3 Import data ----
# Station locations (all surveys) and the modelling data set, which
# defines which stations were analysed and their survey method.
load("0_data/processed/spatial/bird/ss_xy.rData")
load(paste0(
  "0_data/processed/for_models/",
  "bd_cov_processed_scaled_filtered.rData"
))

harvest <- st_read(
  paste0(
    "0_data/processed/spatial/harvest/",
    "o18_HarvestAreas_HFI_2019_noHoles.shp"
  ),
  quiet = TRUE
) %>%
  st_transform(3400)

nat_regions <- st_read(
  paste0(
    "0_data/external/natural_regions_subregions_of_alberta/",
    "natural_regions_subregions_of_alberta.shp"
  ),
  quiet = TRUE
) %>%
  st_transform(3400)

# 2. Prepare spatial layers ----
# Build the analysed-station layer with a survey-method flag, the
# sampled harvest polygons, natural regions and the Alberta outline.

## 2.1 Stations with survey method ----
# surveyType is coded "aru", "ARU" or "ptcnt"; each station has a
# single method, which is checked below.
station_method <- bd_cov_processed_scaled_filtered %>%
  distinct(SS, surveyType) %>%
  mutate(
    method = if_else(tolower(surveyType) == "aru", "ARU", "Human")
  ) %>%
  distinct(SS, method)

stopifnot(!anyDuplicated(station_method$SS))

stations <- ss_xy %>%
  ungroup() %>%
  semi_join(
    bd_cov_processed_scaled_filtered,
    by = c("SS", "survey_year")
  ) %>%
  select(SS) %>%
  distinct() %>%
  left_join(station_method, by = "SS") %>%
  st_transform(3400) %>%
  # draw the rarer ARU points last so they are not hidden
  arrange(desc(method == "Human"))

stopifnot(!anyNA(stations$method))

## 2.2 Sampled harvest polygons ----
sampled_harvest <- st_filter(harvest, stations)

## 2.3 Natural regions and Alberta outline ----
regions <- nat_regions %>%
  group_by(NRNAME) %>%
  summarise(.groups = "drop") %>%
  mutate(NRNAME = factor(NRNAME, levels = names(region_fill)))

alberta <- st_union(regions)

## 2.4 Stations shown on the main map ----
# The main map shows only stations in the study regions (Boreal and
# Foothills); analysed stations in other regions (Rocky Mountain)
# are left off. st_join keeps row order, so ARU points still draw
# on top.
map_regions <- c("Boreal", "Foothills")
stations_main <- stations %>%
  st_join(regions["NRNAME"]) %>%
  filter(NRNAME %in% map_regions) %>%
  select(-NRNAME)

message(
  "Main map shows ", nrow(stations_main), " of ", nrow(stations),
  " analysed stations (", paste(map_regions, collapse = ", "), ")"
)
stopifnot(nrow(stations_main) > 0)

## 2.5 Hillshade ----
# Use the original hillshade if present; otherwise derive one from an
# elevatr DEM (~1 km at z = 6) and cache it, so the download happens
# once. Both are masked to Alberta and resampled to ~1 km.
if (file.exists(hillshade_path)) {
  hillshade <- rast(hillshade_path)
} else {
  if (!file.exists(hillshade_cache)) {
    dem <- get_elev_raster(
      st_sf(geometry = st_buffer(alberta, 20000)),
      z = 6, clip = "bbox"
    ) %>%
      rast() %>%
      project("EPSG:3400", res = 1000)
    hs <- shade(
      terrain(dem, "slope", unit = "radians"),
      terrain(dem, "aspect", unit = "radians"),
      angle = 40, direction = 315
    )
    writeRaster(hs, hillshade_cache, overwrite = TRUE)
  }
  hillshade <- rast(hillshade_cache)
}

hillshade <- hillshade %>%
  project("EPSG:3400") %>%
  crop(vect(alberta), mask = TRUE)
agg <- max(1, round(1000 / res(hillshade)[1]))
hillshade <- aggregate(hillshade, fact = agg)

# 3. Inset extents ----
# Each inset is a square centred on the bounding box of its focal
# harvest blocks, sized as in the original figure, so insets differ
# in scale (each has its own coordinate labels).

## 3.1 Focal stations and blocks ----
# One element per inset, in inset_spec order, so boxes, callouts and
# panels all follow the panel lettering.
focal_pts <- lapply(inset_spec$focal_ss, function(ss) {
  stations[stations$SS %in% ss, ]
})

stopifnot(
  all(lengths(inset_spec$focal_ss) == vapply(focal_pts, nrow, 1L))
)

# Check the declared region against the natural-regions layer so the
# Boreal/Foothills balance in the figure is not assumed.
focal_region <- lapply(focal_pts, function(p) {
  unique(as.character(st_join(p, regions)$NRNAME))
})
stopifnot(identical(focal_region, as.list(inset_spec$region)))

focal_blocks <- lapply(focal_pts, function(p) {
  st_filter(sampled_harvest, p)
})

## 3.2 Inset extents ----
inset_boxes <- lapply(focal_blocks, function(b) {
  bb <- st_bbox(b)
  side <- inset_pad *
    unname((bb["xmax"] - bb["xmin"] + bb["ymax"] - bb["ymin"]) / 2)
  ctr <- unname(
    c(bb["xmin"] + bb["xmax"], bb["ymin"] + bb["ymax"]) / 2
  )
  st_as_sfc(
    st_bbox(
      c(
        xmin = ctr[1] - side / 2, ymin = ctr[2] - side / 2,
        xmax = ctr[1] + side / 2, ymax = ctr[2] + side / 2
      ),
      crs = st_crs(3400)
    )
  )
})

## 3.3 Callout boxes for the main map ----
callouts <- do.call(c, lapply(inset_boxes, function(b) {
  ctr <- st_coordinates(st_centroid(b))
  half <- callout_side / 2
  st_as_sfc(st_bbox(
    c(
      xmin = ctr[1] - half, ymin = ctr[2] - half,
      xmax = ctr[1] + half, ymax = ctr[2] + half
    ),
    crs = st_crs(3400)
  ))
})) %>%
  st_sf(geometry = .) %>%
  bind_cols(inset_spec)

callout_xy <- st_coordinates(st_centroid(st_geometry(callouts)))
callout_labels <- callouts %>%
  st_drop_geometry() %>%
  mutate(
    x = callout_xy[, 1] + label_dx,
    y = callout_xy[, 2] + label_dy
  )

# 4. Build panels ----

## 4.1 Shared station layer ----
# One function so the main map and insets use identical symbology;
# only size and transparency differ. Fill, outline and shape are all
# mapped to method and share a name, so they merge into one legend.
station_layer <- function(data, size, alpha) {
  list(
    geom_sf(
      data = data,
      aes(fill = method, colour = method, shape = method),
      stroke = 0.45, size = size, alpha = alpha
    ),
    scale_fill_manual(
      values = method_col, labels = method_lab,
      name = "Survey method"
    ),
    scale_colour_manual(
      values = method_outline, labels = method_lab,
      name = "Survey method"
    ),
    scale_shape_manual(
      values = method_shape, labels = method_lab,
      name = "Survey method"
    )
  )
}

## 4.2 Main map (panel A) ----
# Opaque region fills with a semi-transparent hillshade drawn over
# them (so legend keys match the map), black Alberta border, and
# graticule labels without lines (as the original).
main_map <- ggplot() +
  geom_sf(data = regions, aes(fill = NRNAME), colour = NA) +
  scale_fill_manual(values = region_fill, name = "Natural region") +
  new_scale_fill() +
  geom_spatraster(
    data = hillshade, alpha = hillshade_alpha, show.legend = FALSE
  ) +
  scale_fill_gradient(
    low = "black", high = "white", na.value = NA, guide = "none"
  ) +
  new_scale_fill() +
  geom_sf(data = alberta, fill = NA, colour = "grey20",
          linewidth = 0.3) +
  station_layer(stations_main, size = 1.3, alpha = 0.8) +
  geom_sf(data = callouts, fill = NA, colour = callout_col,
          linewidth = 0.6) +
  geom_text(
    data = callout_labels,
    aes(x = x, y = y, label = panel),
    colour = callout_col, size = 5.5
  ) +
  annotation_scale(
    location = "bl", width_hint = 0.35, style = "ticks",
    line_col = "black", line_width = 0.8,
    text_cex = 0.75, pad_x = unit(0.5, "cm"),
    pad_y = unit(0.4, "cm")
  ) +
  coord_sf(crs = st_crs(3400), datum = st_crs(4326)) +
  guides(
    fill = guide_legend(
      order = 1,
      override.aes = list(size = 2.4, alpha = 1)
    ),
    shape = guide_legend(order = 1),
    colour = guide_legend(order = 1)
  ) +
  theme_bw(base_size = 9) +
  theme(
    axis.title = element_blank(),
    panel.grid = element_blank(),
    legend.position = "inside",
    legend.position.inside = c(0.02, 0.07),
    legend.justification = c(0, 0),
    legend.background = element_rect(fill = NA),
    legend.key = element_rect(fill = NA, colour = NA),
    legend.key.size = unit(0.36, "cm"),
    legend.title = element_text(size = 8.5),
    legend.text = element_text(size = 7.5),
    legend.spacing.y = unit(0.1, "cm")
  )

## 4.3 Insets (panels B-E) ----
#' Build one inset map
#'
#' Satellite imagery for a square extent, overlaid with sampled
#' harvest-block outlines and all analysed stations in the extent.
#'
#' @param box sfc POLYGON. Square inset extent (EPSG:3400).
#' @return A ggplot object.
#'
#' @example
#' make_inset(inset_boxes[[1]])
make_inset <- function(box) {
  # Imagery is requested in EPSG:3400 so it aligns with the vectors;
  # tiles are cached to avoid repeat downloads.
  img <- get_tiles(
    st_sf(geometry = box),
    provider = "Esri.WorldImagery",
    zoom = tile_zoom, crop = TRUE,
    cachedir = "2_pipeline/tile_cache"
  )

  blocks <- st_intersection(sampled_harvest, box)
  pts <- st_filter(stations, box)
  bb <- st_bbox(box)

  # About three coordinate labels per axis, as in the original
  # tm_grid(n.x = 3, n.y = 3) insets. Labels within 15% of an edge
  # are dropped so they do not collide with the panel tags.
  inner_breaks <- function(lo, hi) {
    br <- pretty(c(lo, hi), n = 3)
    pad <- 0.15 * (hi - lo)
    br[br > lo + pad & br < hi - pad]
  }

  ggplot() +
    geom_spatraster_rgb(data = img, maxcell = 2e6) +
    # Dark casing under the outline keeps it visible on light
    # clearcut and yellowish imagery, where tangerine looks
    # olive-yellow to red-green colour-blind readers.
    geom_sf(data = blocks, fill = NA, colour = "grey10",
            linewidth = 0.9) +
    geom_sf(data = blocks, fill = NA, colour = harvest_col,
            linewidth = 0.5) +
    station_layer(pts, size = 2.4, alpha = 0.9) +
    scale_x_continuous(
      breaks = inner_breaks(bb["xmin"], bb["xmax"]),
      labels = scales::label_comma()
    ) +
    scale_y_continuous(
      breaks = inner_breaks(bb["ymin"], bb["ymax"]),
      labels = scales::label_comma()
    ) +
    coord_sf(
      crs = st_crs(3400), datum = st_crs(3400), expand = FALSE,
      xlim = bb[c("xmin", "xmax")], ylim = bb[c("ymin", "ymax")]
    ) +
    theme_bw(base_size = 9) +
    theme(
      legend.position = "none",
      axis.title = element_blank(),
      panel.grid = element_blank(),
      axis.text = element_text(size = 4.5, colour = "grey30"),
      axis.text.y = element_text(angle = 90, hjust = 0.5),
      axis.ticks = element_line(linewidth = 0.2),
      axis.ticks.length = unit(0.05, "cm"),
      panel.border = element_rect(fill = NA, colour = "black",
                                  linewidth = 0.5)
    )
}

insets <- lapply(inset_boxes, make_inset)

# 5. Combine and export ----
# Both maps have fixed aspect ratios, so a grid layout (patchwork)
# leaves slack around the main map and the panels do not line up.
# Instead, measure each plot's non-panel margins (axis text, tags),
# solve for sizes where the top of inset B's panel meets the top of
# the main panel and the bottom of inset E's panel meets its bottom,
# and place the plots at those exact positions.

## 5.1 Tags ----
# Main map is A; inset letters B-E follow inset_spec row order. All
# letters are drawn in 5.4 so their tops line up with the top of
# each panel; a ggplot tag would sit above the panel.
tag_size <- 11

## 5.2 Measure panel margins ----
#' Panel margins of a ggplot
#'
#' Absolute space (inches) between each edge of the plot and its
#' panel, taken from the plot's gtable.
#'
#' @param p ggplot object.
#' @return Named numeric vector: left, right, top, bottom.
#'
#' @example
#' panel_margins(main_map)
panel_margins <- function(p) {
  g <- ggplotGrob(p)
  pan <- g$layout[grepl("^panel", g$layout$name), ]
  to_in <- function(u) {
    if (length(u) == 0) return(0)
    sum(grid::convertUnit(u, "in", valueOnly = TRUE))
  }
  c(
    left = to_in(g$widths[seq_len(min(pan$l) - 1)]),
    right = to_in(g$widths[-seq_len(max(pan$r))]),
    top = to_in(g$heights[seq_len(min(pan$t) - 1)]),
    bottom = to_in(g$heights[-seq_len(max(pan$b))])
  )
}

# Unit conversion needs an open device; use a null PDF device.
pdf(NULL)
m_main <- panel_margins(main_map)
m_ins <- vapply(insets, panel_margins, numeric(4))
invisible(dev.off())

## 5.3 Solve the layout ----
# Main panel aspect (height / width) from its plotted ranges; insets
# are square. With fig_w fixed, solve for the main plot width w_m:
#   main panel height  ph = r * (w_m - main left/right margins)
#   inset panel side   p  = (ph - 3 * gap) / 4
#   fig_w = w_m + col_gap + p + inset left/right margins
# gap is the vertical space between inset panels: room for one
# inset's bottom axis labels plus the next inset's top margin.
fig_w <- 7.5 # figure width (in)
col_gap <- 0.1 # space between main map and inset column (in)

pp <- ggplot_build(main_map)$layout$panel_params[[1]]
r <- diff(pp$y_range) / diff(pp$x_range)

lr_main <- m_main[["left"]] + m_main[["right"]]
lr_ins <- max(m_ins["left", ] + m_ins["right", ])
gap <- max(m_ins["bottom", ]) + max(m_ins["top", ]) + 0.02

w_m <- (fig_w - col_gap - lr_ins + (r * lr_main + 3 * gap) / 4) /
  (1 + r / 4)
ph <- r * (w_m - lr_main)
p_side <- (ph - 3 * gap) / 4
fig_h <- ph + m_main[["top"]] + m_main[["bottom"]]

stopifnot(p_side > 0, w_m > 0)

## 5.4 Place plots ----
# cowplot coordinates are fractions of the figure. Main panel spans
# from main_bottom to main_top; inset i's panel top steps down from
# main_top by (p_side + gap).
main_top <- fig_h - m_main[["top"]]
inset_x <- w_m + col_gap

study_area_map <- cowplot::ggdraw() +
  cowplot::draw_plot(
    main_map, x = 0, y = 0,
    width = w_m / fig_w, height = 1
  ) +
  # Letter at the figure's left edge, top-aligned with the panel;
  # the first latitude label sits well below the panel top.
  cowplot::draw_label(
    "A", x = 0, y = main_top / fig_h,
    hjust = 0, vjust = 1,
    fontface = "bold", size = tag_size
  )

for (i in seq_along(insets)) {
  panel_top <- main_top - (i - 1) * (p_side + gap)
  grob_bottom <- panel_top - p_side - m_ins["bottom", i]
  grob_h <- m_ins["top", i] + p_side + m_ins["bottom", i]
  # Size each inset to its own margins (so its panel is exactly
  # p_side square) and shift it so all panel left edges line up.
  grob_w <- p_side + m_ins["left", i] + m_ins["right", i]
  grob_x <- inset_x + max(m_ins["left", ]) - m_ins["left", i]
  study_area_map <- study_area_map +
    cowplot::draw_plot(
      insets[[i]],
      x = grob_x / fig_w, y = grob_bottom / fig_h,
      width = grob_w / fig_w, height = grob_h / fig_h
    ) +
    # Letter in the inset's left margin, top-aligned with the panel.
    # Axis labels near the panel edges are dropped (section 4.3), so
    # this corner is clear.
    cowplot::draw_label(
      inset_spec$panel[i],
      x = inset_x / fig_w, y = panel_top / fig_h,
      hjust = 0, vjust = 1,
      fontface = "bold", size = tag_size
    )
}

# Render to a temporary file, then copy over out_file and confirm the
# copy landed. A save to an existing PNG has silently left the old
# file in place in some runs, so success is checked rather than
# assumed.
dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)
tmp_file <- tempfile(fileext = ".png")
ggsave(tmp_file, study_area_map, width = fig_w, height = fig_h,
       dpi = 300, bg = "white")

copied <- file.copy(tmp_file, out_file, overwrite = TRUE)
same <- unname(tools::md5sum(tmp_file) == tools::md5sum(out_file))
if (!copied || !isTRUE(same)) {
  stop("Could not overwrite ", out_file, "; close any app that has ",
       "it open and re-run. New render left at ", tmp_file)
}
message("Wrote ", out_file)

# End of script ----
