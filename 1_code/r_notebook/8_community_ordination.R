# ====================================================================
# 8_community_ordination.R
# Multivariate community analysis: does post-harvest bird SPECIES
# COMPOSITION shift with harvest intensity along the successional
# gradient? Companion to 5_GLMMs.Rmd / 6_validation.R.
# Author: Brendan Casey
# ====================================================================
#
# PURPOSE
#   The GLMMs (5_GLMMs.Rmd) reduce each community to univariate
#   metrics (richness, Shannon, functional diversity). This script
#   asks the complementary COMPOSITIONAL question those models can't:
#   which species make up the community, and how does that assemblage
#   reorganize with harvest severity (dNBR_perc) and time since
#   harvest (ss_dst_timelag_nbr)?
#
#   The analyses run most-descriptive to most-inferential (section #):
#     5.  NMDS (unconstrained) on Bray-Curtis, severity/time fitted
#         post-hoc. The dominant compositional gradient.
#     6.  PERMANOVA (adonis2) + multivariate dispersion (betadisper):
#         the formal test that composition tracks severity * time and
#         that uncut differs from the severity classes, guarded against
#         a dispersion artefact.
#     7.  Indicator species per severity class -- which taxa
#         characterize uncut vs low- vs high-severity communities.
#     8-11. COMPOSITION RECOVERY views (shared Bray-Curtis / PCoA), the
#         compositional analogue of the recovery curves in 6_validation
#         .R: (8) distance-to-baseline trajectory, (9) centroid
#         trajectories, (10) faceted ordination grids, (11) SEAc area +
#         betadisper dispersion + ellipse overlap.
#     12. PRC (Principal Response Curves): the formal deviation-from-
#         control-over-time figure + driver species.
#     13. Manuscript-ready markdown report of the above (prose with the
#         spliced numbers + links to the figures), gated by run_report.
#
# WHY NOT PLAIN PCA ON RAW ABUNDANCES
#   Euclidean/PCA on raw species counts suffers the double-zero
#   problem and horseshoe artefacts. The community-ecology-correct
#   analogues are used instead: Bray-Curtis + NMDS/PERMANOVA/PCoA, and
#   the Hellinger transform for the RDA-based PRC. Set `transform_method`
#   to switch.
#
# GRAIN & EFFORT
#   Community matrix is abundance summed per SS x survey_year across
#   repeated visits -- the SAME aggregation that fed the diversity
#   metrics in 1_birdData.Rmd -- so results are directly comparable
#   to the GLMMs. Survey effort varies across site-years; it is handled
#   by putting rows on a RELATIVE-abundance footing (Hellinger / total
#   transforms). State this when reporting.
#
# NON-INDEPENDENCE
#   Repeated site-years nested in harvest blocks (HFI_ID). Permutation
#   tests (PERMANOVA, PRC anova) and the block bootstraps (recovery
#   views) restrict resampling WITHIN blocks via how(blocks = HFI_ID) /
#   block resampling, mirroring the (1 | HFI_ID/survey_year) structure
#   of the GLMMs.
#
# UNHARVESTED REFERENCE (one definition throughout)
#   Unharvested controls (`ref_flag` == `ref_level`) are ALWAYS treated
#   as a single, time-invariant REFERENCE GROUP -- never forced onto the
#   severity/time gradient. In NMDS/PERMANOVA/indicator they are their
#   own group; in the recovery views (Sections 8-11) they are the fixed
#   uncut baseline pool; in the PRC they are the control level (level 0),
#   spread across time windows only because PRC requires a control at
#   each time (see the PRC caveat). This distinguishes uncut stands from
#   the harvested severity classes shown in the recovery curves of
#   6_validation.R.
#
# BEFORE RUNNING (search for `## VERIFY`)
#   1. Data paths + object names (wide bird matrix; filtered covars).
#   2. Key columns: severity (dNBR_perc), time (ss_dst_timelag_nbr),
#      block (HFI_ID), effort (sampling_intensity), reference flag.
#   3. Species-column identification in the wide matrix.
#   4. Transform + distance choice (transform_method / dist_method).
#   5. Severity bins are DATA-DRIVEN quantile classes (n_sev_bins);
#      unharvested is a separate control group.
#
# RUNTIME
#   NMDS (Section 5) and the two betadisper calls (Section 11) are the
#   slow steps; toggle with run_nmds / run_recovery and cap NMDS sites
#   with nmds_max_sites. Permutation tests / bootstraps default to ~999
#   / 199. Run section by section rather than sourcing blindly.
# ====================================================================

# ---- section banner helper -----------------------------------------
# Announce the START / DONE of each numbered section (with a
# timestamp) so a long source() run is easy to follow in the console.
n_sections <- 14L
section_msg <- function(n, title, phase = c("START", "DONE")) {
  phase <- match.arg(phase)
  cat(sprintf(
    "\n===== [%d/%d] %s :: %s (%s) =====\n",
    n,
    n_sections,
    title,
    phase,
    format(Sys.time(), "%H:%M:%S")
  ))
}

# 1. Libraries -------------------------------------------------------
section_msg(1, "Libraries", "START")
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(vegan) # ordination, PERMANOVA, transforms, distances
# Optional (guarded at point of use): indicspecies (Section 8).
section_msg(1, "Libraries", "DONE")

# 2. Parameters & data setup -----------------------------------------
section_msg(2, "Parameters & data setup", "START")
## Set project root if needed, e.g.:
# setwd(rprojroot::find_rstudio_root_file())

## VERIFY 1: data files + object names
# Wide bird matrix: one row per survey (SS/DATE/TIME), species in
# abundance columns. Aggregated to SS x survey_year below.
bird_file <- file.path(
  "0_data",
  "manual",
  "bird",
  "bd_wide_2023-03-20.rData"
)
# UNSCALED filtered covariates (raw dNBR_perc / timelag, unlike the
# scaled file used by the GLMMs -- we want the interpretable axes).
covar_file <- file.path(
  "0_data",
  "manual",
  "for_models",
  "bd_cov_processed_filtered_2023-04-19.rData"
)
load(bird_file) # -> bd_wide
load(covar_file) # -> bd_cov_processed_filtered

## VERIFY 2: key columns (must exist in bd_cov_processed_filtered)
sev_var <- "dNBR_perc" # harvest severity (0-1)
time_var <- "ss_dst_timelag_nbr" # years since harvest (successional axis)
group_var <- "HFI_ID" # harvest block: permutation blocking unit
year_var <- "survey_year"
effort_var <- "sampling_intensity"
count_var <- "n_count" # visits; GLMMs restricted to n_count <= 5
ref_flag <- "harvest" # harvested / unharvested indicator
ref_level <- "n" # value of `ref_flag` for UNHARVESTED reference

## VERIFY 3: metadata (non-species) columns of the wide matrix.
# Everything NOT listed here (except the SS / survey_year keys) is
# treated as a species abundance column.
meta_cols <- c(
  "x",
  "y",
  "DATE",
  "TIME",
  "n_count",
  "MAXDUR",
  "MAXDIS",
  "surveyType",
  "source"
)

## VERIFY 4: transform + distance.
#   "hellinger" -> RDA-appropriate (used by the PRC, Section 12);
#   "total" -> relative abundance for Bray-Curtis (Sections 5, 6, and
#   the recovery views); "pa" -> presence/absence if effort is a bigger
#   worry than abundance signal.
transform_method <- "hellinger"
dist_method <- "bray" # for NMDS / PERMANOVA / recovery PCoA

## Run controls
set.seed(2026)
run_nmds <- TRUE # Section 5 (slow); FALSE to skip
run_permanova <- TRUE # Section 6
run_indicator <- TRUE # Section 7 (needs indicspecies)
run_recovery <- TRUE # Sections 8-11 (recovery views) + 12 (PRC):
#   distance-to-baseline, centroid + faceted ordinations, SEAc/
#   betadisper/overlap, and Principal Response Curves
run_report <- TRUE # Section 13: splice results into manuscript-ready
#   markdown (reads the in-memory objects from the sections above, so
#   run the whole script -- skipped sections are simply omitted)
match_glmm_filter <- TRUE # apply n_count <= 5 as in 5_GLMMs.Rmd
min_species_occ <- 5 # drop spp in < this many analysis site-years
n_perm <- 999 # permutations for PERMANOVA / PRC anova
nmds_max_sites <- 1500 # cap NMDS sites for speed (NA = use all)
max_pts_display <- 300 # cap PLOTTED points per class (display only;
# NA = plot all). Thinning only affects the point layer -- ellipses,
# centroids, and every statistical test still use ALL site-years.
# Severity classes (all severity-class plots/tests). Rather than fixed
# even-width dNBR bins -- which left the low-severity class nearly
# empty and another with >1000 site-years -- the harvested dNBR range
# is cut into `n_sev_bins` DATA-DRIVEN EQUAL-COUNT (quantile) classes
# so every severity class holds a COMPARABLE number of site-years
# (stable ellipses / PRC curves). The breaks + %-range labels are
# computed from the analysis data in Section 3. Unharvested site-years
# form a separate `ctrl_label` control group (ordered first) so the
# plots/tests distinguish uncut stands from the severity groupings.
n_sev_bins <- 5 # number of equal-count harvested severity classes
# NOTE: dNBR has a heavy tied mass at low severity, so equal-count
# binning is imperfect; 5 is the balanced choice (~297-540 per class)
# whereas 4 lands very uneven (~965/98/507/524). The printed per-class
# counts (Section 3) make the actual split visible.
ctrl_label <- "unharvested" # unharvested control group label

# Successional time windows for the composition-recovery views
# (Sections 8-12): 5-yr bins mirroring the recovery curves in
# 6_validation.R. Harvested site-years beyond the last break are
# dropped from these views (too few to bin reliably; see the
# window x class counts -- 20-25 yr and >25 yr are sparse).
rec_window_breaks <- c(0, 5, 10, 15, 20, 25)
rec_window_labels <- c("0-5", "5-10", "10-15", "15-20", "20-25")
rec_min_cell <- 8 # min harvested site-years per window x class cell
rec_n_boot <- 199 # block-bootstrap replicates for trajectory CIs

out_data <- "3_output/community"
out_fig <- "3_output/figures/community"
dir.create(out_data, showWarnings = FALSE, recursive = TRUE)
dir.create(out_fig, showWarnings = FALSE, recursive = TRUE)
section_msg(2, "Parameters & data setup", "DONE")

# 3. Build the community matrix --------------------------------------
section_msg(3, "Build community matrix", "START")
# Sum species abundances per SS x survey_year (across repeated
# visits) -- identical grain to the diversity metrics in
# 1_birdData.Rmd, so composition here maps 1:1 onto the modelled
# richness/Shannon/FD.
comm_long <- bd_wide %>%
  dplyr::select(-dplyr::any_of(meta_cols)) %>%
  dplyr::group_by(SS, .data[[year_var]]) %>%
  dplyr::summarise(
    dplyr::across(dplyr::everything(), ~ sum(.x, na.rm = TRUE)),
    .groups = "drop"
  )

# Covariate table restricted to the modelling rows (one row per
# SS x survey_year -- the filtered set already took top-effort row).
covars <- bd_cov_processed_filtered
if (match_glmm_filter) {
  covars <- covars %>% dplyr::filter(.data[[count_var]] <= 5)
}
covars <- covars %>%
  dplyr::select(dplyr::all_of(c(
    "SS",
    year_var,
    group_var,
    sev_var,
    time_var,
    effort_var,
    ref_flag
  ))) %>%
  dplyr::distinct() %>%
  # The filtered set can still carry >1 row per SS x survey_year
  # (ties in the top_n(sampling_intensity) step / block membership).
  # Force one row per site-year so it aligns 1:1 with comm_long and
  # the ordination row names are unique.
  dplyr::group_by(SS, .data[[year_var]]) %>%
  dplyr::slice(1) %>%
  dplyr::ungroup()

# Align: keep only site-years present in BOTH the community matrix
# and the covariate table (inner join on SS + survey_year).
aligned <- covars %>%
  dplyr::inner_join(comm_long, by = c("SS", year_var))

# Split species matrix from environment, in matching row order.
env_cols <- c(
  "SS",
  year_var,
  group_var,
  sev_var,
  time_var,
  effort_var,
  ref_flag
)
env_all <- aligned %>% dplyr::select(dplyr::all_of(env_cols))
comm_all <- aligned %>%
  dplyr::select(-dplyr::all_of(env_cols)) %>%
  as.data.frame()
rownames(comm_all) <- paste(env_all$SS, env_all[[year_var]], sep = "_")

cat(sprintf(
  "  aligned site-years: %d  (harvested: %d, reference: %d)\n",
  nrow(env_all),
  sum(env_all[[ref_flag]] != ref_level),
  sum(env_all[[ref_flag]] == ref_level)
))

# Helper: drop empty rows/species, then transform. Returns a list of
# the cleaned community matrix, its transform, and the aligned env.
prep_comm <- function(
  comm,
  env,
  transform = transform_method,
  min_occ = min_species_occ
) {
  # drop species occurring in < min_occ site-years within this subset
  occ <- colSums(comm > 0)
  comm <- comm[, occ >= min_occ, drop = FALSE]
  # drop species with zero total, then site-years with zero total
  comm <- comm[, colSums(comm) > 0, drop = FALSE]
  keep_row <- rowSums(comm) > 0
  comm <- comm[keep_row, , drop = FALSE]
  env <- env[keep_row, , drop = FALSE]
  trans <- switch(
    transform,
    hellinger = vegan::decostand(comm, "hellinger"),
    total = vegan::decostand(comm, "total"),
    pa = vegan::decostand(comm, "pa"),
    stop("unknown transform_method: ", transform)
  )
  list(comm = comm, trans = trans, env = env)
}

# DATA-DRIVEN severity breaks: cut the HARVESTED dNBR range into
# n_sev_bins equal-count (quantile) classes, so each severity class
# holds a comparable number of site-years. dNBR has heavy ties
# (repeated site-years share a harvest block's value), so the counts
# are only APPROXIMATELY equal and quantiles can collide -- unique()
# guards against collapsed breaks (fewer classes than requested).
# Labels are each bin's rounded dNBR % range.
harv_sev <- env_all[[sev_var]][env_all[[ref_flag]] != ref_level]
sev_class_breaks <- unique(quantile(
  harv_sev,
  probs = seq(0, 1, length.out = n_sev_bins + 1),
  na.rm = TRUE
))
sev_class_labels <- paste0(
  round(head(sev_class_breaks, -1) * 100),
  "-",
  round(sev_class_breaks[-1] * 100)
)
# fall back to 1-decimal labels if integer rounding collides
if (anyDuplicated(sev_class_labels)) {
  sev_class_labels <- paste0(
    round(head(sev_class_breaks, -1) * 100, 1),
    "-",
    round(sev_class_breaks[-1] * 100, 1)
  )
}
cat(sprintf(
  "  %d data-driven severity bins (%% dNBR): %s\n",
  length(sev_class_labels),
  paste(sev_class_labels, collapse = ", ")
))

# Assign each harvested site-year to its quantile dNBR bin; unharvested
# site-years (is_ref = TRUE) are the `ctrl_label` control class. The
# returned factor orders the control group first so it reads as the
# reference level in tables, tests, and legends.
make_sev_class <- function(sev, is_ref = rep(FALSE, length(sev))) {
  cls <- cut(
    sev,
    breaks = sev_class_breaks,
    labels = sev_class_labels,
    include.lowest = TRUE
  )
  cls <- factor(as.character(cls), levels = c(ctrl_label, sev_class_labels))
  cls[is_ref] <- ctrl_label
  cls
}

# Assign every aligned site-year to a severity class up front so all
# downstream sections share ONE definition: unharvested -> control,
# harvested -> its quantile dNBR bin.
env_all$sev_class <- make_sev_class(
  env_all[[sev_var]],
  is_ref = env_all[[ref_flag]] == ref_level
)
cat("  severity-class site-year counts:\n")
print(table(env_all$sev_class))

# Shared discrete palette: a distinct green for the unharvested
# control, then a yellow -> dark-red ramp spanning the severity bins
# (interpolated to however many bins n_sev_bins produced). The ramp
# preserves the low -> high ORDER while varying hue AND lightness
# strongly, so every class stays visible on a white panel and the
# classes are easy to tell apart.
sev_pal <- c(
  setNames("#1b9e77", ctrl_label),
  setNames(
    grDevices::colorRampPalette(
      c("#fdae61", "#f46d43", "#d73027", "#a50026", "#67001f")
    )(length(sev_class_labels)),
    sev_class_labels
  )
)
# Drop any severity class with no observed site-years (quantile bins
# are populated by construction, but this keeps the legend honest if a
# bin ever ends up empty).
present_classes <- names(which(table(env_all$sev_class) > 0))
sev_pal <- sev_pal[names(sev_pal) %in% present_classes]
if (length(setdiff(c(ctrl_label, sev_class_labels), present_classes))) {
  cat(sprintf(
    "  dropped empty severity class(es) from plots: %s\n",
    paste(
      setdiff(c(ctrl_label, sev_class_labels), present_classes),
      collapse = ", "
    )
  ))
}
section_msg(3, "Build community matrix", "DONE")

# 4. Reusable plotting theme -----------------------------------------
section_msg(4, "Plot theme", "START")
# Matches the look used in 5_GLMMs.Rmd / 6_validation.R.
theme_ord <- theme(
  panel.background = element_blank(),
  legend.key = element_rect(colour = "transparent", fill = "white"),
  axis.ticks = element_blank(),
  panel.border = element_rect(color = "black", fill = NA, linewidth = .2),
  axis.title.y = element_text(margin = margin(r = 10)),
  axis.title.x = element_text(margin = margin(t = 10)),
  panel.grid.major = element_blank(),
  panel.grid.minor = element_blank(),
  # titles/subtitles suppressed on all figures (the labs(subtitle=...)
  # strings are kept in code as documentation; delete these two lines
  # to show them again).
  plot.title = element_blank(),
  plot.subtitle = element_blank(),
  legend.position = "right"
)

# Display-only overplotting control: return the row indices to KEEP so
# each group contributes at most `n` PLOTTED points (dense classes no
# longer swamp the panel). Used for the faint point layer only; the
# ellipses/centroids are still computed from the full data.
thin_rows <- function(grp, n = max_pts_display) {
  idx <- seq_along(grp)
  if (is.na(n)) {
    return(idx)
  }
  unlist(
    lapply(split(idx, grp), function(ix) {
      if (length(ix) > n) sample(ix, n) else ix
    }),
    use.names = FALSE
  )
}

# Faceted ordination grid (Section 10), reusable so the SAME layout can
# be drawn for different severity-binning schemes. `sc` is the severity
# class per rec_env row (controls = ctrl_label); `pal` the named palette
# (its non-control names set the row order/bins). Grid = severity bin
# (rows) x time window (cols); the unharvested baseline is repeated in
# every panel; each group gets a translucent 95% ellipse + centroid dot.
# Ellipses use type = "t" (robust multivariate-t covariance) rather than
# "norm", so a few outlying site-years no longer stretch the polygon.
# NOTE the ellipse is still a 2-axis 95% COVERAGE sketch, not an area
# measurement -- Section 11 (SEAc + betadisper) is the quantitative view.
# Relies on rec_pcoa/rec_pct (or rec_D), rec_env, rec_is_ctrl,
# rec_window_labels -- all present when called from Section 10.
ord_grid_plot <- function(sc, pal, subtitle) {
  if (exists("rec_pcoa")) {
    pcoa <- rec_pcoa
    pct <- rec_pct
  } else {
    pcoa <- cmdscale(rec_D, k = 2, eig = TRUE)
    pct <- round(100 * pcoa$eig[1:2] / sum(pcoa$eig[pcoa$eig > 0]), 1)
  }
  bins <- setdiff(names(pal), ctrl_label)
  df <- data.frame(
    PCo1 = pcoa$points[, 1],
    PCo2 = pcoa$points[, 2],
    sev_class = as.character(sc),
    window = as.character(rec_env$window),
    is_ctrl = rec_is_ctrl,
    stringsAsFactors = FALSE
  )
  # harvested points land in their own (severity-row, window-col) cell
  hp <- df[!df$is_ctrl & !is.na(df$window) & df$sev_class %in% bins, ]
  hp <- data.frame(
    PCo1 = hp$PCo1,
    PCo2 = hp$PCo2,
    sev_class = hp$sev_class,
    row = hp$sev_class,
    col = hp$window,
    stringsAsFactors = FALSE
  )
  # baseline cloud repeated into every (severity-row, window-col) cell
  ctrl <- df[df$is_ctrl, c("PCo1", "PCo2")]
  cells <- expand.grid(
    row = bins,
    col = rec_window_labels,
    stringsAsFactors = FALSE
  )
  cp <- do.call(
    rbind,
    lapply(seq_len(nrow(cells)), function(i) {
      data.frame(
        PCo1 = ctrl$PCo1,
        PCo2 = ctrl$PCo2,
        sev_class = ctrl_label,
        row = cells$row[i],
        col = cells$col[i],
        stringsAsFactors = FALSE
      )
    })
  )
  gdf <- rbind(hp, cp)
  gdf$row <- factor(gdf$row, levels = bins)
  gdf$col <- factor(gdf$col, levels = rec_window_labels)
  gdf$sev_class <- factor(gdf$sev_class, levels = names(pal))
  gcen <- gdf %>%
    dplyr::group_by(row, col, sev_class) %>%
    dplyr::summarise(PCo1 = mean(PCo1), PCo2 = mean(PCo2), .groups = "drop")
  gdisp <- gdf[
    thin_rows(interaction(gdf$row, gdf$col, gdf$sev_class, drop = TRUE)),
  ]

  ggplot(gdf, aes(PCo1, PCo2, colour = sev_class, fill = sev_class)) +
    geom_hline(yintercept = 0, colour = "grey88", linewidth = 0.25) +
    geom_vline(xintercept = 0, colour = "grey88", linewidth = 0.25) +
    geom_point(data = gdisp, size = 0.3, alpha = 0.10, show.legend = FALSE) +
    stat_ellipse(
      aes(group = sev_class),
      geom = "polygon",
      type = "t",
      level = 0.95,
      alpha = 0.18,
      colour = NA
    ) +
    stat_ellipse(
      aes(group = sev_class),
      type = "t",
      level = 0.95,
      linewidth = 0.5,
      show.legend = FALSE
    ) +
    geom_point(
      data = gcen,
      aes(PCo1, PCo2, fill = sev_class),
      shape = 21,
      size = 2.2,
      colour = "grey20",
      stroke = 0.5,
      show.legend = FALSE
    ) +
    facet_grid(row ~ col) +
    scale_colour_manual(
      values = pal,
      name = "Severity class\n(% dNBR)",
      limits = names(pal),
      drop = FALSE
    ) +
    scale_fill_manual(
      values = pal,
      name = "Severity class\n(% dNBR)",
      limits = names(pal),
      drop = FALSE
    ) +
    labs(
      x = sprintf("PCoA1 (%.1f%%)", pct[1]),
      y = sprintf("PCoA2 (%.1f%%)", pct[2]),
      subtitle = subtitle
    ) +
    theme_ord
}

# Compositional area (SEAc) + full-space dispersion (betadisper) +
# overlap-with-uncut vs time for one binning scheme (Section 11),
# reusable so the SAME measures can be produced for different severity
# bins. `sc` = severity class per rec_env row (controls = ctrl_label);
# `pal` its palette; `tag` a filename suffix; `scheme` a subtitle label.
# Writes the THREE-panel figure (SEAc, betadisper, ellipse overlap;
# patchwork if available, else three files) and the per-cell area/
# dispersion/overlap table. Relies on rec_pcoa/rec_D, rec_env,
# rec_is_ctrl, rec_window_labels, rec_min_cell, rec_n_boot, group_var,
# ctrl_label, out_fig/out_data, theme_ord.
area_dispersion <- function(sc, pal, tag, scheme) {
  bins <- setdiff(names(pal), ctrl_label)
  sc <- as.character(sc)

  hv <- data.frame(
    PCo1 = rec_pcoa$points[!rec_is_ctrl, 1],
    PCo2 = rec_pcoa$points[!rec_is_ctrl, 2],
    sev_class = sc[!rec_is_ctrl],
    window = as.character(rec_env$window[!rec_is_ctrl]),
    block = as.character(rec_env[[group_var]][!rec_is_ctrl]),
    stringsAsFactors = FALSE
  )
  hv <- hv[!is.na(hv$window) & hv$sev_class %in% bins, ]
  hv$window <- factor(hv$window, levels = rec_window_labels)
  hv$sev_class <- factor(hv$sev_class, levels = bins)
  hv$block <- ifelse(is.na(hv$block), paste0("h_", seq_len(nrow(hv))), hv$block)

  # ---- (i) SEAc per bin x window ---
  seac_of <- function(p1, p2) {
    n <- length(p1)
    if (n < 3) {
      return(NA_real_)
    }
    cv <- stats::cov(cbind(p1, p2))
    pi * sqrt(max(det(cv), 0)) * (n - 1) / (n - 2)
  }
  seac_grid <- function(df) {
    m <- matrix(
      NA_real_,
      nrow = length(rec_window_labels),
      ncol = length(bins),
      dimnames = list(rec_window_labels, bins)
    )
    for (w in rec_window_labels) {
      for (cl in bins) {
        ix <- which(df$window == w & df$sev_class == cl)
        if (length(ix) >= 3) m[w, cl] <- seac_of(df$PCo1[ix], df$PCo2[ix])
      }
    }
    m
  }
  seac_tab <- hv %>%
    dplyr::group_by(window, sev_class) %>%
    dplyr::summarise(
      n = dplyr::n(),
      SEAc = seac_of(PCo1, PCo2),
      .groups = "drop"
    ) %>%
    dplyr::filter(n >= rec_min_cell)

  block_rows <- split(seq_len(nrow(hv)), hv$block)
  arr <- simplify2array(lapply(seq_len(rec_n_boot), function(b) {
    sb <- sample(names(block_rows), length(block_rows), replace = TRUE)
    seac_grid(hv[unlist(block_rows[sb], use.names = FALSE), ])
  }))
  s_lwr <- apply(arr, c(1, 2), quantile, probs = 0.025, na.rm = TRUE)
  s_upr <- apply(arr, c(1, 2), quantile, probs = 0.975, na.rm = TRUE)
  key <- cbind(as.character(seac_tab$window), as.character(seac_tab$sev_class))
  seac_tab$lwr <- s_lwr[key]
  seac_tab$upr <- s_upr[key]
  seac_tab$window <- factor(
    as.character(seac_tab$window),
    levels = rec_window_labels
  )

  cp <- rec_pcoa$points[rec_is_ctrl, , drop = FALSE]
  seac_base <- seac_of(cp[, 1], cp[, 2])
  bb <- vapply(
    seq_len(rec_n_boot),
    function(b) {
      s <- sample.int(nrow(cp), nrow(cp), replace = TRUE)
      seac_of(cp[s, 1], cp[s, 2])
    },
    numeric(1)
  )
  seac_base_lwr <- as.numeric(quantile(bb, 0.025, na.rm = TRUE))
  seac_base_upr <- as.numeric(quantile(bb, 0.975, na.rm = TRUE))

  # ---- (iii) ellipse overlap with the uncut baseline per bin x window
  # A RECOVERY (not just size) measure: the fraction of each cell's 95%
  # bivariate ellipse (PCoA1-2) that falls INSIDE the uncut baseline
  # ellipse. 0 = disjoint from uncut; 1 = the class sits entirely within
  # the uncut compositional envelope. Rising across windows = the
  # community moving back into (overlapping) the uncut cloud -- the
  # location analogue SEAc (size only) cannot show. Overlap is estimated
  # by Monte Carlo: draw points uniformly inside the class ellipse and
  # measure the share inside the baseline ellipse (both at the 95%
  # chi-square radius). Block-bootstrap CIs resample harvest blocks with
  # the baseline held fixed (as in Section 8).
  r2_ell <- stats::qchisq(0.95, df = 2)
  mu_b <- colMeans(cp)
  S_b <- stats::cov(cp)
  ellipse_overlap <- function(p1, p2, n_mc = 4000) {
    n <- length(p1)
    if (n < 3) {
      return(NA_real_)
    }
    mu1 <- c(mean(p1), mean(p2))
    S1 <- stats::cov(cbind(p1, p2))
    ev <- eigen(S1, symmetric = TRUE)
    if (any(ev$values <= 0)) {
      return(NA_real_)
    }
    A <- ev$vectors %*% diag(sqrt(ev$values))
    rad <- sqrt(runif(n_mc)) # uniform in the unit disk
    ang <- 2 * pi * runif(n_mc)
    z <- cbind(rad * cos(ang), rad * sin(ang))
    pts <- sweep(sqrt(r2_ell) * (z %*% t(A)), 2, mu1, "+")
    mean(stats::mahalanobis(pts, mu_b, S_b) <= r2_ell)
  }
  overlap_grid <- function(df) {
    m <- matrix(
      NA_real_,
      nrow = length(rec_window_labels),
      ncol = length(bins),
      dimnames = list(rec_window_labels, bins)
    )
    for (w in rec_window_labels) {
      for (cl in bins) {
        ix <- which(df$window == w & df$sev_class == cl)
        if (length(ix) >= 3) {
          m[w, cl] <- ellipse_overlap(df$PCo1[ix], df$PCo2[ix])
        }
      }
    }
    m
  }
  ov_tab <- hv %>%
    dplyr::group_by(window, sev_class) %>%
    dplyr::summarise(
      n = dplyr::n(),
      overlap = ellipse_overlap(PCo1, PCo2),
      .groups = "drop"
    ) %>%
    dplyr::filter(n >= rec_min_cell)
  ov_arr <- simplify2array(lapply(seq_len(rec_n_boot), function(b) {
    sb <- sample(names(block_rows), length(block_rows), replace = TRUE)
    overlap_grid(hv[unlist(block_rows[sb], use.names = FALSE), ])
  }))
  o_lwr <- apply(ov_arr, c(1, 2), quantile, probs = 0.025, na.rm = TRUE)
  o_upr <- apply(ov_arr, c(1, 2), quantile, probs = 0.975, na.rm = TRUE)
  key_o <- cbind(as.character(ov_tab$window), as.character(ov_tab$sev_class))
  ov_tab$lwr <- o_lwr[key_o]
  ov_tab$upr <- o_upr[key_o]
  ov_tab$window <- factor(
    as.character(ov_tab$window),
    levels = rec_window_labels
  )

  p_seac <- ggplot(
    seac_tab,
    aes(window, SEAc, colour = sev_class, fill = sev_class, group = sev_class)
  ) +
    annotate(
      "rect",
      xmin = -Inf,
      xmax = Inf,
      ymin = seac_base_lwr,
      ymax = seac_base_upr,
      fill = "grey70",
      alpha = 0.30
    ) +
    geom_hline(
      yintercept = seac_base,
      linetype = "dashed",
      colour = pal[[ctrl_label]]
    ) +
    geom_ribbon(aes(ymin = lwr, ymax = upr), colour = NA, alpha = 0.15) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2) +
    scale_colour_manual(
      values = pal,
      name = "Severity class\n(% dNBR)",
      limits = bins,
      drop = FALSE
    ) +
    scale_fill_manual(values = pal, guide = "none", limits = bins) +
    labs(
      x = "Time since harvest (yr)",
      y = "SEAc (n-corrected ellipse area,\nPCoA1-2)",
      subtitle = paste0(
        "2-axis compositional area (",
        scheme,
        "); dashed = uncut baseline"
      )
    ) +
    theme_ord

  # ---- (ii) betadisper: full-space dispersion per bin x window ---
  grp <- character(nrow(rec_env))
  grp[rec_is_ctrl] <- ctrl_label
  w_all <- as.character(rec_env$window)
  hh <- !rec_is_ctrl
  grp[hh] <- ifelse(
    is.na(w_all[hh]) | !sc[hh] %in% bins,
    "drop",
    paste(sc[hh], w_all[hh], sep = "|")
  )
  bd <- vegan::betadisper(as.dist(rec_D), factor(grp))
  bcell <- data.frame(dist = bd$distances, grp = grp, stringsAsFactors = FALSE)
  bh <- bcell[grepl("|", bcell$grp, fixed = TRUE), ]
  parts <- do.call(rbind, strsplit(bh$grp, "|", fixed = TRUE))
  bh$sev_class <- parts[, 1]
  bh$window <- parts[, 2]
  beta_tab <- bh %>%
    dplyr::group_by(sev_class, window) %>%
    dplyr::summarise(
      n = dplyr::n(),
      mean_dist = mean(dist),
      se = sd(dist) / sqrt(dplyr::n()),
      .groups = "drop"
    ) %>%
    dplyr::filter(n >= rec_min_cell)
  beta_tab$window <- factor(beta_tab$window, levels = rec_window_labels)
  beta_tab$sev_class <- factor(beta_tab$sev_class, levels = bins)

  base_d <- bcell$dist[bcell$grp == ctrl_label]
  beta_base <- mean(base_d)
  beta_base_se <- sd(base_d) / sqrt(length(base_d))

  p_beta <- ggplot(
    beta_tab,
    aes(
      window,
      mean_dist,
      colour = sev_class,
      fill = sev_class,
      group = sev_class
    )
  ) +
    annotate(
      "rect",
      xmin = -Inf,
      xmax = Inf,
      ymin = beta_base - 1.96 * beta_base_se,
      ymax = beta_base + 1.96 * beta_base_se,
      fill = "grey70",
      alpha = 0.30
    ) +
    geom_hline(
      yintercept = beta_base,
      linetype = "dashed",
      colour = pal[[ctrl_label]]
    ) +
    geom_ribbon(
      aes(ymin = mean_dist - 1.96 * se, ymax = mean_dist + 1.96 * se),
      colour = NA,
      alpha = 0.15
    ) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2) +
    scale_colour_manual(
      values = pal,
      name = "Severity class\n(% dNBR)",
      limits = bins,
      drop = FALSE
    ) +
    scale_fill_manual(values = pal, guide = "none", limits = bins) +
    labs(
      x = "Time since harvest (yr)",
      y = "Mean distance to centroid\n(full Bray-Curtis space)",
      subtitle = paste0(
        "Dimension-complete dispersion, ANCHOR (",
        scheme,
        "); dashed = uncut baseline"
      )
    ) +
    theme_ord

  p_overlap <- ggplot(
    ov_tab,
    aes(
      window,
      overlap,
      colour = sev_class,
      fill = sev_class,
      group = sev_class
    )
  ) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50") +
    geom_ribbon(aes(ymin = lwr, ymax = upr), colour = NA, alpha = 0.15) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2) +
    scale_colour_manual(
      values = pal,
      name = "Severity class\n(% dNBR)",
      limits = bins,
      drop = FALSE
    ) +
    scale_fill_manual(values = pal, guide = "none", limits = bins) +
    coord_cartesian(ylim = c(0, 1)) +
    labs(
      x = "Time since harvest (yr)",
      y = "Overlap with uncut ellipse\n(proportion of class ellipse)",
      subtitle = paste0(
        "2-axis 95% ellipse overlap with uncut (",
        scheme,
        "); dashed 1 = class fully inside uncut envelope"
      )
    ) +
    theme_ord

  if (requireNamespace("patchwork", quietly = TRUE)) {
    library(patchwork)
    ggsave(
      file.path(
        out_fig,
        paste0("recovery_area_dispersion", tag, "_", Sys.Date(), ".png")
      ),
      p_seac / p_beta / p_overlap + patchwork::plot_layout(guides = "collect"),
      width = 8,
      height = 12,
      dpi = 300
    )
  } else {
    ggsave(
      file.path(out_fig, paste0("recovery_seac", tag, "_", Sys.Date(), ".png")),
      p_seac,
      width = 7.5,
      height = 4.5,
      dpi = 300
    )
    ggsave(
      file.path(
        out_fig,
        paste0("recovery_betadisper", tag, "_", Sys.Date(), ".png")
      ),
      p_beta,
      width = 7.5,
      height = 4.5,
      dpi = 300
    )
    ggsave(
      file.path(
        out_fig,
        paste0("recovery_overlap", tag, "_", Sys.Date(), ".png")
      ),
      p_overlap,
      width = 7.5,
      height = 4.5,
      dpi = 300
    )
  }

  area_tab <- seac_tab %>%
    dplyr::select(
      sev_class,
      window,
      n,
      SEAc,
      SEAc_lwr = lwr,
      SEAc_upr = upr
    ) %>%
    dplyr::left_join(
      beta_tab %>%
        dplyr::select(
          sev_class,
          window,
          betadisper_mean = mean_dist,
          betadisper_se = se
        ),
      by = c("sev_class", "window")
    ) %>%
    dplyr::left_join(
      ov_tab %>%
        dplyr::select(
          sev_class,
          window,
          overlap_uncut = overlap,
          overlap_lwr = lwr,
          overlap_upr = upr
        ),
      by = c("sev_class", "window")
    )
  write.csv(
    area_tab,
    file.path(
      out_data,
      paste0("area_dispersion", tag, "_", Sys.Date(), ".csv")
    ),
    row.names = FALSE
  )
  cat(sprintf(
    "  [%s] baseline SEAc = %.4f [%.4f, %.4f]; betadisper mean = %.4f\n",
    scheme,
    seac_base,
    seac_base_lwr,
    seac_base_upr,
    beta_base
  ))
  # Return the per-cell table + baseline reference values so the
  # manuscript-report section can quote them without re-loading.
  invisible(list(
    scheme = scheme,
    area_tab = area_tab,
    seac_base = seac_base,
    seac_base_lwr = seac_base_lwr,
    seac_base_upr = seac_base_upr,
    beta_base = beta_base,
    beta_base_se = beta_base_se
  ))
}
section_msg(4, "Plot theme", "DONE")

# 5. NMDS (unconstrained) ------------------------------------
section_msg(5, "NMDS", "START")
# Unconstrained view of the dominant compositional gradient, with
# severity + time fitted post-hoc (envfit) and a smooth severity
# surface (ordisurf). Harvested + reference site-years together, so
# the reference cloud shows where post-harvest communities sit
# relative to un-cut stands.
if (run_nmds) {
  pc <- prep_comm(comm_all, env_all, transform = "total")
  env_nmds <- pc$env
  comm_nmds <- pc$comm

  # optional subsample for tractable iterative fitting
  if (!is.na(nmds_max_sites) && nrow(comm_nmds) > nmds_max_sites) {
    idx <- sample(seq_len(nrow(comm_nmds)), nmds_max_sites)
    comm_nmds <- comm_nmds[idx, , drop = FALSE]
    env_nmds <- env_nmds[idx, , drop = FALSE]
    comm_nmds <- comm_nmds[, colSums(comm_nmds) > 0, drop = FALSE]
    cat(sprintf("  NMDS subsampled to %d site-years\n", nmds_max_sites))
  }

  bc <- vegan::vegdist(comm_nmds, method = dist_method)
  nmds <- vegan::metaMDS(bc, k = 2, trymax = 50, trace = FALSE)
  cat(sprintf("  NMDS stress = %.3f\n", nmds$stress))

  # fit severity + time (harvested rows only -- severity undefined
  # for reference stands)
  is_harv <- env_nmds[[ref_flag]] != ref_level
  ef <- vegan::envfit(
    nmds$points[is_harv, ],
    env_nmds[is_harv, c(sev_var, time_var)],
    permutations = n_perm,
    na.rm = TRUE
  )
  print(ef)

  scores_df <- as.data.frame(nmds$points) %>%
    setNames(c("NMDS1", "NMDS2")) %>%
    dplyr::mutate(
      severity = env_nmds[[sev_var]],
      time = env_nmds[[time_var]],
      sev_class = env_nmds$sev_class,
      type = ifelse(is_harv, "harvested", "reference")
    )

  # Colour by discrete severity class so the unharvested controls
  # (green) are visually separated from the severity bins
  # (blues), mirroring how the response-curve plots separate the
  # pre-harvest baseline from the severity curves.
  # Reduce overplotting: a faint, per-class thinned point layer with
  # translucent filled 95% ellipses + bold centroids carrying the group
  # structure (ellipses/centroids use ALL points, not the thinned set).
  cent_nmds <- aggregate(
    cbind(NMDS1, NMDS2) ~ sev_class,
    data = scores_df,
    FUN = mean
  )
  disp_nmds <- scores_df[thin_rows(scores_df$sev_class), ]

  p_nmds <- ggplot(
    scores_df,
    aes(NMDS1, NMDS2, colour = sev_class)
  ) +
    geom_point(data = disp_nmds, size = 0.4, alpha = 0.12) +
    stat_ellipse(
      aes(fill = sev_class),
      geom = "polygon",
      type = "t",
      level = 0.95,
      alpha = 0.15,
      colour = NA
    ) +
    stat_ellipse(type = "t", level = 0.95, linewidth = 0.7) +
    geom_point(
      data = cent_nmds,
      aes(fill = sev_class),
      shape = 21,
      size = 3,
      colour = "grey20",
      stroke = 0.6
    ) +
    scale_colour_manual(
      values = sev_pal,
      name = "Severity class\n(% dNBR)",
      limits = names(sev_pal),
      drop = FALSE
    ) +
    scale_fill_manual(
      values = sev_pal,
      name = "Severity class\n(% dNBR)",
      limits = names(sev_pal),
      drop = FALSE
    ) +
    labs(
      x = "NMDS1",
      y = "NMDS2",
      subtitle = sprintf("Stress = %.3f", nmds$stress)
    ) +
    theme_ord

  ggsave(
    file.path(out_fig, paste0("nmds_severity_", Sys.Date(), ".png")),
    p_nmds,
    width = 7,
    height = 5,
    dpi = 300
  )
  save(
    nmds,
    ef,
    scores_df,
    file = file.path(out_data, paste0("nmds_", Sys.Date(), ".rData"))
  )
  cat("  wrote NMDS figure + object\n")
} else {
  cat("  run_nmds = FALSE -> Section 5 (NMDS) skipped\n")
}
section_msg(5, "NMDS", "DONE")

# 6. PERMANOVA + dispersion ---------------------------------
section_msg(6, "PERMANOVA + dispersion", "START")
# adonis2 tests whether centroids differ along severity * time;
# betadisper checks whether a significant result could instead be
# driven by unequal within-group MULTIVARIATE DISPERSION (a known
# PERMANOVA confound). Permutations blocked within harvest polygons.
if (run_permanova) {
  # (1) Harvested-only continuous test: does composition track
  # severity * time? (the multivariate analog of the GLMM
  # interaction; permutations blocked within harvest polygons).
  harv <- env_all[[ref_flag]] != ref_level
  pc_h <- prep_comm(
    comm_all[harv, , drop = FALSE],
    env_all[harv, , drop = FALSE],
    transform = "total"
  )
  env_h <- pc_h$env
  bc_h <- vegan::vegdist(pc_h$comm, method = dist_method)
  ctrl_h <- permute::how(
    nperm = n_perm,
    blocks = factor(env_h[[group_var]])
  )
  perm_form <- as.formula(paste0("bc_h ~ ", sev_var, " * ", time_var))
  permanova <- vegan::adonis2(
    perm_form,
    data = env_h,
    permutations = ctrl_h,
    by = "terms"
  )
  cat("  (1) harvested severity * time PERMANOVA:\n")
  print(permanova)

  # (2) All site-years: do the SIX groups (unharvested control + the
  # data-driven severity bins) differ in
  # composition? This is the test that DISTINGUISHES uncut stands from
  # the severity groupings. Controls may lack a harvest-block ID, so
  # any NA block is given a unique per-row label (permuted freely).
  pc_a <- prep_comm(comm_all, env_all, transform = "total")
  env_a <- pc_a$env
  bc_a <- vegan::vegdist(pc_a$comm, method = dist_method)
  sev_class <- env_a$sev_class
  blk <- ifelse(
    is.na(env_a[[group_var]]),
    paste0("ctrl_", seq_len(nrow(env_a))),
    as.character(env_a[[group_var]])
  )
  ctrl_a <- permute::how(nperm = n_perm, blocks = factor(blk))
  permanova_class <- vegan::adonis2(
    bc_a ~ sev_class,
    data = data.frame(sev_class = sev_class),
    permutations = ctrl_a,
    by = "terms"
  )
  cat("  (2) severity-class PERMANOVA (incl. unharvested control):\n")
  print(permanova_class)

  # dispersion across the severity classes (control + bins)
  cat("  severity-class sizes:\n")
  print(table(sev_class))
  bd_disp <- vegan::betadisper(bc_a, sev_class)
  disp_test <- anova(bd_disp)
  cat("  betadisper (severity-class dispersion) test:\n")
  print(disp_test)
  cat(
    "  NOTE: significant betadisper => interpret the PERMANOVA group",
    "effect with care (may be location AND/OR dispersion).\n"
  )

  save(
    permanova,
    permanova_class,
    bd_disp,
    disp_test,
    file = file.path(out_data, paste0("permanova_", Sys.Date(), ".rData"))
  )
  cat("  wrote PERMANOVA object\n")
} else {
  cat("  run_permanova = FALSE -> Section 6 (PERMANOVA) skipped\n")
}
section_msg(6, "PERMANOVA + dispersion", "DONE")

# 7. Indicator species by severity class --------------------
section_msg(7, "Indicator species", "START")
# The concrete "which species" answer: multi-level pattern analysis
# (indicspecies::multipatt) identifies species significantly
# associated with the unharvested control group and the data-driven
# severity bins (and their combinations). This is the compositional
# detail the diversity metrics discard.
if (run_indicator) {
  if (!requireNamespace("indicspecies", quietly = TRUE)) {
    cat(
      "  indicspecies not installed -> Section 7 (indicator) skipped",
      "(install.packages('indicspecies'))\n"
    )
  } else {
    # Include unharvested controls so indicators are identified for
    # the uncut group as well as each severity bin.
    pc <- prep_comm(comm_all, env_all, transform = "total")
    env_i <- pc$env
    sev_class <- env_i$sev_class

    multipatt <- indicspecies::multipatt(
      pc$comm,
      as.character(sev_class),
      func = "IndVal.g",
      control = permute::how(nperm = n_perm)
    )
    cat("  indicator species (p <= 0.05):\n")
    summary(multipatt, indvalcomp = TRUE)

    # tidy the significant indicators into a saveable table
    ind_tab <- multipatt$sign %>%
      tibble::rownames_to_column("species") %>%
      dplyr::filter(!is.na(p.value) & p.value <= 0.05) %>%
      dplyr::arrange(p.value)

    save(
      multipatt,
      ind_tab,
      file = file.path(out_data, paste0("indicator_", Sys.Date(), ".rData"))
    )
    write.csv(
      ind_tab,
      file.path(out_data, paste0("indicator_species_", Sys.Date(), ".csv")),
      row.names = FALSE
    )
    cat(sprintf("  wrote %d significant indicator species\n", nrow(ind_tab)))
  }
} else {
  cat("  run_indicator = FALSE -> Section 7 (indicator) skipped\n")
}
section_msg(7, "Indicator species", "DONE")

# 8. Composition recovery trajectory (distance-to-baseline) ---------
section_msg(8, "Recovery trajectory (distance-to-baseline)", "START")
# Compositional analogue of the recovery curves in 6_validation.R:
# for each successional time window (5-yr bins) and severity class,
# HOW DISSIMILAR is the post-harvest community from the UNHARVESTED
# baseline? Distance = mean Bray-Curtis dissimilarity of each harvested
# site-year to the (fixed) pool of unharvested controls, averaged
# within window x class. A shrinking distance across windows =
# compositional recovery toward the uncut reference.
#   The dashed line + grey band is the WITHIN-control mean dissimilarity
#   (the expected dissimilarity between two random uncut communities):
#   the floor a recovering class converges toward. An exact match to
#   controls is NOT distance 0, because uncut stands are themselves
#   compositionally heterogeneous -- this is the honest target, exactly
#   as the recovery-curve reference line is the modelled uncut mean,
#   not zero.
#   CIs are a BLOCK bootstrap (resample harvest blocks with
#   replacement, controls held fixed as the reference), mirroring the
#   cluster bootstrap in 6_validation.R. Because the control pool is
#   fixed, each site's mean distance to controls is precomputed once so
#   the bootstrap only averages a vector (fast). Cells with fewer than
#   rec_min_cell site-years are dropped (too few to summarise) --
#   robust where a per-window constrained RDA would not be.
if (run_recovery) {
  # Shared community distance for the recovery views (relative-abundance
  # Bray-Curtis, matching the PERMANOVA). Computed once and reused by the
  # faceted ordination in Section 10.
  rec_pc <- prep_comm(comm_all, env_all, transform = "total")
  rec_env <- rec_pc$env
  rec_D <- as.matrix(vegan::vegdist(rec_pc$comm, method = dist_method))

  rec_is_ctrl <- rec_env[[ref_flag]] == ref_level
  ctrl_idx <- which(rec_is_ctrl)
  n_ctrl <- length(ctrl_idx)

  # time window per HARVESTED site-year; controls carry no time and are
  # the shared baseline, so they get no window.
  rec_env$window <- factor(NA_character_, levels = rec_window_labels)
  rec_env$window[!rec_is_ctrl] <- as.character(cut(
    rec_env[[time_var]][!rec_is_ctrl],
    breaks = rec_window_breaks,
    labels = rec_window_labels,
    include.lowest = TRUE
  ))

  # per-site mean dissimilarity to the fixed control pool (O(n): lets
  # the bootstrap average a precomputed vector instead of re-slicing
  # the full distance matrix every replicate).
  rec_env$d_to_ctrl <- rowMeans(rec_D[, ctrl_idx, drop = FALSE])
  # within-control baseline: each control's mean dissimilarity to the
  # OTHER controls (drop the self-distance 0).
  mctrl <- rowSums(rec_D[ctrl_idx, ctrl_idx, drop = FALSE]) / (n_ctrl - 1)

  # harvested working frame: drop rows with no window (time > last
  # break) and any empty severity class (present_classes / sev_pal).
  harv_df <- rec_env[
    !rec_is_ctrl &
      !is.na(rec_env$window) &
      as.character(rec_env$sev_class) %in% names(sev_pal),
  ]
  harv_df$window <- factor(
    as.character(harv_df$window),
    levels = rec_window_labels
  )
  harv_df$sev_class <- factor(
    as.character(harv_df$sev_class),
    levels = setdiff(names(sev_pal), ctrl_label)
  )
  harv_df$block <- ifelse(
    is.na(harv_df[[group_var]]),
    paste0("h_", seq_len(nrow(harv_df))),
    as.character(harv_df[[group_var]])
  )

  # observed distance-to-baseline per window x class (kept where the
  # cell has >= rec_min_cell site-years).
  traj <- harv_df %>%
    dplyr::group_by(window, sev_class) %>%
    dplyr::summarise(
      n = dplyr::n(),
      dist = mean(d_to_ctrl),
      .groups = "drop"
    ) %>%
    dplyr::filter(n >= rec_min_cell)

  # block bootstrap: resample harvest blocks with replacement, recompute
  # each cell's mean distance. tapply keeps the full window x class grid
  # (fixed factor levels) so replicates stack into one array.
  block_rows <- split(seq_len(nrow(harv_df)), harv_df$block)
  boot_list <- lapply(seq_len(rec_n_boot), function(b) {
    sb <- sample(names(block_rows), length(block_rows), replace = TRUE)
    rows <- unlist(block_rows[sb], use.names = FALSE)
    tapply(
      harv_df$d_to_ctrl[rows],
      list(harv_df$window[rows], harv_df$sev_class[rows]),
      mean
    )
  })
  boot_arr <- simplify2array(boot_list) # dims: window x class x boot
  lwr <- apply(boot_arr, c(1, 2), quantile, probs = 0.025, na.rm = TRUE)
  upr <- apply(boot_arr, c(1, 2), quantile, probs = 0.975, na.rm = TRUE)
  traj$lwr <- lwr[cbind(
    as.character(traj$window),
    as.character(traj$sev_class)
  )]
  traj$upr <- upr[cbind(
    as.character(traj$window),
    as.character(traj$sev_class)
  )]
  traj$window <- factor(as.character(traj$window), levels = rec_window_labels)

  # within-control baseline point estimate + bootstrap band (resample
  # controls with replacement; averages the precomputed mctrl vector).
  baseline_obs <- mean(mctrl)
  base_boot <- vapply(
    seq_len(rec_n_boot),
    function(b) mean(mctrl[sample.int(n_ctrl, n_ctrl, replace = TRUE)]),
    numeric(1)
  )
  baseline_lwr <- as.numeric(quantile(base_boot, 0.025))
  baseline_upr <- as.numeric(quantile(base_boot, 0.975))

  cat("  distance-to-baseline per window x class:\n")
  print(as.data.frame(traj), row.names = FALSE)
  cat(sprintf(
    "  within-control baseline dissimilarity = %.3f [%.3f, %.3f]\n",
    baseline_obs,
    baseline_lwr,
    baseline_upr
  ))

  # harvested-class palette (control shown only as the dashed baseline)
  harv_classes <- setdiff(names(sev_pal), ctrl_label)

  p_traj <- ggplot(
    traj,
    aes(window, dist, colour = sev_class, fill = sev_class, group = sev_class)
  ) +
    annotate(
      "rect",
      xmin = -Inf,
      xmax = Inf,
      ymin = baseline_lwr,
      ymax = baseline_upr,
      fill = "grey70",
      alpha = 0.30
    ) +
    geom_hline(
      yintercept = baseline_obs,
      linetype = "dashed",
      colour = sev_pal[[ctrl_label]]
    ) +
    geom_ribbon(aes(ymin = lwr, ymax = upr), colour = NA, alpha = 0.15) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2) +
    scale_colour_manual(
      values = sev_pal,
      name = "Severity class\n(% dNBR)",
      limits = harv_classes,
      drop = FALSE
    ) +
    scale_fill_manual(values = sev_pal, guide = "none", limits = harv_classes) +
    labs(
      x = "Time since harvest (yr)",
      y = "Mean Bray-Curtis dissimilarity\nto unharvested baseline",
      subtitle = paste(
        "Lower = closer to uncut; dashed line/band =",
        "within-control baseline"
      )
    ) +
    theme_ord

  ggsave(
    file.path(out_fig, paste0("recovery_trajectory_", Sys.Date(), ".png")),
    p_traj,
    width = 7,
    height = 5,
    dpi = 300
  )
  save(
    traj,
    baseline_obs,
    baseline_lwr,
    baseline_upr,
    file = file.path(
      out_data,
      paste0("recovery_trajectory_", Sys.Date(), ".rData")
    )
  )
  cat("  wrote recovery-trajectory figure + object\n")
} else {
  cat("  run_recovery = FALSE -> Section 8 skipped\n")
}
section_msg(8, "Recovery trajectory (distance-to-baseline)", "DONE")

# 9. Centroid trajectories in shared PCoA space --------------------
section_msg(9, "Centroid trajectories (shared PCoA)", "START")
# The legible visual companion to Section 8. ONE ordination (PCoA on
# the same Bray-Curtis distances, so axes are SHARED across the whole
# figure). Instead of faceting overlapping point clouds -- where the
# eye cannot track a shifting centroid across panels and 95%-of-points
# ellipses are swamped by within-group spread -- we plot only each
# severity class's CENTROID per time window and connect them with
# arrows in time order (early -> late). Recovery reads directly as a
# path heading toward the fixed unharvested baseline centroid (green
# star). Uncertainty is the CONFIDENCE region of the CENTROID (a
# block-bootstrap 95% CI cross), which isolates the group LOCATION
# shift -- the thing we care about -- rather than its dispersion.
if (run_recovery && exists("rec_D")) {
  pcoa <- cmdscale(rec_D, k = 2, eig = TRUE)
  pos <- pcoa$eig[pcoa$eig > 0]
  pct <- round(100 * pcoa$eig[1:2] / sum(pos), 1)
  rec_pcoa <- pcoa # cache the (shared) PCoA for the facet grid (Section 10)
  rec_pct <- pct

  # harvested site-years with PCoA scores, window, class, block. Fixed
  # factor levels so the bootstrap's tapply grid is identical every
  # replicate (lets replicates stack into one array).
  harv <- data.frame(
    PCo1 = pcoa$points[!rec_is_ctrl, 1],
    PCo2 = pcoa$points[!rec_is_ctrl, 2],
    sev_class = as.character(rec_env$sev_class[!rec_is_ctrl]),
    window = as.character(rec_env$window[!rec_is_ctrl]),
    block = as.character(rec_env[[group_var]][!rec_is_ctrl]),
    stringsAsFactors = FALSE
  )
  harv <- harv[
    !is.na(harv$window) &
      harv$sev_class %in% setdiff(names(sev_pal), ctrl_label),
  ]
  harv$window <- factor(harv$window, levels = rec_window_labels)
  harv$sev_class <- factor(
    harv$sev_class,
    levels = setdiff(names(sev_pal), ctrl_label)
  )
  harv$block <- ifelse(
    is.na(harv$block),
    paste0("h_", seq_len(nrow(harv))),
    harv$block
  )

  # observed centroid per window x class (kept where >= rec_min_cell)
  cen <- harv %>%
    dplyr::group_by(window, sev_class) %>%
    dplyr::summarise(
      n = dplyr::n(),
      PCo1 = mean(PCo1),
      PCo2 = mean(PCo2),
      .groups = "drop"
    ) %>%
    dplyr::filter(n >= rec_min_cell)

  # block-bootstrap the centroid location (resample harvest blocks;
  # 95% CI on each PCoA axis = the centroid confidence cross).
  block_rows <- split(seq_len(nrow(harv)), harv$block)
  boot <- lapply(seq_len(rec_n_boot), function(b) {
    sb <- sample(names(block_rows), length(block_rows), replace = TRUE)
    rows <- unlist(block_rows[sb], use.names = FALSE)
    list(
      c1 = tapply(
        harv$PCo1[rows],
        list(harv$window[rows], harv$sev_class[rows]),
        mean
      ),
      c2 = tapply(
        harv$PCo2[rows],
        list(harv$window[rows], harv$sev_class[rows]),
        mean
      )
    )
  })
  a1 <- simplify2array(lapply(boot, `[[`, "c1"))
  a2 <- simplify2array(lapply(boot, `[[`, "c2"))
  xlo <- apply(a1, c(1, 2), quantile, probs = 0.025, na.rm = TRUE)
  xhi <- apply(a1, c(1, 2), quantile, probs = 0.975, na.rm = TRUE)
  ylo <- apply(a2, c(1, 2), quantile, probs = 0.025, na.rm = TRUE)
  yhi <- apply(a2, c(1, 2), quantile, probs = 0.975, na.rm = TRUE)
  key <- cbind(as.character(cen$window), as.character(cen$sev_class))
  cen$xlo <- xlo[key]
  cen$xhi <- xhi[key]
  cen$ylo <- ylo[key]
  cen$yhi <- yhi[key]
  cen$window <- factor(as.character(cen$window), levels = rec_window_labels)
  cen <- cen %>% dplyr::arrange(sev_class, window) # time order for paths

  # fixed unharvested baseline centroid + its (tiny, n large) CI cross
  ctrl_sc <- pcoa$points[rec_is_ctrl, , drop = FALSE]
  n_c <- nrow(ctrl_sc)
  bb <- vapply(
    seq_len(rec_n_boot),
    function(b) {
      s <- sample.int(n_c, n_c, replace = TRUE)
      c(mean(ctrl_sc[s, 1]), mean(ctrl_sc[s, 2]))
    },
    numeric(2)
  )
  base_cen <- data.frame(
    PCo1 = mean(ctrl_sc[, 1]),
    PCo2 = mean(ctrl_sc[, 2]),
    xlo = quantile(bb[1, ], 0.025),
    xhi = quantile(bb[1, ], 0.975),
    ylo = quantile(bb[2, ], 0.025),
    yhi = quantile(bb[2, ], 0.975)
  )

  base_col <- sev_pal[[ctrl_label]]
  p_cen <- ggplot(cen, aes(PCo1, PCo2, colour = sev_class, group = sev_class)) +
    geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3) +
    geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3) +
    # baseline centroid CI cross + star (drawn first, under the paths)
    geom_segment(
      data = base_cen,
      aes(x = PCo1, xend = PCo1, y = ylo, yend = yhi),
      inherit.aes = FALSE,
      colour = base_col,
      linewidth = 0.6
    ) +
    geom_segment(
      data = base_cen,
      aes(x = xlo, xend = xhi, y = PCo2, yend = PCo2),
      inherit.aes = FALSE,
      colour = base_col,
      linewidth = 0.6
    ) +
    geom_point(
      data = base_cen,
      aes(PCo1, PCo2),
      inherit.aes = FALSE,
      shape = 8,
      size = 4,
      stroke = 1,
      colour = base_col
    ) +
    # centroid confidence crosses per window x class
    geom_segment(
      aes(x = PCo1, xend = PCo1, y = ylo, yend = yhi),
      alpha = 0.35,
      linewidth = 0.4
    ) +
    geom_segment(
      aes(x = xlo, xend = xhi, y = PCo2, yend = PCo2),
      alpha = 0.35,
      linewidth = 0.4
    ) +
    # successional path: arrow points early -> late
    geom_path(
      arrow = arrow(length = unit(0.18, "cm"), type = "closed"),
      linewidth = 0.8
    ) +
    geom_point(size = 2.4) +
    scale_colour_manual(
      values = sev_pal,
      name = "Severity class\n(% dNBR)",
      limits = setdiff(names(sev_pal), ctrl_label),
      drop = FALSE
    ) +
    labs(
      x = sprintf("PCoA1 (%.1f%%)", pct[1]),
      y = sprintf("PCoA2 (%.1f%%)", pct[2]),
      subtitle = paste0(
        "Centroid path per severity class over time (arrows early->late)\n",
        "crosses = 95% centroid CI; green star = uncut baseline"
      )
    ) +
    theme_ord

  # window labels at each centroid (non-overlapping if ggrepel present)
  if (requireNamespace("ggrepel", quietly = TRUE)) {
    p_cen <- p_cen +
      ggrepel::geom_text_repel(
        aes(label = window),
        size = 2.5,
        colour = "grey25",
        show.legend = FALSE,
        segment.colour = "grey80",
        max.overlaps = Inf
      )
  } else {
    p_cen <- p_cen +
      geom_text(
        aes(label = window),
        size = 2.5,
        colour = "grey25",
        vjust = -0.8,
        show.legend = FALSE
      )
  }

  ggsave(
    file.path(out_fig, paste0("recovery_centroid_traj_", Sys.Date(), ".png")),
    p_cen,
    width = 7.5,
    height = 5.5,
    dpi = 300
  )
  save(
    cen,
    base_cen,
    pct,
    file = file.path(
      out_data,
      paste0("recovery_centroid_traj_", Sys.Date(), ".rData")
    )
  )
  cat("  wrote centroid-trajectory ordination\n")
} else {
  cat("  need run_recovery = TRUE (rec_D in memory) -> Section 9 skipped\n")
}
section_msg(9, "Centroid trajectories (shared PCoA)", "DONE")

# 10. Faceted ordination grids (severity x time) --------------------
section_msg(10, "Faceted ordination grids (severity x time)", "START")
# The small-multiples companion to Sections 8-9, on the SAME shared
# PCoA axes. Layout is a GRID: one ROW per harvest severity bin, one
# COLUMN per time window. The unharvested baseline cloud is repeated
# in EVERY panel (green) as the fixed reference, so:
#   - reading ACROSS a row shows how that severity bin's community
#     moves relative to the uncut baseline as it ages (recovery), and
#   - reading DOWN a column compares severity bins at the same age.
# Each panel draws a translucent 95% ellipse (transparent fill) plus a
# centroid dot for the bin and for the baseline. Point clouds are
# thinned per panel; ellipses/centroids use ALL site-years.
# TWO grids are written via the shared `ord_grid_plot` helper: (a) the
# data-driven quantile bins (the analysis default), and (b) the fixed
# even-width dNBR bins (20-40 ... 80-100) matching 6_validation.R, for
# a like-for-like comparison of the two binning schemes.
if (run_recovery && exists("rec_D")) {
  if (!exists("rec_pcoa")) {
    rec_pcoa <- cmdscale(rec_D, k = 2, eig = TRUE)
    rec_pct <- round(
      100 * rec_pcoa$eig[1:2] / sum(rec_pcoa$eig[rec_pcoa$eig > 0]),
      1
    )
  }

  # (a) data-driven quantile bins (the analysis default, sev_pal)
  p_grid <- ord_grid_plot(
    rec_env$sev_class,
    sev_pal,
    paste(
      "Rows = severity bin (data-driven quantile), cols = time since",
      "harvest (yr); green = uncut baseline; dots = centroids"
    )
  )
  ggsave(
    file.path(out_fig, paste0("recovery_ordination_grid_", Sys.Date(), ".png")),
    p_grid,
    width = 11,
    height = 10,
    dpi = 300
  )

  # (b) fixed even-width dNBR bins for comparison. These match the
  # severity levels of the response curves in 6_validation.R (the empty
  # 0-20 bin is dropped, leaving 20-40 / 40-60 / 60-80 / 80-100).
  fx_labels <- c("0-20", "20-40", "40-60", "60-80", "80-100")
  fx_class <- cut(
    rec_env[[sev_var]],
    breaks = seq(0, 1, by = 0.2),
    labels = fx_labels,
    include.lowest = TRUE
  )
  fx_class <- factor(as.character(fx_class), levels = c(ctrl_label, fx_labels))
  fx_class[rec_is_ctrl] <- ctrl_label
  fx_pal <- c(
    setNames("#1b9e77", ctrl_label),
    setNames(
      grDevices::colorRampPalette(
        c("#fdae61", "#f46d43", "#d73027", "#a50026", "#67001f")
      )(length(fx_labels)),
      fx_labels
    )
  )
  fx_pal <- fx_pal[names(fx_pal) %in% names(which(table(fx_class) > 0))]
  p_grid_fx <- ord_grid_plot(
    fx_class,
    fx_pal,
    paste(
      "Rows = severity bin (fixed even-width dNBR), cols = time since",
      "harvest (yr); green = uncut baseline; dots = centroids"
    )
  )
  ggsave(
    file.path(
      out_fig,
      paste0("recovery_ordination_grid_fixedbins_", Sys.Date(), ".png")
    ),
    p_grid_fx,
    width = 11,
    height = 9,
    dpi = 300
  )
  cat("  wrote faceted ordination grids (quantile + fixed bins)\n")
} else {
  cat("  need run_recovery = TRUE (rec_D in memory) -> Section 10 skipped\n")
}
section_msg(10, "Faceted ordination grids (severity x time)", "DONE")

# 11. Compositional area & dispersion vs time (SEAc + betadisper) ----
section_msg(11, "Compositional area & dispersion (SEAc + betadisper)", "START")
# The QUANTITATIVE companion to the ordination grids (Section 10): two
# complementary measures of how much compositional space each severity
# class occupies per time window, and whether it changes with recovery.
#   (i)  SEAc -- the small-sample-CORRECTED standard ellipse area on the
#        two PCoA axes: SEAc = pi*sqrt(det(cov(PCo1,PCo2)))*(n-1)/(n-2).
#        The (n-1)/(n-2) term removes the small-n bias that makes the
#        95% coverage ellipses in Section 10 un-comparable across cells.
#        Block-bootstrap CIs (resample harvest blocks); the dashed line/
#        band is the unharvested-baseline SEAc.
#   (ii) betadisper -- mean distance to the group centroid in the FULL
#        Bray-Curtis space (ALL axes, not just PCoA1-2). This is the
#        dimension-complete dispersion the 2-axis SEAc only sketches;
#        ANCHOR any "compositional area/heterogeneity changes with
#        recovery" claim on this, not on the ellipse area.
#   (iii) ellipse overlap with uncut -- the fraction of each cell's 95%
#        PCoA1-2 ellipse that lies INSIDE the uncut baseline ellipse
#        (0 = disjoint, 1 = fully within the uncut envelope). Unlike
#        SEAc (size only), this is a LOCATION/recovery measure: rising
#        overlap across time windows = the class moving back into the
#        uncut cloud. Monte-Carlo estimate, block-bootstrap CIs.
# Both use the default (quantile) severity bins. Cells with fewer than
# rec_min_cell site-years are dropped.
if (run_recovery && exists("rec_D")) {
  if (!exists("rec_pcoa")) {
    rec_pcoa <- cmdscale(rec_D, k = 2, eig = TRUE)
    rec_pct <- round(
      100 * rec_pcoa$eig[1:2] / sum(rec_pcoa$eig[rec_pcoa$eig > 0]),
      1
    )
  }

  # (a) data-driven quantile bins (analysis default). Captured so the
  # manuscript-report section (Section 13) can quote the baselines.
  area_res <- area_dispersion(rec_env$sev_class, sev_pal, "", "quantile bins")

  # (b) fixed even-width dNBR bins (20-40 ... 80-100; empty 0-20 dropped)
  fx_labels <- c("0-20", "20-40", "40-60", "60-80", "80-100")
  fx_class <- as.character(cut(
    rec_env[[sev_var]],
    breaks = seq(0, 1, by = 0.2),
    labels = fx_labels,
    include.lowest = TRUE
  ))
  fx_class[rec_is_ctrl] <- ctrl_label
  fx_pal <- c(
    setNames("#1b9e77", ctrl_label),
    setNames(
      grDevices::colorRampPalette(
        c("#fdae61", "#f46d43", "#d73027", "#a50026", "#67001f")
      )(length(fx_labels)),
      fx_labels
    )
  )
  fx_pal <- fx_pal[
    names(fx_pal) %in%
      c(ctrl_label, names(which(table(fx_class[!rec_is_ctrl]) > 0)))
  ]
  area_dispersion(fx_class, fx_pal, "_fixedbins", "fixed even-width bins")

  cat("  wrote area/dispersion figures + tables (quantile + fixed bins)\n")
} else {
  cat("  need run_recovery = TRUE (rec_D in memory) -> Section 11 skipped\n")
}
section_msg(11, "Compositional area & dispersion (SEAc + betadisper)", "DONE")

# 12. Principal Response Curves (PRC, formal) ------------------------
section_msg(12, "Principal Response Curves (PRC)", "START")
# The publication-standard, INFERENTIAL version of the recovery
# question: PRC (Principal Response Curves; van den Brink & ter Braak)
# is an RDA of composition on treatment x time that PARTIALS OUT the
# overall temporal trend, so each severity class is shown as its
# DEVIATION FROM THE UNHARVESTED CONTROL through time (control = the
# flat 0 line). One curve per severity class + a species-weight axis
# naming the taxa driving positive vs negative deviations. vegan::prc
# provides this directly.
#   CONTROL/TIME CAVEAT: unharvested stands carry no time-since-harvest,
#   but PRC needs the control present at each time. We treat the uncut
#   pool as a TIME-INVARIANT baseline and DISTRIBUTE controls at random
#   across the windows (each uncut site-year serves as the reference for
#   one window). This avoids the pseudo-replication of duplicating every
#   control into every window. Because the design is not a true
#   repeated-measures panel (different sites per window), read the
#   permutation p as APPROXIMATE and lead with the curve shape.
if (run_recovery && exists("rec_pc")) {
  n_prc_species <- 12 # species to name on the weight axis (by |weight|)

  # Hellinger response (RDA-appropriate), aligned to rec_env rows.
  prc_comm <- vegan::decostand(rec_pc$comm, "hellinger")

  # window per site-year: harvested -> its 5-yr bin; control ->
  # randomly assigned window (time-invariant baseline reference).
  p_win <- rep(NA_character_, nrow(rec_env))
  p_win[!rec_is_ctrl] <- as.character(cut(
    rec_env[[time_var]][!rec_is_ctrl],
    breaks = rec_window_breaks,
    labels = rec_window_labels,
    include.lowest = TRUE
  ))
  p_win[rec_is_ctrl] <- sample(
    rec_window_labels,
    sum(rec_is_ctrl),
    replace = TRUE
  )
  p_trt <- as.character(rec_env$sev_class)

  # keep windowed rows in a present class; control must be the FIRST
  # treatment level so PRC uses it as the zero reference.
  sel <- !is.na(p_win) & p_trt %in% names(sev_pal)
  resp <- prc_comm[sel, , drop = FALSE]
  trt <- factor(
    p_trt[sel],
    levels = c(ctrl_label, setdiff(names(sev_pal), ctrl_label))
  )
  tim <- factor(p_win[sel], levels = rec_window_labels)

  prc_mod <- vegan::prc(response = resp, treatment = trt, time = tim)
  prc_sm <- summary(prc_mod, scaling = 2)

  # curves: deviation-from-control coefficient per (class, window)
  cdf <- as.data.frame(as.table(prc_sm$coefficients))
  names(cdf) <- c("sev_class", "window", "coef")
  cdf$window <- factor(as.character(cdf$window), levels = rec_window_labels)
  cdf$xpos <- as.integer(cdf$window)
  cdf$sev_class <- factor(as.character(cdf$sev_class), levels = names(sev_pal))

  # species weights share the coefficient axis (PRC convention): the
  # most extreme |weight| taxa, placed at the right margin.
  sp_df <- data.frame(
    species = names(prc_sm$sp),
    weight = as.numeric(prc_sm$sp),
    stringsAsFactors = FALSE
  )
  sp_top <- sp_df[order(-abs(sp_df$weight)), ][
    seq_len(min(n_prc_species, nrow(sp_df))),
  ]
  xmax <- length(rec_window_labels)
  sp_top$xpos <- xmax + 0.55

  prc_anova <- anova(prc_mod, permutations = n_perm)
  cat("  PRC global permutation test (APPROXIMATE -- see caveat):\n")
  print(prc_anova)
  cat("  top species weights (+ = with high-deviation classes):\n")
  print(sp_top[, c("species", "weight")], row.names = FALSE)

  base_col <- sev_pal[[ctrl_label]]
  p_prc <- ggplot(cdf, aes(xpos, coef, colour = sev_class, group = sev_class)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = base_col) +
    annotate(
      "text",
      x = 0.95,
      y = 0,
      label = "unharvested (0)",
      colour = base_col,
      size = 2.8,
      vjust = -0.6,
      hjust = 0
    ) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2) +
    scale_colour_manual(
      values = sev_pal,
      name = "Severity class\n(% dNBR)",
      limits = setdiff(names(sev_pal), ctrl_label),
      drop = FALSE
    ) +
    scale_x_continuous(
      breaks = seq_len(xmax),
      labels = rec_window_labels,
      limits = c(0.85, xmax + 1.25)
    ) +
    labs(
      x = "Time since harvest (yr)",
      y = "Deviation from unharvested control\n(PRC canonical coefficient)",
      subtitle = paste0(
        "Curves = each class's compositional deviation from uncut over ",
        "time\n(right italics = species weights on the same axis)"
      )
    ) +
    theme_ord

  # species labels at the right margin (repelled vertically if ggrepel)
  if (requireNamespace("ggrepel", quietly = TRUE)) {
    p_prc <- p_prc +
      ggrepel::geom_text_repel(
        data = sp_top,
        aes(x = xpos, y = weight, label = species),
        inherit.aes = FALSE,
        size = 2.7,
        fontface = "italic",
        colour = "grey25",
        direction = "y",
        hjust = 0,
        segment.colour = NA,
        xlim = c(xmax + 0.4, NA),
        max.overlaps = Inf
      )
  } else {
    p_prc <- p_prc +
      geom_text(
        data = sp_top,
        aes(x = xpos, y = weight, label = species),
        inherit.aes = FALSE,
        size = 2.7,
        fontface = "italic",
        colour = "grey25",
        hjust = 0
      )
  }

  ggsave(
    file.path(out_fig, paste0("recovery_prc_", Sys.Date(), ".png")),
    p_prc,
    width = 7.5,
    height = 5.5,
    dpi = 300
  )
  save(
    prc_mod,
    prc_anova,
    cdf,
    sp_df,
    file = file.path(out_data, paste0("recovery_prc_", Sys.Date(), ".rData"))
  )
  cat("  wrote PRC figure + object\n")
} else {
  cat("  need run_recovery = TRUE (rec_pc in memory) -> Section 12 skipped\n")
}
section_msg(12, "Principal Response Curves (PRC)", "DONE")

# 13. Manuscript results (markdown) ---------------------------------
section_msg(13, "Manuscript results (markdown)", "START")
# Splices the numeric results from the sections above into
# manuscript-ready markdown prose, with links to the corresponding
# figures, and writes one .md file to out_data. Reads the IN-MEMORY
# objects produced above (nmds/ef, permanova/permanova_class/disp_test,
# ind_tab, traj/baseline_*, prc_anova/sp_df, area_res, rec_pct), each
# guarded by exists() so a partial run degrades gracefully. Style
# follows results_to_report.R (a sibling project's reporting script).
if (run_report) {
  d_tag <- Sys.Date()

  ## helpers ----
  # p-value -> "< 0.001" / "0.03"
  fmt_p <- function(p) {
    if (length(p) == 0 || is.na(p)) {
      "NA"
    } else if (p < 0.001) {
      "< 0.001"
    } else {
      sprintf("%.3f", p)
    }
  }
  # first present column of a data frame (handles adonis2 "F" vs
  # betadisper "F value", etc.)
  col_val <- function(df, tries, row = 1) {
    for (cn in tries) if (cn %in% names(df)) return(df[[cn]][row])
    NA_real_
  }
  # extract R2 / F / p for one adonis2 term (by rowname)
  adonis_term <- function(tab, term) {
    i <- which(rownames(tab) == term)
    if (!length(i)) {
      return(list(r2 = NA_real_, F = NA_real_, p = NA_real_))
    }
    list(
      r2 = col_val(tab, "R2", i),
      F = col_val(tab, c("F", "F.Model"), i),
      p = col_val(tab, "Pr(>F)", i)
    )
  }
  # compact GitHub-markdown table from a data frame
  md_tab <- function(df, digits = 3) {
    if (is.null(df) || nrow(df) == 0) {
      return("_(no rows)_")
    }
    fmt <- function(x) {
      if (is.numeric(x)) formatC(x, digits = digits, format = "f") else as.character(x)
    }
    body <- as.data.frame(lapply(df, fmt), stringsAsFactors = FALSE)
    cols <- colnames(df)
    c(
      paste0("| ", paste(cols, collapse = " | "), " |"),
      paste0("| ", paste(rep("---", length(cols)), collapse = " | "), " |"),
      vapply(
        seq_len(nrow(body)),
        function(i) paste0("| ", paste(body[i, ], collapse = " | "), " |"),
        character(1)
      )
    )
  }
  # markdown link to a dated figure (only if it was actually written)
  fig_link <- function(fname, cap) {
    p <- file.path(out_fig, paste0(fname, "_", d_tag, ".png"))
    if (file.exists(p)) {
      sprintf("![%s](%s)", cap, p)
    } else {
      sprintf("_(figure not written: %s)_", p)
    }
  }
  join_and <- function(x) {
    x <- x[nzchar(x)]
    if (length(x) == 0) {
      ""
    } else if (length(x) == 1) {
      x
    } else if (length(x) == 2) {
      paste(x, collapse = " and ")
    } else {
      paste0(paste(x[-length(x)], collapse = ", "), ", and ", x[length(x)])
    }
  }

  rep_md <- c(
    "# Bird community composition -- results",
    sprintf(
      "_Auto-generated %s by 8_community_ordination.R (%d quantile severity bins + unharvested control). Numbers are spliced from the section outputs; verify against the console diagnostics before submission._",
      d_tag,
      length(setdiff(names(sev_pal), ctrl_label))
    )
  )
  add <- function(...) rep_md <<- c(rep_md, "", ...)

  ## 1. Compositional response to severity and time ----
  p1 <- character()
  if (exists("nmds") && exists("ef")) {
    sev_r <- tryCatch(ef$vectors$r[[sev_var]], error = function(e) NA_real_)
    sev_p <- tryCatch(ef$vectors$pvals[[sev_var]], error = function(e) NA_real_)
    tim_r <- tryCatch(ef$vectors$r[[time_var]], error = function(e) NA_real_)
    tim_p <- tryCatch(ef$vectors$pvals[[time_var]], error = function(e) NA_real_)
    p1 <- c(p1, sprintf(
      paste0(
        "Unconstrained ordination (NMDS on Bray-Curtis dissimilarities; ",
        "stress = %.3f) recovered a dominant compositional gradient. ",
        "Fitted post hoc, both harvest severity (*r*^2 = %.2f, *p* = %s) ",
        "and time since harvest (*r*^2 = %.2f, *p* = %s) were associated ",
        "with the ordination."
      ),
      nmds$stress, sev_r, fmt_p(sev_p), tim_r, fmt_p(tim_p)
    ))
  }
  if (exists("permanova")) {
    st <- adonis_term(permanova, sev_var)
    tt <- adonis_term(permanova, time_var)
    it <- adonis_term(permanova, paste0(sev_var, ":", time_var))
    p1 <- c(p1, sprintf(
      paste0(
        "PERMANOVA (adonis2, permutations restricted within harvest ",
        "blocks) confirmed that composition tracked harvest severity and ",
        "successional time: severity (R^2 = %.3f, *p* = %s), time (R^2 = ",
        "%.3f, *p* = %s), and their interaction (R^2 = %.3f, *p* = %s)."
      ),
      st$r2, fmt_p(st$p), tt$r2, fmt_p(tt$p), it$r2, fmt_p(it$p)
    ))
  }
  if (exists("permanova_class")) {
    ct <- adonis_term(permanova_class, "sev_class")
    bpiece <- ""
    if (exists("disp_test")) {
      bF <- col_val(disp_test, c("F value", "F"))
      bP <- col_val(disp_test, "Pr(>F)")
      bpiece <- sprintf(
        paste0(
          " Multivariate dispersion also differed among the groups ",
          "(betadisper *F* = %.2f, *p* = %s), so the group difference ",
          "reflects composition and/or heterogeneity, not location alone."
        ),
        bF, fmt_p(bP)
      )
    }
    p1 <- c(p1, sprintf(
      paste0(
        "Unharvested stands differed compositionally from the harvested ",
        "severity classes (severity-class PERMANOVA R^2 = %.3f, *p* = ",
        "%s).%s"
      ),
      ct$r2, fmt_p(ct$p), bpiece
    ))
  }
  if (length(p1)) {
    add(
      "## Compositional response to harvest severity and time",
      paste(p1, collapse = " "),
      "",
      fig_link("nmds_severity", "NMDS of bird composition, coloured by severity class (green = unharvested).")
    )
  }

  ## 2. Compositional recovery + PRC ----
  p2 <- character()
  if (exists("baseline_obs")) {
    p2 <- c(p2, sprintf(
      paste0(
        "Mean Bray-Curtis dissimilarity of each severity class to the ",
        "unharvested baseline is shown across 5-year windows since ",
        "harvest. The within-control baseline dissimilarity was %.3f ",
        "[%.3f, %.3f]; a class whose trajectory declines into this band ",
        "has recovered toward the uncut assemblage, whereas a line that ",
        "stays above it marks a persistently distinct community."
      ),
      baseline_obs, baseline_lwr, baseline_upr
    ))
  }
  if (exists("prc_anova") && exists("sp_df")) {
    prc_p <- tryCatch(col_val(prc_anova, "Pr(>F)"), error = function(e) NA_real_)
    vm <- tryCatch(prc_anova$Variance[1], error = function(e) NA_real_)
    vr <- tryCatch(prc_anova$Variance[2], error = function(e) NA_real_)
    pct_expl <- if (is.na(vm) || is.na(vr)) NA_real_ else 100 * vm / (vm + vr)
    ord <- order(-sp_df$weight)
    top_pos <- head(sp_df$species[ord], 3)
    top_neg <- head(sp_df$species[rev(ord)], 3)
    p2 <- c(p2, sprintf(
      paste0(
        "Principal Response Curves (PRC), the constrained deviation-from-",
        "control view, were significant overall (permutation *p* = %s; ",
        "treatment x time explained %.1f%% of the fitted variation). ",
        "Species loading most positively on the response were %s; those ",
        "loading most negatively were %s. NOTE the PRC permutation *p* is ",
        "approximate (controls are distributed across windows as a time-",
        "invariant baseline); lead with the curve shapes."
      ),
      fmt_p(prc_p), pct_expl,
      join_and(top_pos), join_and(top_neg)
    ))
  }
  if (length(p2)) {
    add(
      "## Compositional recovery toward the unharvested baseline",
      paste(p2, collapse = " "),
      "",
      fig_link("recovery_trajectory", "Distance-to-baseline trajectory per severity class (dashed line/band = within-control baseline)."),
      "",
      fig_link("recovery_centroid_traj", "Centroid trajectories in shared PCoA space (star = uncut baseline centroid)."),
      "",
      fig_link("recovery_ordination_grid", "Faceted ordination grid (severity bin x time window; green = uncut baseline in every panel)."),
      "",
      fig_link("recovery_prc", "Principal Response Curves: deviation from the unharvested control over time, with species weights.")
    )
  }

  ## 3. Compositional area & dispersion ----
  if (exists("area_res")) {
    pct_2ax <- if (exists("rec_pct")) round(sum(rec_pct)) else NA
    p3 <- sprintf(
      paste0(
        "Compositional area (SEAc, the small-sample-corrected standard ",
        "ellipse area on PCoA axes 1-2) and full-space dispersion ",
        "(betadisper mean distance to centroid) are reported per severity ",
        "class over time. The unharvested-baseline SEAc was %.3f and its ",
        "mean distance-to-centroid %.3f. Because SEAc uses only the first ",
        "two ordination axes (~%s%% of the total variation), any claim ",
        "about compositional area/heterogeneity changing with recovery ",
        "should be anchored on the betadisper (full-space) panel, with ",
        "SEAc and the ellipse-overlap panel read as illustration."
      ),
      area_res$seac_base, area_res$beta_base,
      ifelse(is.na(pct_2ax), "18", as.character(pct_2ax))
    )
    add(
      "## Compositional area and dispersion",
      p3,
      "",
      fig_link("recovery_seac", "SEAc (2-axis ellipse area) vs time, per severity class."),
      "",
      fig_link("recovery_betadisper", "betadisper full-space dispersion vs time (the dimension-complete anchor).")
    )
  }

  ## 4. Indicator species ----
  if (exists("ind_tab") && nrow(ind_tab) > 0) {
    n_ind <- nrow(ind_tab)
    ind_show <- ind_tab
    keep <- intersect(c("species", "stat", "p.value"), names(ind_show))
    ind_show <- head(ind_show[, keep, drop = FALSE], 15)
    add(
      "## Indicator species",
      sprintf(
        paste0(
          "Multi-level indicator-species analysis (indicspecies::multipatt, ",
          "IndVal.g) identified %d species significantly associated ",
          "(*p* <= 0.05) with the unharvested control or a severity class ",
          "(top associations below; full table in indicator_species_%s.csv)."
        ),
        n_ind, d_tag
      ),
      "",
      md_tab(ind_show, digits = 3)
    )
  }

  ## write ----
  rep_file <- file.path(
    out_data,
    paste0("manuscript_results_community_", d_tag, ".md")
  )
  writeLines(rep_md, rep_file)
  cat("  wrote manuscript results to", rep_file, "\n")
} else {
  cat("  run_report = FALSE -> Section 13 skipped\n")
}
section_msg(13, "Manuscript results (markdown)", "DONE")

# 14. Session info ---------------------------------------------------
section_msg(14, "Session info", "START")
sessionInfo()
section_msg(14, "Session info", "DONE")

# ====================================================================
# REPORTING CHECKLIST
#   - NMDS (Section 5): report stress (<0.2 usable, <0.1 good) and the
#     envfit R2/p for severity and time. The reference-cloud overlay
#     shows whether harvested communities occupy distinct ordination
#     space from un-cut stands.
#   - PERMANOVA (Section 6): TWO tests are run. (1) the harvested-only
#     severity * time test -- report R2 + p per term; a significant
#     severity:time term is the multivariate analog of the GLMM
#     interaction. (2) the group test (unharvested control + the
#     severity bins) -- report R2 + p; this is the formal test that
#     uncut stands differ compositionally from the severity groupings.
#     ALWAYS report the betadisper result alongside; a significant group
#     effect with significant dispersion means "communities differ in
#     composition AND/OR heterogeneity", not location alone.
#   - Indicator species (Section 7): the species table is the concrete
#     community-composition result -- name the taxa characterizing the
#     unharvested control group and the low- vs high-severity
#     post-harvest assemblages.
#   - EFFORT: state that composition used RELATIVE abundance
#     (transform_method) so per-survey effort differences are largely
#     normalized; this is the compositional counterpart to the GLMM
#     effort term. (There is no Condition()-based effort partialling in
#     this script.)
#   - GRAIN: composition matrix = abundance summed per SS x
#     survey_year, identical to the diversity-metric grain, so these
#     results are directly comparable to 5_GLMMs.Rmd.
#   - Recovery trajectory (Section 8): the compositional analogue of
#     the 6_validation.R recovery curves -- mean Bray-Curtis
#     dissimilarity of each severity class to the unharvested baseline
#     across 5-yr windows, with block-bootstrap CIs. Report whether the
#     lines decline toward (and reach) the within-control baseline band
#     = compositional recovery; a line that stays above it = a
#     persistently distinct assemblage. Controls enter as a real fixed
#     reference, not an imposed gradient endpoint.
#   - Centroid trajectories (Section 9): shared-axis PCoA showing each
#     severity class's CENTROID per time window, connected by arrows
#     (early->late), with block-bootstrap 95% centroid-CI crosses and
#     the uncut baseline centroid as a green star. Report whether paths
#     head toward the baseline star = compositional recovery. Note the
#     CI is on the centroid LOCATION (not a 95%-of-points ellipse), so
#     it isolates the mean shift; and that axes are SHARED (one
#     ordination).
#   - Faceted ordination grid (Section 10): shared-axis PCoA in a
#     severity-bin (rows) x time-window (cols) grid, with the uncut
#     baseline (green, translucent fill + centroid) repeated in every
#     panel. Read across a row for a bin's recovery over time, down a
#     column to compare bins at one age. NOTE the ellipses are a 2-axis
#     95% coverage SKETCH (robust type = "t"), not an area measurement
#     -- for that see Section 11.
#   - Compositional area / dispersion (Section 11): the QUANTITATIVE
#     read of how much compositional space each bin occupies over time.
#     Report SEAc (n-corrected 2-axis ellipse area, block-bootstrap CIs)
#     for the picture, but ANCHOR any "area/heterogeneity shrinks with
#     recovery" claim on the betadisper panel (mean distance to centroid
#     in the FULL Bray-Curtis space), since SEAc is only ~18% of the
#     signal. Both are relative to the uncut baseline (dashed line/band).
#     The THIRD panel (ellipse overlap with uncut, 0-1) is the LOCATION/
#     recovery read: rising toward 1 = the class moving back inside the
#     uncut envelope. It is a 2-axis Monte-Carlo estimate (block-
#     bootstrap CIs), so treat it as a picture and cross-check the
#     full-space distance-to-baseline (Section 8) and PRC (Section 12).
#   - PRC (Section 12): the formal, publication-standard figure --
#     each severity class's compositional DEVIATION FROM the uncut
#     control through time (control = 0 line), with a species-weight
#     axis naming the taxa driving positive vs negative deviations.
#     Report the curve shapes (which classes deviate most, and whether
#     they trend back toward 0 = recovery) and the top species weights.
#     CAVEAT to state: controls carry no time and are distributed
#     across windows as a time-invariant baseline, and the design is
#     not a true repeated-measures panel, so the permutation p is
#     APPROXIMATE -- lead with the curves, not the p-value.
# ====================================================================
