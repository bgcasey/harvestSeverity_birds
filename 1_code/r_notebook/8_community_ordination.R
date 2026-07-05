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
#   Four analyses, most-descriptive to most-inferential:
#     A. NMDS (unconstrained) on Bray-Curtis, with severity/time
#        fitted as vectors + a smooth severity surface. Shows the
#        main compositional gradient and whether severity/age track
#        it. Unharvested stands overlaid as a reference cloud.
#     B. Hellinger RDA (constrained) by severity * time, conditioning
#        out survey effort. Quantifies the share of compositional
#        variation attributable to harvest intensity and whether that
#        depends on successional age (the interaction).
#     C. PERMANOVA (adonis2) + multivariate dispersion check
#        (betadisper) -- the formal test of the severity/time effect,
#        with a guard against it being a dispersion artefact.
#     D. Indicator species by severity class (unharvested control +
#        five dNBR bins) -- the concrete "which species characterize
#        uncut vs low- vs high-severity communities" answer.
#
# WHY NOT PLAIN PCA ON RAW ABUNDANCES
#   Euclidean/PCA on raw species counts suffers the double-zero
#   problem and horseshoe artefacts. The community-ecology-correct
#   analogues are used instead: Hellinger transform + RDA (a linear
#   ordination made appropriate for composition), and Bray-Curtis +
#   NMDS/PERMANOVA. Set `transform_method` to switch.
#
# GRAIN & EFFORT
#   Community matrix is abundance summed per SS x survey_year across
#   repeated visits -- the SAME aggregation that fed the diversity
#   metrics in 1_birdData.Rmd -- so results are directly comparable
#   to the GLMMs. Survey effort varies across site-years; two
#   defences are applied: (i) Hellinger / total transforms put rows
#   on a RELATIVE-abundance footing, and (ii) effort (si_z) is
#   partialled out via Condition() in the RDA. State both when
#   reporting.
#
# NON-INDEPENDENCE
#   Repeated site-years nested in harvest blocks (HFI_ID). Permutation
#   tests (RDA anova, PERMANOVA) restrict shuffling WITHIN blocks via
#   how(blocks = HFI_ID), mirroring the (1 | HFI_ID/survey_year)
#   structure of the GLMMs.
#
# SCOPE
#   The constrained RDA (B) uses HARVESTED site-years only (severity /
#   time are undefined for uncut stands); its biplot (Section 9)
#   overlays unharvested controls as PASSIVE scores. The NMDS (A),
#   PERMANOVA (C) and indicator-species (D) analyses include
#   unharvested controls as their OWN group so uncut stands are
#   distinguished from the five dNBR severity bins shown in the
#   response-curve plots of 6_validation.R (`ref_flag` == `ref_level`
#   marks the controls).
#
# BEFORE RUNNING (search for `## VERIFY`)
#   1. Data paths + object names (wide bird matrix; filtered covars).
#   2. Key columns: severity (dNBR_perc), time (ss_dst_timelag_nbr),
#      block (HFI_ID), effort (sampling_intensity), reference flag.
#   3. Species-column identification in the wide matrix.
#   4. Transform + distance choice (transform_method / dist_method).
#
# RUNTIME
#   NMDS (Section 5) is the slow step (iterative fit on ~2k sites);
#   toggle with run_nmds and/or cap sites with nmds_max_sites.
#   Permutation tests default to 999 perms. Run section by section
#   rather than sourcing blindly the first time.
# ====================================================================

# ---- section banner helper -----------------------------------------
# Announce the START / DONE of each numbered section (with a
# timestamp) so a long source() run is easy to follow in the console.
n_sections <- 10L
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
#   "hellinger" -> RDA-appropriate (Section 6); "total" -> relative
#   abundance for Bray-Curtis (Sections 5, 7); "pa" -> presence/
#   absence if effort is a bigger worry than abundance signal.
transform_method <- "hellinger"
dist_method <- "bray" # for NMDS / PERMANOVA

## Run controls
set.seed(2026)
run_nmds <- TRUE # Section 5 (slow); FALSE to skip
run_rda <- TRUE # Section 6
run_permanova <- TRUE # Section 7
run_indicator <- TRUE # Section 8 (needs indicspecies)
match_glmm_filter <- TRUE # apply n_count <= 5 as in 5_GLMMs.Rmd
min_species_occ <- 5 # drop spp in < this many analysis site-years
n_perm <- 999 # permutations for RDA anova / PERMANOVA
nmds_max_sites <- 1500 # cap NMDS sites for speed (NA = use all)
max_pts_display <- 300 # cap PLOTTED points per class (display only;
# NA = plot all). Thinning only affects the point layer -- ellipses,
# centroids, and every statistical test still use ALL site-years.
# Severity classes (Parts C/D and all plots) mirror the response-curve
# dNBR levels in 6_validation.R: five EVEN-WIDTH dNBR bins
# (0-20, 20-40, 40-60, 60-80, 80-100 %). dNBR_perc is stored as a
# proportion (0-1), so the breaks are 0, 0.2, ..., 1.0. Unharvested
# site-years form a separate `ctrl_label` control group (ordered
# first) so the plots/tests distinguish uncut stands from the severity
# groupings, exactly as the recovery figures separate the pre-harvest
# baseline from the severity curves. Values outside [0, 1] fall
# outside the bins and become NA.
sev_class_breaks <- seq(0, 1, by = 0.2)
sev_class_labels <- c("0-20", "20-40", "40-60", "60-80", "80-100")
ctrl_label <- "unharvested" # unharvested control group label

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

# Standardized effort (for Condition() in the RDA) computed on the
# full aligned set BEFORE any per-analysis subsetting.
env_all$si_z <- as.numeric(scale(env_all[[effort_var]]))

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

# Fixed even-width severity classes (used by Parts C & D and every
# plot) matching the response-curve dNBR levels. Harvested site-years
# are cut into the five dNBR bins; unharvested site-years (is_ref =
# TRUE) are assigned the `ctrl_label` control class. The returned
# factor orders the control group first so it reads as the reference
# level in tables, tests, and legends.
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
# harvested -> its even-width dNBR bin.
env_all$sev_class <- make_sev_class(
  env_all[[sev_var]],
  is_ref = env_all[[ref_flag]] == ref_level
)

# Shared discrete palette: a distinct green for the unharvested
# control, then a yellow -> dark-red ramp for the five severity bins.
# The ramp preserves the low -> high ORDER while varying hue AND
# lightness strongly, so every class stays visible on a white panel
# (the previous pale-yellow low bin was nearly invisible) and the
# classes are easy to tell apart (unlike a single-hue blue sequence).
sev_pal <- c(
  "#1b9e77",
  "#fdae61",
  "#f46d43",
  "#d73027",
  "#a50026",
  "#67001f"
)
names(sev_pal) <- c(ctrl_label, sev_class_labels)
# Drop severity classes with NO observed site-years from the palette
# so the ORDINATION legends (NMDS + RDA biplot) show only classes that
# actually appear in the data. Here the 0-20 bin is empty because the
# minimum observed harvest dNBR_perc is ~0.30. NOTE: 6_validation.R
# still shows a 0-20 recovery curve -- those are MODEL PREDICTIONS at
# fixed dNBR levels (extrapolated below the observed range), not
# observed communities, so the two figures legitimately differ.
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
section_msg(4, "Plot theme", "DONE")

# 5. NMDS (unconstrained, Part A) ------------------------------------
section_msg(5, "NMDS (Part A)", "START")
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
  # (green) are visually separated from the five severity bins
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
      type = "norm",
      level = 0.95,
      alpha = 0.15,
      colour = NA
    ) +
    stat_ellipse(type = "norm", level = 0.95, linewidth = 0.7) +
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
  cat("  run_nmds = FALSE -> Part A skipped\n")
}
section_msg(5, "NMDS (Part A)", "DONE")

# 6. Hellinger RDA (constrained, Part B) -----------------------------
section_msg(6, "Constrained RDA (Part B)", "START")
# Constrain composition by severity * time, partialling out survey
# effort (si_z) via Condition(). anova.cca tests each term with
# permutations RESTRICTED WITHIN harvest blocks. RsquareAdj gives the
# adjusted share of compositional variation the constraints explain.
if (run_rda) {
  harv <- env_all[[ref_flag]] != ref_level
  pc <- prep_comm(
    comm_all[harv, , drop = FALSE],
    env_all[harv, , drop = FALSE],
    transform = "hellinger"
  )
  env_r <- pc$env
  hell <- pc$trans

  rda_form <- as.formula(paste0(
    "hell ~ ",
    sev_var,
    " * ",
    time_var,
    " + Condition(si_z)"
  ))
  rda_mod <- vegan::rda(rda_form, data = env_r)

  r2 <- vegan::RsquareAdj(rda_mod)
  cat(sprintf(
    "  RDA constrained R2 = %.4f (adj = %.4f)\n",
    r2$r.squared,
    r2$adj.r.squared
  ))
  n_ax <- min(4, ncol(rda_mod$CCA$u))
  print(summary(rda_mod)$cont$importance[, seq_len(n_ax)])

  # term-wise test, permutations blocked within harvest polygons
  # (how() is exported by permute, a vegan dependency, not vegan)
  ctrl <- permute::how(nperm = n_perm, blocks = factor(env_r[[group_var]]))
  rda_anova <- anova(rda_mod, by = "term", permutations = ctrl)
  print(rda_anova)

  # triplot: sites coloured by time-since-harvest, severity/time
  # biplot arrows overlaid
  sit <- as.data.frame(vegan::scores(rda_mod, display = "sites", scaling = 2))
  names(sit) <- c("RDA1", "RDA2")
  sit$time <- env_r[[time_var]]
  # thin the plotted points (balanced across severity) to cut
  # overplotting; the arrows/axes are unaffected
  sit_disp <- sit[thin_rows(make_sev_class(env_r[[sev_var]])), ]
  bp <- as.data.frame(vegan::scores(rda_mod, display = "bp", scaling = 2))
  names(bp) <- c("RDA1", "RDA2")
  bp$term <- rownames(bp)
  arr_scale <- 0.9 *
    max(abs(sit$RDA1), abs(sit$RDA2)) /
    max(abs(c(bp$RDA1, bp$RDA2)))

  p_rda <- ggplot(sit, aes(RDA1, RDA2)) +
    geom_point(
      data = sit_disp,
      aes(colour = time),
      size = 0.5,
      alpha = 0.4
    ) +
    scale_colour_viridis_c(name = "Years since\nharvest", option = "D") +
    geom_segment(
      data = bp,
      aes(x = 0, y = 0, xend = RDA1 * arr_scale, yend = RDA2 * arr_scale),
      arrow = arrow(length = unit(0.2, "cm")),
      colour = "black",
      inherit.aes = FALSE
    ) +
    geom_text(
      data = bp,
      aes(
        x = RDA1 * arr_scale * 1.08,
        y = RDA2 * arr_scale * 1.08,
        label = term
      ),
      colour = "black",
      size = 3,
      inherit.aes = FALSE
    ) +
    labs(x = "RDA1", y = "RDA2") +
    theme_ord

  ggsave(
    file.path(out_fig, paste0("rda_triplot_", Sys.Date(), ".png")),
    p_rda,
    width = 7,
    height = 5,
    dpi = 300
  )
  save(
    rda_mod,
    rda_anova,
    r2,
    file = file.path(out_data, paste0("rda_", Sys.Date(), ".rData"))
  )
  cat("  wrote RDA figure + object\n")
} else {
  cat("  run_rda = FALSE -> Part B skipped\n")
}
section_msg(6, "Constrained RDA (Part B)", "DONE")

# 7. PERMANOVA + dispersion (Part C) ---------------------------------
section_msg(7, "PERMANOVA + dispersion (Part C)", "START")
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
  # five even-width dNBR bins shown in the response curves) differ in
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

  # dispersion across the six severity classes (control + five bins)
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
  cat("  run_permanova = FALSE -> Part C skipped\n")
}
section_msg(7, "PERMANOVA + dispersion (Part C)", "DONE")

# 8. Indicator species by severity class (Part D) --------------------
section_msg(8, "Indicator species (Part D)", "START")
# The concrete "which species" answer: multi-level pattern analysis
# (indicspecies::multipatt) identifies species significantly
# associated with the unharvested control group and the five dNBR
# severity bins (and their combinations). This is the compositional
# detail the diversity metrics discard.
if (run_indicator) {
  if (!requireNamespace("indicspecies", quietly = TRUE)) {
    cat(
      "  indicspecies not installed -> Part D skipped",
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
  cat("  run_indicator = FALSE -> Part D skipped\n")
}
section_msg(8, "Indicator species (Part D)", "DONE")

# 9. Severity community biplot ---------------------------------------
section_msg(9, "Severity community biplot", "START")
# The "communities as circles with species names" figure. Reuses the
# constrained RDA from Section 6 (axes are severity/time-constrained,
# so severity separation is maximized along the plot):
#   - site scores grouped by severity class with 95% confidence
#     ELLIPSES (the circles = communities),
#   - unharvested controls projected as PASSIVE weighted-average
#     scores (they do not influence the constrained axes) so the
#     uncut group appears as its own ellipse alongside the bins,
#   - the n_species_label most influential SPECIES labelled at their
#     RDA scores, each coloured by the severity class whose centroid
#     it sits closest to (so species names group with their ellipse).
# Uses ggrepel for non-overlapping labels if installed.
n_species_label <- 15 # top species to name (by |RDA score|)
if (run_rda && exists("rda_mod")) {
  # site scores + severity class (harvested bins; env_r is the
  # harvested set the RDA was fit on)
  sit <- as.data.frame(
    vegan::scores(rda_mod, display = "sites", scaling = 2)
  )
  names(sit) <- c("RDA1", "RDA2")
  sit$sev_class <- make_sev_class(env_r[[sev_var]])
  sit <- sit[!is.na(sit$sev_class), ]
  cat("  biplot harvested site-years per class:\n")
  print(table(sit$sev_class))
  # Ground-truth the low bin: if the harvested dNBR_perc minimum is
  # above 0.2 (or the low values are NA / negative and dropped by the
  # cut), the 0-20 class is genuinely EMPTY -- only its legend key can
  # appear, there are no points to plot. This summary makes that
  # explicit in the console.
  cat("  harvested dNBR_perc summary (biplot input):\n")
  print(summary(env_r[[sev_var]]))
  cat(sprintf(
    "  harvested site-years with dNBR_perc in [0, 0.2]: %d\n",
    sum(env_r[[sev_var]] >= 0 & env_r[[sev_var]] <= 0.2, na.rm = TRUE)
  ))
  # Draw the SPARSER severity classes last (on top) so a small low-
  # severity bin (e.g. 0-20) is not buried under the dense high-
  # severity points. A class printed as 0 above genuinely has no
  # harvested site-years -- only its legend key will appear.
  cls_freq <- table(sit$sev_class)
  sit <- sit[order(-as.integer(cls_freq[as.character(sit$sev_class)])), ]

  # Unharvested controls carry no severity/time and so cannot enter
  # the constrained RDA; project them into the SAME ordination space
  # as PASSIVE weighted-average scores (they do not influence the
  # axes) so the biplot still shows the control group alongside the
  # severity bins. Align the control community to the fitted species
  # set (fill absent species with 0), Hellinger-transform, then take
  # the abundance-weighted mean of the species scores.
  ctrl_scores <- NULL
  ctrl_rows <- env_all[[ref_flag]] == ref_level
  if (any(ctrl_rows)) {
    # Species scores at scaling 2 ARE the axis positions of the
    # labelled species. A site's weighted-average (WA) score is the
    # mean of its species' scores weighted by that site's Hellinger
    # abundances -- the SAME quantity vegan plots for the harvested
    # sites. Computing it directly is robust: predict(type = "wa")
    # errors on this PARTIAL RDA (Condition(si_z)), which previously
    # left the control cloud silently missing.
    sp2 <- as.matrix(
      vegan::scores(rda_mod, display = "species", scaling = 2)
    )[, 1:2, drop = FALSE]
    sp_names <- rownames(sp2)
    cc <- comm_all[ctrl_rows, , drop = FALSE]
    miss <- setdiff(sp_names, colnames(cc))
    if (length(miss)) {
      cc[miss] <- 0
    }
    cc <- cc[, sp_names, drop = FALSE]
    cc <- cc[rowSums(cc) > 0, , drop = FALSE]
    if (nrow(cc) > 0L) {
      ch <- as.matrix(vegan::decostand(cc, "hellinger"))
      wa <- (ch %*% sp2) / rowSums(ch)
      ctrl_scores <- data.frame(
        RDA1 = wa[, 1],
        RDA2 = wa[, 2],
        sev_class = factor(ctrl_label, levels = names(sev_pal))
      )
    }
  }

  # class centroids in RDA space (for assigning species to a class)
  cent <- aggregate(cbind(RDA1, RDA2) ~ sev_class, data = sit, FUN = mean)

  # species scores; keep the most extreme, assign each to the nearest
  # class centroid so its label is coloured by "its" community
  sp <- as.data.frame(
    vegan::scores(rda_mod, display = "species", scaling = 2)
  )
  names(sp) <- c("RDA1", "RDA2")
  sp$species <- rownames(sp)
  sp$mag <- sqrt(sp$RDA1^2 + sp$RDA2^2)
  sp_top <- sp[order(-sp$mag), ][
    seq_len(min(n_species_label, nrow(sp))),
  ]
  sp_top$sev_class <- factor(
    vapply(
      seq_len(nrow(sp_top)),
      function(i) {
        d <- sqrt(
          (cent$RDA1 - sp_top$RDA1[i])^2 + (cent$RDA2 - sp_top$RDA2[i])^2
        )
        as.character(cent$sev_class[which.min(d)])
      },
      character(1)
    ),
    levels = names(sev_pal)
  )

  # Reduce overplotting: a faint, per-class thinned point layer under
  # translucent filled 95% ellipses + bold centroids (`cent`, above),
  # which do the heavy lifting for group separation. The ellipses and
  # centroids are computed from ALL harvested site-years, not the
  # thinned display subset.
  sit_disp <- sit[thin_rows(sit$sev_class), ]

  base_p <- ggplot(sit, aes(RDA1, RDA2, colour = sev_class)) +
    geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3) +
    geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3) +
    geom_point(data = sit_disp, size = 0.4, alpha = 0.12) +
    stat_ellipse(
      aes(fill = sev_class),
      geom = "polygon",
      type = "norm",
      level = 0.95,
      alpha = 0.15,
      colour = NA
    ) +
    stat_ellipse(
      aes(group = sev_class),
      type = "norm",
      level = 0.95,
      linewidth = 0.8
    ) +
    geom_point(
      data = cent,
      aes(RDA1, RDA2, fill = sev_class),
      inherit.aes = FALSE,
      shape = 21,
      size = 3,
      colour = "grey20",
      stroke = 0.6
    ) +
    geom_point(
      data = sp_top,
      aes(RDA1, RDA2),
      inherit.aes = FALSE,
      shape = 3,
      size = 1.6,
      colour = "grey30"
    )

  # add the passive unharvested-control cloud + ellipse (if projected).
  # Points are drawn whenever ANY controls project; the ellipse needs
  # >2 points. If the projection failed (NULL) or nothing projected,
  # say so -- that is why the 'unharvested' key can appear in the
  # legend (fixed scale) with no circle on the panel.
  if (is.null(ctrl_scores) || nrow(ctrl_scores) == 0L) {
    cat(
      "  NOTE: no 'unharvested' controls projected ->",
      "legend key shown but no circle on the panel\n"
    )
  } else {
    cat(sprintf("  projected %d unharvested controls\n", nrow(ctrl_scores)))
    ctrl_disp <- ctrl_scores[thin_rows(ctrl_scores$sev_class), ]
    base_p <- base_p +
      geom_point(
        data = ctrl_disp,
        aes(RDA1, RDA2, colour = sev_class),
        inherit.aes = FALSE,
        size = 0.4,
        alpha = 0.12
      )
    if (nrow(ctrl_scores) > 2L) {
      ctrl_cent <- aggregate(
        cbind(RDA1, RDA2) ~ sev_class,
        data = ctrl_scores,
        FUN = mean
      )
      base_p <- base_p +
        stat_ellipse(
          data = ctrl_scores,
          aes(RDA1, RDA2, fill = sev_class),
          inherit.aes = FALSE,
          geom = "polygon",
          type = "norm",
          level = 0.95,
          alpha = 0.15,
          colour = NA
        ) +
        stat_ellipse(
          data = ctrl_scores,
          aes(RDA1, RDA2, colour = sev_class),
          inherit.aes = FALSE,
          type = "norm",
          level = 0.95,
          linewidth = 0.8
        ) +
        geom_point(
          data = ctrl_cent,
          aes(RDA1, RDA2, fill = sev_class),
          inherit.aes = FALSE,
          shape = 21,
          size = 3,
          colour = "grey20",
          stroke = 0.6
        )
    }
  }

  lab_aes <- aes(RDA1, RDA2, label = species, colour = sev_class)
  lab_layer <- if (requireNamespace("ggrepel", quietly = TRUE)) {
    ggrepel::geom_text_repel(
      data = sp_top,
      mapping = lab_aes,
      inherit.aes = FALSE,
      size = 3,
      fontface = "italic",
      max.overlaps = Inf,
      segment.colour = "grey70",
      show.legend = FALSE
    )
  } else {
    geom_text(
      data = sp_top,
      mapping = lab_aes,
      inherit.aes = FALSE,
      size = 3,
      fontface = "italic",
      vjust = -0.6,
      show.legend = FALSE
    )
  }

  p_biplot <- base_p +
    lab_layer +
    scale_colour_manual(
      values = sev_pal,
      name = "Severity class\n(% dNBR)",
      limits = names(sev_pal),
      drop = FALSE,
      na.translate = FALSE
    ) +
    scale_fill_manual(
      values = sev_pal,
      name = "Severity class\n(% dNBR)",
      limits = names(sev_pal),
      drop = FALSE,
      na.translate = FALSE
    ) +
    labs(
      x = "RDA1 (severity / time-constrained)",
      y = "RDA2",
      subtitle = paste(
        "Filled 95% CI ellipses + centroids per group (unharvested",
        "control + dNBR bins); points thinned for legibility; labels =",
        "top species"
      )
    ) +
    theme_ord

  ggsave(
    file.path(out_fig, paste0("rda_severity_biplot_", Sys.Date(), ".png")),
    p_biplot,
    width = 7.5,
    height = 5.5,
    dpi = 300
  )
  cat("  wrote severity community biplot\n")
} else {
  cat("  need run_rda = TRUE (rda_mod in memory) -> biplot skipped\n")
}
section_msg(9, "Severity community biplot", "DONE")

# 10. Session info ---------------------------------------------------
section_msg(10, "Session info", "START")
sessionInfo()
section_msg(10, "Session info", "DONE")

# ====================================================================
# REPORTING CHECKLIST
#   - Part A (NMDS): report stress (<0.2 usable, <0.1 good) and the
#     envfit R2/p for severity and time. The reference-cloud overlay
#     shows whether harvested communities occupy distinct ordination
#     space from un-cut stands.
#   - Part B (RDA): report adjusted R2 (share of compositional
#     variation explained by severity * time after removing effort)
#     and the term-wise anova. A significant severity:time term is
#     the multivariate analogue of the GLMM interaction -- composition
#     responds to severity differently across successional age.
#   - Part C (PERMANOVA): TWO tests are run. (1) the harvested-only
#     severity * time test -- report R2 + p per term; a significant
#     severity:time term is the multivariate analog of the GLMM
#     interaction. (2) the six-group test (unharvested control + the
#     five even-width dNBR bins) -- report R2 + p; this is the formal
#     test that uncut stands differ compositionally from the severity
#     groupings. ALWAYS report the betadisper result alongside; a
#     significant group effect with significant dispersion means
#     "communities differ in composition AND/OR heterogeneity", not
#     location alone.
#   - Part D (indicator species): the species table is the concrete
#     community-composition result -- name the taxa characterizing the
#     unharvested control group and the low- vs high-severity
#     post-harvest assemblages.
#   - Severity biplot (Section 9): the headline figure -- severity-
#     class confidence ellipses over RDA site scores with the top
#     species labelled/coloured by community. The unharvested control
#     group is overlaid as a passive ellipse so uncut stands are
#     distinguished from the severity bins. Overlapping ellipses =
#     graded compositional turnover; separated ellipses = distinct
#     assemblages. Cross-check the labelled species against Part D.
#   - EFFORT: state that composition used relative abundance
#     (transform_method) and that RDA partialled out survey effort;
#     this is the compositional counterpart to the GLMM effort term.
#   - GRAIN: composition matrix = abundance summed per SS x
#     survey_year, identical to the diversity-metric grain, so these
#     results are directly comparable to 5_GLMMs.Rmd.
# ====================================================================
