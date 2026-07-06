# ====================================================================
# 9_functional_ordination.R
# Multivariate FUNCTIONAL analysis: does post-harvest bird FUNCTIONAL
# COMPOSITION (community-weighted mean traits) shift with harvest
# intensity along the successional gradient? Functional-trait twin of
# 8_community_ordination.R (which asks the same question of SPECIES
# composition), and companion to 5_GLMMs.Rmd / 6_validation.R.
# Author: Brendan Casey
# ====================================================================
#
# PURPOSE
#   8_community_ordination.R asks WHICH SPECIES reorganize with harvest
#   severity and time. This script asks the parallel FUNCTIONAL
#   question: how does the assemblage's TRAIT SYNDROME (diet, foraging
#   stratum, body mass, etc.) reorganize with severity (dNBR_perc) and
#   time since harvest (ss_dst_timelag_nbr)? Two communities can share
#   few species yet be functionally similar (redundancy) or share
#   species yet diverge functionally -- the trait view captures the
#   ecosystem-function signal the species view cannot.
#
#   The response is the COMMUNITY-WEIGHTED MEAN (CWM) trait matrix:
#   one row per SS x survey_year, one column per trait, each cell the
#   relative-abundance-weighted mean of that trait over the species
#   present. This is the SAME CWM that FD::dbFD produced for the
#   diversity metrics in 1_birdData.Rmd, so the functional composition
#   here maps onto the modelled FDis/FDiv/FEve.
#
#   Same four analyses as the species script, most- to least-
#   descriptive:
#     A. NMDS (unconstrained) on the standardized CWM traits, with
#        severity/time fitted as vectors. Main functional gradient +
#        whether severity/age track it. Uncut stands overlaid.
#     B. RDA (constrained) of CWM traits by severity * time,
#        conditioning out survey effort. Share of FUNCTIONAL variation
#        attributable to harvest intensity and its dependence on age.
#     C. PERMANOVA (adonis2) + dispersion check (betadisper) on the
#        functional distances -- the formal test of the severity/time
#        effect on trait composition, guarded against a dispersion
#        artefact.
#     D. Trait-severity association -- which TRAITS differ across the
#        unharvested control + severity bins (the functional analogue
#        of the species-script indicator-species table).
#
# WHY CWM + STANDARDIZED EUCLIDEAN (not Hellinger / Bray-Curtis)
#   The species script uses Hellinger/Bray-Curtis because a site x
#   species matrix is compositional count data with the double-zero
#   problem. A CWM matrix is instead a set of CONTINUOUS trait axes on
#   incommensurate scales (body mass in grams vs diet proportions in
#   0-1), so the community-ecology-correct handling is to Z-SCORE each
#   trait (equal weighting) and use EUCLIDEAN distance / a correlation-
#   based RDA/PCA -- exactly the FD-metric footing. Set
#   `transform_method` / `dist_method` to change.
#
# GRAIN & EFFORT
#   CWM is computed from abundance summed per SS x survey_year (the
#   same grain as the species matrix and the diversity metrics), on
#   RELATIVE abundances (so effort differences in total counts do not
#   inflate the weights). Effort (si_z) is additionally partialled out
#   via Condition() in the RDA. State both when reporting.
#
# NON-INDEPENDENCE
#   Repeated site-years nested in harvest blocks (HFI_ID). Permutation
#   tests (RDA anova, PERMANOVA) restrict shuffling WITHIN blocks via
#   how(blocks = HFI_ID); bootstrap CIs resample whole blocks.
#
# SCOPE
#   As in the species script: the constrained RDA (B) is fit on ALL
#   site-years with unharvested controls encoded as "fully recovered"
#   (severity 0, time = max observed) so the biplot (Section 9) shows
#   the uncut group as a FITTED ellipse; the NMDS (A), PERMANOVA (C)
#   and trait-association (D) analyses keep the controls as their OWN
#   group so uncut stands are distinguished from the dNBR bins.
#
# BEFORE RUNNING (search for `## VERIFY`)
#   1. Data paths + object names (wide bird matrix; trait table;
#      filtered covars).
#   2. Key columns: severity (dNBR_perc), time (ss_dst_timelag_nbr),
#      block (HFI_ID), effort (sampling_intensity), reference flag.
#   3. Species-column identification in the wide matrix.
#   4. Trait set + body-mass log + transform / distance choice.
#
# RUNTIME
#   NMDS (Section 5) is the slow step; toggle with run_nmds. The CWM
#   matrix has only ~20 trait columns, so RDA/PERMANOVA/PRC are fast.
#   Run section by section the first time rather than sourcing blindly.
# ====================================================================

# ---- section banner helper -----------------------------------------
# Announce the START / DONE of each numbered section (with a
# timestamp) so a long source() run is easy to follow in the console.
n_sections <- 15L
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
library(vegan) # ordination, PERMANOVA, distances
# Optional (guarded at point of use): ggrepel, patchwork.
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
# Species-level functional traits (EltonTraits), one row per species
# code (SPEC). Same source used for FD::dbFD in 1_birdData.Rmd.
trait_file <- file.path(
    "0_data",
    "manual",
    "bird",
    "bd_traits_full_2023-03-20.rData"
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
load(trait_file) # -> bd_traits_full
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
spec_var <- "SPEC" # species-code column in the trait table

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

## VERIFY 4: trait set + transforms.
# CONTINUOUS EltonTraits used for the CWM (mirrors the FD::dbFD set in
# 1_birdData.Rmd, minus the categorical Diet.5Cat which CWM cannot
# average). Diet proportions (0-1), foraging-stratum use (0-100),
# two binaries (0/1) and body mass. Near-zero-variance CWM columns
# (e.g. pelagic/fish diet for boreal birds) are dropped in Section 3.
trait_cols <- c(
    "Diet.Inv",
    "Diet.Vend",
    "Diet.Vect",
    "Diet.Vfish",
    "Diet.Vunk",
    "Diet.Scav",
    "Diet.Fruit",
    "Diet.Nect",
    "Diet.Seed",
    "Diet.PlantO",
    "ForStrat.watbelowsurf",
    "ForStrat.wataroundsurf",
    "ForStrat.ground",
    "ForStrat.understory",
    "ForStrat.midhigh",
    "ForStrat.canopy",
    "ForStrat.aerial",
    "PelagicSpecialist",
    "Nocturnal",
    "BodyMass.Value"
)
# Body mass is strongly right-skewed; log10 it at the SPECIES level
# before weighting so the CWM is not dominated by a few heavy taxa
# (standard practice; the diversity metrics used raw mass -- note the
# difference when reporting).
log_bodymass <- TRUE
mass_col <- "BodyMass.Value"
#   "scale" -> Z-score each CWM trait (equal weighting; the analysis
#   default and the correct footing for incommensurate trait units).
transform_method <- "scale"
dist_method <- "euclidean" # standardized-Euclidean on the scaled CWM
nzv_tol <- 1e-8 # drop CWM traits with SD <= this (no signal)

## Run controls
set.seed(2026)
run_nmds <- TRUE # Section 5 (slow); FALSE to skip
run_rda <- TRUE # Section 6
run_permanova <- TRUE # Section 7
run_assoc <- TRUE # Section 8 (trait-severity association)
run_recovery <- TRUE # Sections 10-13: functional recovery views
match_glmm_filter <- TRUE # apply n_count <= 5 as in 5_GLMMs.Rmd
min_species_occ <- 5 # drop spp in < this many analysis site-years
# (before CWM, so ultra-rare species do not drive the trait means)
n_perm <- 999 # permutations for RDA anova / PERMANOVA
nmds_max_sites <- 1500 # cap NMDS sites for speed (NA = use all)
max_pts_display <- 300 # cap PLOTTED points per class (display only;
# NA = plot all). Thinning only affects the point layer -- ellipses,
# centroids, and every statistical test still use ALL site-years.

# Severity classes (Parts C/D and all plots): the harvested dNBR range
# is cut into `n_sev_bins` DATA-DRIVEN EQUAL-COUNT (quantile) classes
# so every severity class holds a COMPARABLE number of site-years. The
# breaks + %-range labels are computed from the analysis data in
# Section 3. Unharvested site-years form a separate `ctrl_label`
# control group (ordered first). Identical scheme to the species
# script, so the two ordinations use the SAME severity binning.
n_sev_bins <- 4 # number of equal-count harvested severity classes
# NOTE: dNBR has a heavy tied mass at low severity, so equal-count
# binning is imperfect; n_sev_bins = 4 lands very uneven while 5 is
# more balanced. The printed per-class counts (Section 3) show it.
ctrl_label <- "unharvested" # unharvested control group label

# Successional time windows for the recovery views (Sections 10-13):
# 5-yr bins mirroring the recovery curves in 6_validation.R.
rec_window_breaks <- c(0, 5, 10, 15, 20, 25)
rec_window_labels <- c("0-5", "5-10", "10-15", "15-20", "20-25")
rec_min_cell <- 8 # min harvested site-years per window x class cell
rec_n_boot <- 199 # block-bootstrap replicates for trajectory CIs

out_data <- "3_output/community"
out_fig <- "3_output/figures/community"
dir.create(out_data, showWarnings = FALSE, recursive = TRUE)
dir.create(out_fig, showWarnings = FALSE, recursive = TRUE)
section_msg(2, "Parameters & data setup", "DONE")

# 3. Build the functional (CWM) matrix -------------------------------
section_msg(3, "Build functional (CWM) matrix", "START")
# Sum species abundances per SS x survey_year (across repeated
# visits) -- identical grain to 1_birdData.Rmd -- then convert to a
# CWM trait matrix so the functional composition maps 1:1 onto the
# modelled FDis/FDiv/FEve.
comm_long <- bd_wide %>%
    dplyr::select(-dplyr::any_of(meta_cols)) %>%
    dplyr::group_by(SS, .data[[year_var]]) %>%
    dplyr::summarise(
        dplyr::across(dplyr::everything(), ~ sum(.x, na.rm = TRUE)),
        .groups = "drop"
    )

# Trait table: keep the CWM trait set, set species codes as row names.
# Body mass is log10'd here (species level) if requested.
trait_tab <- bd_traits_full %>%
    dplyr::select(dplyr::all_of(c(spec_var, trait_cols))) %>%
    dplyr::distinct() %>%
    dplyr::group_by(.data[[spec_var]]) %>%
    dplyr::slice(1) %>% # one row per species code
    dplyr::ungroup()
traits_mat <- as.matrix(trait_tab[, trait_cols, drop = FALSE])
rownames(traits_mat) <- trait_tab[[spec_var]]
if (log_bodymass && mass_col %in% colnames(traits_mat)) {
    traits_mat[, mass_col] <- log10(traits_mat[, mass_col] + 1)
}
# drop species with any missing trait (cannot contribute a full CWM)
traits_mat <- traits_mat[stats::complete.cases(traits_mat), , drop = FALSE]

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

# keep only species that carry traits (so CWM weights sum over the
# trait-covered assemblage; report the coverage).
shared_sp <- intersect(colnames(comm_all), rownames(traits_mat))
cat(sprintf(
    "  species in matrix: %d; with traits: %d (%.1f%% of columns)\n",
    ncol(comm_all),
    length(shared_sp),
    100 * length(shared_sp) / ncol(comm_all)
))
comm_all <- comm_all[, shared_sp, drop = FALSE]
traits_mat <- traits_mat[shared_sp, , drop = FALSE]

# Standardized effort (for Condition() in the RDA) computed on the
# full aligned set BEFORE any per-analysis subsetting.
env_all$si_z <- as.numeric(scale(env_all[[effort_var]]))

cat(sprintf(
    "  aligned site-years: %d  (harvested: %d, reference: %d)\n",
    nrow(env_all),
    sum(env_all[[ref_flag]] != ref_level),
    sum(env_all[[ref_flag]] == ref_level)
))

# Helper: from a species community matrix + aligned env, build the
# STANDARDIZED CWM trait matrix. Drops rare species first (so the CWM
# is not driven by singletons), computes relative-abundance-weighted
# trait means, drops near-zero-variance trait columns, then Z-scores.
# Returns the cleaned species matrix, the raw + scaled CWM, and env.
prep_cwm <- function(
    comm,
    env,
    traits = traits_mat,
    transform = transform_method,
    min_occ = min_species_occ,
    nzv = nzv_tol
) {
    # drop species occurring in < min_occ site-years within this subset
    occ <- colSums(comm > 0)
    comm <- comm[, occ >= min_occ, drop = FALSE]
    comm <- comm[, colSums(comm) > 0, drop = FALSE]
    # keep species that have traits, in matching order
    sp <- intersect(colnames(comm), rownames(traits))
    comm <- comm[, sp, drop = FALSE]
    tr <- traits[sp, , drop = FALSE]
    # drop site-years with no trait-covered individuals
    keep_row <- rowSums(comm) > 0
    comm <- comm[keep_row, , drop = FALSE]
    env <- env[keep_row, , drop = FALSE]
    # relative abundance -> community-weighted mean traits (site x trait)
    rel <- sweep(as.matrix(comm), 1, rowSums(comm), "/")
    cwm_raw <- rel %*% tr
    # drop traits with (near) zero variance across site-years: no signal
    # and they would break the Z-score / correlation-based RDA.
    keep_tr <- apply(cwm_raw, 2, stats::sd) > nzv
    if (any(!keep_tr)) {
        cat(sprintf(
            "  dropped near-constant CWM trait(s): %s\n",
            paste(colnames(cwm_raw)[!keep_tr], collapse = ", ")
        ))
    }
    cwm_raw <- cwm_raw[, keep_tr, drop = FALSE]
    trans <- switch(
        transform,
        scale = scale(cwm_raw), # Z-score each trait (analysis default)
        none = cwm_raw,
        stop("unknown transform_method: ", transform)
    )
    # strip scale() attributes to a plain matrix for downstream tools
    cwm_z <- matrix(
        as.numeric(trans),
        nrow = nrow(trans),
        dimnames = dimnames(trans)
    )
    list(comm = comm, cwm_raw = cwm_raw, cwm = cwm_z, env = env)
}

# DATA-DRIVEN severity breaks: cut the HARVESTED dNBR range into
# n_sev_bins equal-count (quantile) classes (identical to the species
# script). unique() guards against collapsed breaks; labels are each
# bin's rounded dNBR % range.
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
# site-years are the `ctrl_label` control class (ordered first).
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
env_all$sev_class <- make_sev_class(
    env_all[[sev_var]],
    is_ref = env_all[[ref_flag]] == ref_level
)
cat("  severity-class site-year counts:\n")
print(table(env_all$sev_class))

# Shared discrete palette: green control + a yellow -> dark-red ramp
# over the severity bins (identical to the species script).
sev_pal <- c(
    setNames("#1b9e77", ctrl_label),
    setNames(
        grDevices::colorRampPalette(
            c("#fdae61", "#f46d43", "#d73027", "#a50026", "#67001f")
        )(length(sev_class_labels)),
        sev_class_labels
    )
)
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
section_msg(3, "Build functional (CWM) matrix", "DONE")

# 4. Reusable plotting theme + helpers -------------------------------
section_msg(4, "Plot theme + helpers", "START")
# Matches the look used in 5_GLMMs.Rmd / 6_validation.R / the species
# ordination script.
theme_ord <- theme(
    panel.background = element_blank(),
    legend.key = element_rect(colour = "transparent", fill = "white"),
    axis.ticks = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = .2),
    axis.title.y = element_text(margin = margin(r = 10)),
    axis.title.x = element_text(margin = margin(t = 10)),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_blank(),
    plot.subtitle = element_blank(),
    legend.position = "right"
)

# Display-only overplotting control: return the row indices to KEEP so
# each group contributes at most `n` PLOTTED points. Ellipses/centroids
# are still computed from the full data.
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

# Faceted ordination grid (Section 12), reusable across binning
# schemes. `sc` = severity class per rec_env row (controls =
# ctrl_label); `pal` the named palette (non-control names set the row
# order/bins). Grid = severity bin (rows) x time window (cols); the
# uncut baseline is repeated in every panel; each group gets a
# translucent 95% ellipse (robust type = "t") + centroid dot. Operates
# on the FUNCTIONAL PCoA (rec_pcoa) built in Section 11 -- axes are
# functional-composition axes, not species axes.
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
    hp <- df[!df$is_ctrl & !is.na(df$window) & df$sev_class %in% bins, ]
    hp <- data.frame(
        PCo1 = hp$PCo1,
        PCo2 = hp$PCo2,
        sev_class = hp$sev_class,
        row = hp$sev_class,
        col = hp$window,
        stringsAsFactors = FALSE
    )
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
        geom_point(
            data = gdisp,
            size = 0.3,
            alpha = 0.10,
            show.legend = FALSE
        ) +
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
            x = sprintf("Functional PCoA1 (%.1f%%)", pct[1]),
            y = sprintf("Functional PCoA2 (%.1f%%)", pct[2]),
            subtitle = subtitle
        ) +
        theme_ord
}

# Functional-space area (SEAc) + full-space dispersion (betadisper) +
# overlap-with-uncut vs time for one binning scheme (Section 13),
# reusable so the SAME measures can be produced for different severity
# bins. `sc` = severity class per rec_env row (controls = ctrl_label);
# `pal` its palette; `tag` a filename suffix; `scheme` a subtitle
# label. Writes the THREE-panel figure (SEAc, betadisper, ellipse
# overlap; patchwork if available, else three files) and the per-cell
# area/dispersion/overlap table. Relies on rec_pcoa/rec_D, rec_env,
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
    hv$block <- ifelse(
        is.na(hv$block),
        paste0("h_", seq_len(nrow(hv))),
        hv$block
    )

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
                if (length(ix) >= 3) {
                    m[w, cl] <- seac_of(df$PCo1[ix], df$PCo2[ix])
                }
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
    key <- cbind(
        as.character(seac_tab$window),
        as.character(seac_tab$sev_class)
    )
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
    # bivariate ellipse (functional PCoA1-2) that falls INSIDE the uncut
    # baseline ellipse. 0 = disjoint; 1 = the class sits entirely within
    # the uncut functional envelope. Rising across windows = the
    # community moving back into the uncut trait cloud -- the location
    # analogue SEAc (size only) cannot show. Monte-Carlo estimate; block-
    # bootstrap CIs with the baseline held fixed (as in Section 10).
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
        aes(
            window,
            SEAc,
            colour = sev_class,
            fill = sev_class,
            group = sev_class
        )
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
            y = "SEAc (n-corrected ellipse area,\nfunctional PCoA1-2)",
            subtitle = paste0(
                "2-axis functional area (",
                scheme,
                "); dashed = uncut baseline"
            )
        ) +
        theme_ord

    # ---- (ii) betadisper: full-space functional dispersion ---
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
    bcell <- data.frame(
        dist = bd$distances,
        grp = grp,
        stringsAsFactors = FALSE
    )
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
            y = "Mean distance to centroid\n(full standardized-trait space)",
            subtitle = paste0(
                "Dimension-complete functional dispersion, ANCHOR (",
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
                paste0("func_area_dispersion", tag, "_", Sys.Date(), ".png")
            ),
            p_seac /
                p_beta /
                p_overlap +
                patchwork::plot_layout(guides = "collect"),
            width = 8,
            height = 12,
            dpi = 300
        )
    } else {
        ggsave(
            file.path(
                out_fig,
                paste0("func_seac", tag, "_", Sys.Date(), ".png")
            ),
            p_seac,
            width = 7.5,
            height = 4.5,
            dpi = 300
        )
        ggsave(
            file.path(
                out_fig,
                paste0("func_betadisper", tag, "_", Sys.Date(), ".png")
            ),
            p_beta,
            width = 7.5,
            height = 4.5,
            dpi = 300
        )
        ggsave(
            file.path(
                out_fig,
                paste0("func_overlap", tag, "_", Sys.Date(), ".png")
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
            paste0("func_area_dispersion", tag, "_", Sys.Date(), ".csv")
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
    invisible(area_tab)
}
section_msg(4, "Plot theme + helpers", "DONE")

# 5. NMDS (unconstrained, Part A) ------------------------------------
section_msg(5, "NMDS (Part A)", "START")
# Unconstrained view of the dominant FUNCTIONAL gradient (standardized
# CWM traits, Euclidean), with severity + time fitted post-hoc
# (envfit). Harvested + reference site-years together, so the uncut
# cloud shows where post-harvest trait syndromes sit relative to
# un-cut stands.
if (run_nmds) {
    pc <- prep_cwm(comm_all, env_all)
    env_nmds <- pc$env
    cwm_nmds <- pc$cwm

    if (!is.na(nmds_max_sites) && nrow(cwm_nmds) > nmds_max_sites) {
        idx <- sample(seq_len(nrow(cwm_nmds)), nmds_max_sites)
        cwm_nmds <- cwm_nmds[idx, , drop = FALSE]
        env_nmds <- env_nmds[idx, , drop = FALSE]
        cat(sprintf("  NMDS subsampled to %d site-years\n", nmds_max_sites))
    }

    fd <- vegan::vegdist(cwm_nmds, method = dist_method)
    nmds <- vegan::metaMDS(fd, k = 2, trymax = 50, trace = FALSE)
    cat(sprintf("  NMDS stress = %.3f\n", nmds$stress))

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
            x = "NMDS1 (functional)",
            y = "NMDS2 (functional)",
            subtitle = sprintf("Stress = %.3f", nmds$stress)
        ) +
        theme_ord

    ggsave(
        file.path(out_fig, paste0("func_nmds_severity_", Sys.Date(), ".png")),
        p_nmds,
        width = 7,
        height = 5,
        dpi = 300
    )
    save(
        nmds,
        ef,
        scores_df,
        file = file.path(out_data, paste0("func_nmds_", Sys.Date(), ".rData"))
    )
    cat("  wrote functional NMDS figure + object\n")
} else {
    cat("  run_nmds = FALSE -> Part A skipped\n")
}
section_msg(5, "NMDS (Part A)", "DONE")

# 6. Constrained RDA (Part B) ----------------------------------------
section_msg(6, "Constrained RDA (Part B)", "START")
# Constrain the CWM trait composition by severity * time, partialling
# out survey effort (si_z) via Condition(). Because the traits are
# Z-scored, this is a CORRELATION-based (standardized) RDA. anova.cca
# tests each term with permutations RESTRICTED WITHIN harvest blocks;
# RsquareAdj gives the adjusted share of FUNCTIONAL variation explained.
if (run_rda) {
    # Fit on ALL site-years: unharvested controls encoded as "fully
    # recovered" (severity 0, time = max observed) so the biplot
    # (Section 9) shows the uncut group as a FITTED ellipse.
    is_ref <- env_all[[ref_flag]] == ref_level
    env_rda_in <- env_all
    max_time <- max(env_rda_in[[time_var]][!is_ref], na.rm = TRUE)
    env_rda_in[[sev_var]][is_ref] <- 0
    env_rda_in[[time_var]][is_ref] <- max_time
    cat(sprintf(
        "  encoded %d unharvested controls as severity 0 / time %.1f\n",
        sum(is_ref),
        max_time
    ))

    pc <- prep_cwm(comm_all, env_rda_in)
    env_r <- pc$env
    func <- pc$cwm

    rda_form <- as.formula(paste0(
        "func ~ ",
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

    blk_r <- ifelse(
        is.na(env_r[[group_var]]),
        paste0("ctrl_", seq_len(nrow(env_r))),
        as.character(env_r[[group_var]])
    )
    ctrl <- permute::how(nperm = n_perm, blocks = factor(blk_r))
    rda_anova <- anova(rda_mod, by = "term", permutations = ctrl)
    print(rda_anova)

    # triplot: sites coloured by time-since-harvest, severity/time
    # biplot arrows overlaid
    sit <- as.data.frame(vegan::scores(rda_mod, display = "sites", scaling = 2))
    names(sit) <- c("RDA1", "RDA2")
    sit$time <- env_r[[time_var]]
    sit_disp <- sit[thin_rows(env_r$sev_class), ]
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
        file.path(out_fig, paste0("func_rda_triplot_", Sys.Date(), ".png")),
        p_rda,
        width = 7,
        height = 5,
        dpi = 300
    )
    save(
        rda_mod,
        rda_anova,
        r2,
        file = file.path(out_data, paste0("func_rda_", Sys.Date(), ".rData"))
    )
    cat("  wrote functional RDA figure + object\n")
} else {
    cat("  run_rda = FALSE -> Part B skipped\n")
}
section_msg(6, "Constrained RDA (Part B)", "DONE")

# 7. PERMANOVA + dispersion (Part C) ---------------------------------
section_msg(7, "PERMANOVA + dispersion (Part C)", "START")
# adonis2 tests whether functional centroids differ along
# severity * time; betadisper checks whether a significant result could
# instead be driven by unequal within-group dispersion in trait space.
# Permutations blocked within harvest polygons.
if (run_permanova) {
    # (1) Harvested-only continuous test: does trait composition track
    # severity * time? (functional analog of the GLMM interaction).
    harv <- env_all[[ref_flag]] != ref_level
    pc_h <- prep_cwm(
        comm_all[harv, , drop = FALSE],
        env_all[harv, , drop = FALSE]
    )
    env_h <- pc_h$env
    fd_h <- vegan::vegdist(pc_h$cwm, method = dist_method)
    ctrl_h <- permute::how(
        nperm = n_perm,
        blocks = factor(env_h[[group_var]])
    )
    perm_form <- as.formula(paste0("fd_h ~ ", sev_var, " * ", time_var))
    permanova <- vegan::adonis2(
        perm_form,
        data = env_h,
        permutations = ctrl_h,
        by = "terms"
    )
    cat("  (1) harvested severity * time PERMANOVA (functional):\n")
    print(permanova)

    # (2) All site-years: do the severity classes (unharvested control +
    # dNBR bins) differ in trait composition? The formal test that
    # DISTINGUISHES uncut stands from the severity groupings functionally.
    pc_a <- prep_cwm(comm_all, env_all)
    env_a <- pc_a$env
    fd_a <- vegan::vegdist(pc_a$cwm, method = dist_method)
    sev_class <- env_a$sev_class
    blk <- ifelse(
        is.na(env_a[[group_var]]),
        paste0("ctrl_", seq_len(nrow(env_a))),
        as.character(env_a[[group_var]])
    )
    ctrl_a <- permute::how(nperm = n_perm, blocks = factor(blk))
    permanova_class <- vegan::adonis2(
        fd_a ~ sev_class,
        data = data.frame(sev_class = sev_class),
        permutations = ctrl_a,
        by = "terms"
    )
    cat("  (2) severity-class PERMANOVA (incl. unharvested control):\n")
    print(permanova_class)

    cat("  severity-class sizes:\n")
    print(table(sev_class))
    bd_disp <- vegan::betadisper(fd_a, sev_class)
    disp_test <- anova(bd_disp)
    cat("  betadisper (functional dispersion) test:\n")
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
        file = file.path(
            out_data,
            paste0("func_permanova_", Sys.Date(), ".rData")
        )
    )
    cat("  wrote functional PERMANOVA object\n")
} else {
    cat("  run_permanova = FALSE -> Part C skipped\n")
}
section_msg(7, "PERMANOVA + dispersion (Part C)", "DONE")

# 8. Trait-severity association (Part D) -----------------------------
section_msg(8, "Trait-severity association (Part D)", "START")
# The functional analogue of the species-script indicator-species
# table: which TRAITS differ across the unharvested control + severity
# bins? For each CWM trait, a Kruskal-Wallis test across the severity
# classes (non-parametric; CWMs are bounded/skewed), an epsilon-squared
# effect size (share of rank variance explained by class), and the
# per-class mean CWM. Traits are ranked by effect size so the strongest
# functional discriminators head the table. This names the diet /
# foraging / body-size axes that characterize uncut vs low- vs high-
# severity assemblages -- the concrete functional-composition result.
if (run_assoc) {
    pc <- prep_cwm(comm_all, env_all)
    env_d <- pc$env
    cwm_raw <- pc$cwm_raw # untransformed CWM (interpretable units)
    sev_class <- factor(as.character(env_d$sev_class), levels = names(sev_pal))
    traits_here <- colnames(cwm_raw)

    # epsilon-squared for Kruskal-Wallis: (H - k + 1) / (n - k)
    eps2_kw <- function(H, k, n) (H - k + 1) / (n - k)

    k_cl <- nlevels(droplevels(sev_class))
    n_all <- length(sev_class)
    assoc <- do.call(
        rbind,
        lapply(traits_here, function(tr) {
            y <- cwm_raw[, tr]
            kt <- suppressWarnings(stats::kruskal.test(y, sev_class))
            data.frame(
                trait = tr,
                H = unname(kt$statistic),
                df = unname(kt$parameter),
                p.value = kt$p.value,
                epsilon2 = eps2_kw(unname(kt$statistic), k_cl, n_all),
                stringsAsFactors = FALSE
            )
        })
    )
    # per-class mean CWM (wide: one column per severity class)
    class_means <- t(vapply(
        traits_here,
        function(tr) {
            tapply(cwm_raw[, tr], sev_class, mean, na.rm = TRUE)[levels(
                sev_class
            )]
        },
        numeric(nlevels(sev_class))
    ))
    colnames(class_means) <- paste0("mean_", levels(sev_class))
    assoc <- cbind(assoc, class_means[assoc$trait, , drop = FALSE])
    assoc <- assoc[order(-assoc$epsilon2), ]
    assoc$p.adj <- p.adjust(assoc$p.value, method = "BH")

    cat("  trait-severity association (ranked by epsilon^2):\n")
    print(
        assoc[, c("trait", "H", "p.value", "p.adj", "epsilon2")],
        row.names = FALSE,
        digits = 3
    )

    write.csv(
        assoc,
        file.path(out_data, paste0("func_trait_assoc_", Sys.Date(), ".csv")),
        row.names = FALSE
    )
    save(
        assoc,
        file = file.path(
            out_data,
            paste0("func_trait_assoc_", Sys.Date(), ".rData")
        )
    )
    cat(sprintf(
        "  wrote trait-association table (%d traits; %d with BH p <= 0.05)\n",
        nrow(assoc),
        sum(assoc$p.adj <= 0.05, na.rm = TRUE)
    ))
} else {
    cat("  run_assoc = FALSE -> Part D skipped\n")
}
section_msg(8, "Trait-severity association (Part D)", "DONE")

# 9. Functional biplot (trait vectors) -------------------------------
section_msg(9, "Functional biplot (trait vectors)", "START")
# The headline functional figure. Reuses the constrained RDA from
# Section 6 (axes severity/time-constrained):
#   - site scores grouped by severity class with 95% confidence
#     ELLIPSES (the circles = functional communities),
#   - unharvested controls are FITTED in the RDA (encoded as severity
#     0 / max time), so the uncut group is a real ellipse,
#   - TRAIT VECTORS (arrows) for the n_trait_label traits with the
#     largest loadings, labelled at their RDA scores -- these name the
#     diet / foraging / body-size axes that drive the separation
#     (the functional counterpart to the species labels in the species
#     biplot).
# Uses ggrepel for non-overlapping labels if installed.
n_trait_label <- 12 # top traits to draw as vectors (by |RDA score|)
if (run_rda && exists("rda_mod")) {
    sit <- as.data.frame(
        vegan::scores(rda_mod, display = "sites", scaling = 2)
    )
    names(sit) <- c("RDA1", "RDA2")
    sit$sev_class <- env_r$sev_class
    sit <- sit[!is.na(sit$sev_class), ]
    cat("  biplot site-years per class (harvested bins + control):\n")
    print(table(sit$sev_class))
    cls_freq <- table(sit$sev_class)
    sit <- sit[order(-as.integer(cls_freq[as.character(sit$sev_class)])), ]

    cent <- aggregate(cbind(RDA1, RDA2) ~ sev_class, data = sit, FUN = mean)

    # trait (response) scores = loadings; keep the most extreme as vectors
    tr_sc <- as.data.frame(
        vegan::scores(rda_mod, display = "species", scaling = 2)
    )
    names(tr_sc) <- c("RDA1", "RDA2")
    tr_sc$trait <- rownames(tr_sc)
    tr_sc$mag <- sqrt(tr_sc$RDA1^2 + tr_sc$RDA2^2)
    tr_top <- tr_sc[order(-tr_sc$mag), ][
        seq_len(min(n_trait_label, nrow(tr_sc))),
    ]
    # scale arrows to the site-score cloud
    tr_scale <- 0.9 *
        max(abs(sit$RDA1), abs(sit$RDA2)) /
        max(abs(c(tr_top$RDA1, tr_top$RDA2)))

    sit_disp <- sit[thin_rows(sit$sev_class), ]

    base_p <- ggplot(sit, aes(RDA1, RDA2, colour = sev_class)) +
        geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3) +
        geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3) +
        geom_point(data = sit_disp, size = 0.4, alpha = 0.12) +
        stat_ellipse(
            aes(fill = sev_class),
            geom = "polygon",
            type = "t",
            level = 0.95,
            alpha = 0.15,
            colour = NA
        ) +
        stat_ellipse(
            aes(group = sev_class),
            type = "t",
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
        geom_segment(
            data = tr_top,
            aes(x = 0, y = 0, xend = RDA1 * tr_scale, yend = RDA2 * tr_scale),
            inherit.aes = FALSE,
            arrow = arrow(length = unit(0.18, "cm")),
            colour = "grey25",
            linewidth = 0.4
        )

    lab_aes <- aes(
        x = RDA1 * tr_scale * 1.05,
        y = RDA2 * tr_scale * 1.05,
        label = trait
    )
    lab_layer <- if (requireNamespace("ggrepel", quietly = TRUE)) {
        ggrepel::geom_text_repel(
            data = tr_top,
            mapping = lab_aes,
            inherit.aes = FALSE,
            size = 3,
            colour = "grey20",
            max.overlaps = Inf,
            segment.colour = "grey80"
        )
    } else {
        geom_text(
            data = tr_top,
            mapping = lab_aes,
            inherit.aes = FALSE,
            size = 3,
            colour = "grey20",
            vjust = -0.6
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
                "control fitted as severity 0 / max time + dNBR bins); arrows =",
                "trait loadings"
            )
        ) +
        theme_ord

    ggsave(
        file.path(out_fig, paste0("func_severity_biplot_", Sys.Date(), ".png")),
        p_biplot,
        width = 7.5,
        height = 5.5,
        dpi = 300
    )
    cat("  wrote functional severity biplot\n")
} else {
    cat("  need run_rda = TRUE (rda_mod in memory) -> biplot skipped\n")
}
section_msg(9, "Functional biplot (trait vectors)", "DONE")

# 10. Functional recovery trajectory (distance-to-baseline) ----------
section_msg(10, "Recovery trajectory (distance-to-baseline)", "START")
# Functional analogue of the recovery curves in 6_validation.R: for
# each time window (5-yr bins) and severity class, HOW FUNCTIONALLY
# DISSIMILAR is the post-harvest community from the UNHARVESTED
# baseline? Distance = mean standardized-Euclidean distance of each
# harvested site-year's CWM trait vector to the (fixed) pool of
# unharvested controls, averaged within window x class. A shrinking
# distance across windows = functional recovery toward the uncut
# reference.
#   The dashed line + grey band is the WITHIN-control mean distance
#   (the expected functional distance between two uncut communities):
#   the floor a recovering class converges toward (uncut stands are
#   themselves functionally variable, so an exact match is NOT 0).
#   CIs are a BLOCK bootstrap (resample harvest blocks; controls fixed),
#   mirroring 6_validation.R. Cells with < rec_min_cell site-years are
#   dropped.
if (run_recovery) {
    # Shared functional distance for Sections 10-13 (standardized CWM,
    # Euclidean). Computed once and reused.
    rec_pc <- prep_cwm(comm_all, env_all)
    rec_env <- rec_pc$env
    rec_D <- as.matrix(vegan::vegdist(rec_pc$cwm, method = dist_method))

    rec_is_ctrl <- rec_env[[ref_flag]] == ref_level
    ctrl_idx <- which(rec_is_ctrl)
    n_ctrl <- length(ctrl_idx)

    rec_env$window <- factor(NA_character_, levels = rec_window_labels)
    rec_env$window[!rec_is_ctrl] <- as.character(cut(
        rec_env[[time_var]][!rec_is_ctrl],
        breaks = rec_window_breaks,
        labels = rec_window_labels,
        include.lowest = TRUE
    ))

    rec_env$d_to_ctrl <- rowMeans(rec_D[, ctrl_idx, drop = FALSE])
    mctrl <- rowSums(rec_D[ctrl_idx, ctrl_idx, drop = FALSE]) / (n_ctrl - 1)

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

    traj <- harv_df %>%
        dplyr::group_by(window, sev_class) %>%
        dplyr::summarise(
            n = dplyr::n(),
            dist = mean(d_to_ctrl),
            .groups = "drop"
        ) %>%
        dplyr::filter(n >= rec_min_cell)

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
    boot_arr <- simplify2array(boot_list)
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

    baseline_obs <- mean(mctrl)
    base_boot <- vapply(
        seq_len(rec_n_boot),
        function(b) mean(mctrl[sample.int(n_ctrl, n_ctrl, replace = TRUE)]),
        numeric(1)
    )
    baseline_lwr <- as.numeric(quantile(base_boot, 0.025))
    baseline_upr <- as.numeric(quantile(base_boot, 0.975))

    cat("  functional distance-to-baseline per window x class:\n")
    print(as.data.frame(traj), row.names = FALSE)
    cat(sprintf(
        "  within-control baseline distance = %.3f [%.3f, %.3f]\n",
        baseline_obs,
        baseline_lwr,
        baseline_upr
    ))

    harv_classes <- setdiff(names(sev_pal), ctrl_label)

    p_traj <- ggplot(
        traj,
        aes(
            window,
            dist,
            colour = sev_class,
            fill = sev_class,
            group = sev_class
        )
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
        scale_fill_manual(
            values = sev_pal,
            guide = "none",
            limits = harv_classes
        ) +
        labs(
            x = "Time since harvest (yr)",
            y = "Mean functional distance\nto unharvested baseline",
            subtitle = paste(
                "Lower = functionally closer to uncut; dashed line/band =",
                "within-control baseline"
            )
        ) +
        theme_ord

    ggsave(
        file.path(
            out_fig,
            paste0("func_recovery_trajectory_", Sys.Date(), ".png")
        ),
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
            paste0("func_recovery_trajectory_", Sys.Date(), ".rData")
        )
    )
    cat("  wrote functional recovery-trajectory figure + object\n")
} else {
    cat("  run_recovery = FALSE -> Section 10 skipped\n")
}
section_msg(10, "Recovery trajectory (distance-to-baseline)", "DONE")

# 11. Centroid trajectories in shared functional PCoA ----------------
section_msg(11, "Centroid trajectories (shared PCoA)", "START")
# The legible visual companion to Section 10. ONE ordination (PCoA on
# the same functional distances, so axes are SHARED). Plot only each
# severity class's CENTROID per time window, connected by arrows in
# time order (early -> late). Functional recovery reads as a path
# heading toward the fixed unharvested baseline centroid (green star).
# Uncertainty is the block-bootstrap 95% CI of the CENTROID (a cross),
# isolating the group LOCATION shift.
if (run_recovery && exists("rec_D")) {
    pcoa <- cmdscale(rec_D, k = 2, eig = TRUE)
    pos <- pcoa$eig[pcoa$eig > 0]
    pct <- round(100 * pcoa$eig[1:2] / sum(pos), 1)
    rec_pcoa <- pcoa # cache the shared functional PCoA for Sections 12-13
    rec_pct <- pct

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

    cen <- harv %>%
        dplyr::group_by(window, sev_class) %>%
        dplyr::summarise(
            n = dplyr::n(),
            PCo1 = mean(PCo1),
            PCo2 = mean(PCo2),
            .groups = "drop"
        ) %>%
        dplyr::filter(n >= rec_min_cell)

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
    cen <- cen %>% dplyr::arrange(sev_class, window)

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
    p_cen <- ggplot(
        cen,
        aes(PCo1, PCo2, colour = sev_class, group = sev_class)
    ) +
        geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3) +
        geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3) +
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
            x = sprintf("Functional PCoA1 (%.1f%%)", pct[1]),
            y = sprintf("Functional PCoA2 (%.1f%%)", pct[2]),
            subtitle = paste0(
                "Centroid path per severity class over time (arrows early->late)\n",
                "crosses = 95% centroid CI; green star = uncut baseline"
            )
        ) +
        theme_ord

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
        file.path(
            out_fig,
            paste0("func_recovery_centroid_traj_", Sys.Date(), ".png")
        ),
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
            paste0("func_recovery_centroid_traj_", Sys.Date(), ".rData")
        )
    )
    cat("  wrote functional centroid-trajectory ordination\n")
} else {
    cat("  need run_recovery = TRUE (rec_D in memory) -> Section 11 skipped\n")
}
section_msg(11, "Centroid trajectories (shared PCoA)", "DONE")

# 12. Faceted ordination grids (severity x time) --------------------
section_msg(12, "Faceted ordination grids (severity x time)", "START")
# Small-multiples companion to Sections 10-11 on the SAME shared
# functional PCoA axes. GRID: one ROW per severity bin, one COLUMN per
# time window; the uncut baseline cloud repeated in EVERY panel (green)
# as the fixed reference. Read ACROSS a row for a bin's functional
# recovery over time; DOWN a column to compare bins at one age. Two
# grids via `ord_grid_plot`: (a) quantile bins (default) and (b) fixed
# even-width dNBR bins matching 6_validation.R.
if (run_recovery && exists("rec_D")) {
    if (!exists("rec_pcoa")) {
        rec_pcoa <- cmdscale(rec_D, k = 2, eig = TRUE)
        rec_pct <- round(
            100 * rec_pcoa$eig[1:2] / sum(rec_pcoa$eig[rec_pcoa$eig > 0]),
            1
        )
    }

    p_grid <- ord_grid_plot(
        rec_env$sev_class,
        sev_pal,
        paste(
            "Rows = severity bin (data-driven quantile), cols = time since",
            "harvest (yr); green = uncut baseline; dots = centroids"
        )
    )
    ggsave(
        file.path(
            out_fig,
            paste0("func_recovery_ordination_grid_", Sys.Date(), ".png")
        ),
        p_grid,
        width = 11,
        height = 10,
        dpi = 300
    )

    fx_labels <- c("0-20", "20-40", "40-60", "60-80", "80-100")
    fx_class <- cut(
        rec_env[[sev_var]],
        breaks = seq(0, 1, by = 0.2),
        labels = fx_labels,
        include.lowest = TRUE
    )
    fx_class <- factor(
        as.character(fx_class),
        levels = c(ctrl_label, fx_labels)
    )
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
            paste0(
                "func_recovery_ordination_grid_fixedbins_",
                Sys.Date(),
                ".png"
            )
        ),
        p_grid_fx,
        width = 11,
        height = 9,
        dpi = 300
    )
    cat("  wrote functional ordination grids (quantile + fixed bins)\n")
} else {
    cat("  need run_recovery = TRUE (rec_D in memory) -> Section 12 skipped\n")
}
section_msg(12, "Faceted ordination grids (severity x time)", "DONE")

# 13. Functional area & dispersion vs time ---------------------------
section_msg(13, "Functional area & dispersion (SEAc + betadisper)", "START")
# QUANTITATIVE companion to the ordination grids: three complementary
# measures of how much functional space each severity class occupies
# per time window, and whether it changes with recovery.
#   (i)  SEAc -- small-sample-corrected standard ellipse area on the
#        two functional PCoA axes; block-bootstrap CIs; dashed line/band
#        = uncut-baseline SEAc.
#   (ii) betadisper -- mean distance to the group centroid in the FULL
#        standardized-trait space (ALL axes). ANCHOR any "functional
#        area/heterogeneity changes with recovery" claim on this, not
#        on the 2-axis ellipse area.
#   (iii) ellipse overlap with uncut -- fraction of each cell's 95%
#        functional-PCoA1-2 ellipse INSIDE the uncut baseline ellipse
#        (0 = disjoint, 1 = fully within). A LOCATION/recovery measure:
#        rising overlap = the class moving back into the uncut trait
#        cloud. Monte-Carlo estimate, block-bootstrap CIs.
# Both binning schemes are produced via the shared `area_dispersion`.
if (run_recovery && exists("rec_D")) {
    if (!exists("rec_pcoa")) {
        rec_pcoa <- cmdscale(rec_D, k = 2, eig = TRUE)
        rec_pct <- round(
            100 * rec_pcoa$eig[1:2] / sum(rec_pcoa$eig[rec_pcoa$eig > 0]),
            1
        )
    }

    area_dispersion(rec_env$sev_class, sev_pal, "", "quantile bins")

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

    cat("  wrote functional area/dispersion figures + tables\n")
} else {
    cat("  need run_recovery = TRUE (rec_D in memory) -> Section 13 skipped\n")
}
section_msg(13, "Functional area & dispersion (SEAc + betadisper)", "DONE")

# 14. Principal Response Curves (PRC, formal) ------------------------
section_msg(14, "Principal Response Curves (PRC)", "START")
# The publication-standard, INFERENTIAL version of the recovery
# question, on the CWM traits: PRC is an RDA of trait composition on
# treatment x time that PARTIALS OUT the overall temporal trend, so
# each severity class is shown as its DEVIATION FROM THE UNHARVESTED
# CONTROL through time (control = flat 0 line). One curve per severity
# class + a TRAIT-weight axis naming the traits driving positive vs
# negative deviations.
#   CONTROL/TIME CAVEAT (as in the species script): controls carry no
#   time, so the uncut pool is treated as a TIME-INVARIANT baseline and
#   distributed at random across windows. The design is not a true
#   repeated-measures panel, so read the permutation p as APPROXIMATE
#   and lead with the curve shape.
if (run_recovery && exists("rec_pc")) {
    n_prc_traits <- 12 # traits to name on the weight axis (by |weight|)

    # standardized CWM response, aligned to rec_env rows.
    prc_resp_full <- rec_pc$cwm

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

    sel <- !is.na(p_win) & p_trt %in% names(sev_pal)
    resp <- prc_resp_full[sel, , drop = FALSE]
    trt <- factor(
        p_trt[sel],
        levels = c(ctrl_label, setdiff(names(sev_pal), ctrl_label))
    )
    tim <- factor(p_win[sel], levels = rec_window_labels)

    prc_mod <- vegan::prc(response = resp, treatment = trt, time = tim)
    prc_sm <- summary(prc_mod, scaling = 2)

    cdf <- as.data.frame(as.table(prc_sm$coefficients))
    names(cdf) <- c("sev_class", "window", "coef")
    cdf$window <- factor(as.character(cdf$window), levels = rec_window_labels)
    cdf$xpos <- as.integer(cdf$window)
    cdf$sev_class <- factor(
        as.character(cdf$sev_class),
        levels = names(sev_pal)
    )

    sp_df <- data.frame(
        trait = names(prc_sm$sp),
        weight = as.numeric(prc_sm$sp),
        stringsAsFactors = FALSE
    )
    sp_top <- sp_df[order(-abs(sp_df$weight)), ][
        seq_len(min(n_prc_traits, nrow(sp_df))),
    ]
    xmax <- length(rec_window_labels)
    sp_top$xpos <- xmax + 0.55

    prc_anova <- anova(prc_mod, permutations = n_perm)
    cat("  PRC global permutation test (APPROXIMATE -- see caveat):\n")
    print(prc_anova)
    cat("  top trait weights (+ = with high-deviation classes):\n")
    print(sp_top[, c("trait", "weight")], row.names = FALSE)

    base_col <- sev_pal[[ctrl_label]]
    p_prc <- ggplot(
        cdf,
        aes(xpos, coef, colour = sev_class, group = sev_class)
    ) +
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
                "Curves = each class's functional deviation from uncut over ",
                "time\n(right = trait weights on the same axis)"
            )
        ) +
        theme_ord

    if (requireNamespace("ggrepel", quietly = TRUE)) {
        p_prc <- p_prc +
            ggrepel::geom_text_repel(
                data = sp_top,
                aes(x = xpos, y = weight, label = trait),
                inherit.aes = FALSE,
                size = 2.7,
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
                aes(x = xpos, y = weight, label = trait),
                inherit.aes = FALSE,
                size = 2.7,
                colour = "grey25",
                hjust = 0
            )
    }

    ggsave(
        file.path(out_fig, paste0("func_recovery_prc_", Sys.Date(), ".png")),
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
        file = file.path(
            out_data,
            paste0("func_recovery_prc_", Sys.Date(), ".rData")
        )
    )
    cat("  wrote functional PRC figure + object\n")
} else {
    cat("  need run_recovery = TRUE (rec_pc in memory) -> Section 14 skipped\n")
}
section_msg(14, "Principal Response Curves (PRC)", "DONE")

# 15. Session info ---------------------------------------------------
section_msg(15, "Session info", "START")
sessionInfo()
section_msg(15, "Session info", "DONE")

# ====================================================================
# REPORTING CHECKLIST (functional / CWM-trait twin of the species
# ordination script -- report the two side by side)
#   - RESPONSE: state that the response is the community-weighted mean
#     (CWM) of EltonTraits (diet proportions, foraging-stratum use,
#     body mass [log10], nocturnality, pelagic), Z-scored, on
#     standardized-Euclidean distance -- the same CWM footing as the
#     FD metrics in 1_birdData.Rmd. Note near-constant traits (e.g.
#     fish/pelagic for boreal birds) were dropped (Section 3 log).
#   - Part A (NMDS): stress + envfit R2/p for severity and time on the
#     functional axes; whether harvested trait syndromes occupy
#     distinct ordination space from uncut stands.
#   - Part B (RDA): adjusted R2 (share of FUNCTIONAL variation explained
#     by severity * time after removing effort) + term-wise anova. A
#     significant severity:time term = trait composition responds to
#     severity differently across successional age (functional analogue
#     of the GLMM interaction).
#   - Part C (PERMANOVA): (1) harvested-only severity * time and (2) the
#     control-vs-bins test on functional distances; ALWAYS report
#     betadisper alongside (a significant group effect with significant
#     dispersion = "trait composition differs in location AND/OR
#     dispersion").
#   - Part D (trait association): the ranked Kruskal-Wallis table names
#     which TRAITS (diet / stratum / body size) most separate the
#     severity classes -- the concrete functional-composition result,
#     the analogue of the species indicator table.
#   - Functional biplot (Section 9): severity-class 95% ellipses over
#     RDA site scores with the top TRAIT LOADINGS as labelled vectors;
#     the uncut group is a FITTED ellipse (severity 0 / max time) --
#     STATE this encoding. Overlapping ellipses = graded functional
#     turnover; separated ellipses = distinct trait syndromes. Cross-
#     check the arrow directions against Part D.
#   - Recovery trajectory (Section 10): mean functional distance of each
#     severity class to the uncut baseline over 5-yr windows (block-
#     bootstrap CIs). Decline toward the within-control band = functional
#     recovery; a persistent gap = a durably altered trait syndrome.
#     Contrast with the SPECIES trajectory: species may stay distinct
#     while function recovers (redundancy), or vice versa.
#   - Centroid trajectories (Section 11) + faceted grid (Section 12):
#     shared-axis functional PCoA; paths / panels head toward the uncut
#     star = functional recovery.
#   - Functional area / dispersion (Section 13): SEAc (2-axis) for the
#     picture, but ANCHOR "functional heterogeneity shrinks/grows with
#     recovery" on the betadisper (full standardized-trait space) panel.
#     The overlap panel (0-1) is the LOCATION/recovery read (rising =
#     class moving back inside the uncut functional envelope). Treat the
#     2-axis measures as pictures; cross-check Section 10 + PRC.
#   - PRC (Section 14): each class's functional deviation from the uncut
#     control through time with a TRAIT-weight axis. Report curve shapes
#     (which classes deviate, whether they trend back to 0 = recovery)
#     and the top trait weights. CAVEAT: controls distributed across
#     windows; permutation p is APPROXIMATE -- lead with the curves.
#   - EFFORT & GRAIN: CWM used relative abundance; RDA partialled out
#     survey effort; CWM grain = abundance summed per SS x survey_year,
#     identical to the species matrix and the FD metrics.
# ====================================================================
