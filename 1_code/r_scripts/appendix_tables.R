#' Appendix tables for the NBR / bird-diversity manuscript
#'
#' Generates the six supplementary appendix tables (S1-S6) that pre-empt
#' common reviewer concerns about the mixed-effects modelling workflow.
#'
#'   S1  Full candidate-model / AIC tables  (one per response)
#'   S2  Full top-model coefficient tables
#'   S3  Collinearity diagnostics (correlation matrix + VIF, pre/post removal)
#'   S4  Detectability / effort sensitivity (full vs. single-platform subset)
#'   S5  Functional-index computability
#'   S6  Residual spatial autocorrelation (Moran's I / spline correlogram)
#'
#' The script is deliberately modular: each appendix is built by its own
#' `build_S*()` function and can be run independently. Outputs are written to
#' `3_output/tables/appendix/` as both `.rData` and `.csv`.
#'
#' IMPORTANT / epistemic notes:
#'  - Semi-partial R2 (S2) is only well defined for a subset of GLMM families.
#'    `partR2` supports Gaussian/Poisson/binomial `merMod` objects but NOT
#'    Gamma. For the Gamma(log) responses the semi-partial R2 column is
#'    returned as NA with an explanatory note rather than a fabricated value.
#'  - The reduced model set (`*_dredge`) was fit with an `offset(log(
#'    sampling_intensity))`; the reported top models (`*_m2`) instead carry
#'    `scale(sampling_intensity)` as a fixed effect and drop the offset. S1
#'    therefore reflects the dredge specification and S2-S6 the reported `m2`
#'    specification. This mismatch is intentional in the upstream workflow and
#'    is documented here, not silently reconciled.
#'  - The model frame contains `lat` but no longitude, so S6 requires a
#'    coordinate lookup keyed by `SS`. Configure `cfg$coords_file` /
#'    `cfg$coords_cols`. If coordinates cannot be resolved the appendix is
#'    skipped with a message (no fabricated coordinates).
#'
#' Author: Brendan Casey
#' Created: 2026-07

# ---------------------------------------------------------------------------
# 0. Setup ------------------------------------------------------------------
# ---------------------------------------------------------------------------

# Resolve project root whether run from RStudio, source(), or Rscript.
if (requireNamespace("rprojroot", quietly = TRUE)) {
    root <- rprojroot::find_rstudio_root_file()
} else {
    root <- getwd()
}

`%>%` <- magrittr::`%>%` # avoid attaching all of dplyr just for the pipe

# Packages that are strictly required to build any table.
.need <- c("MuMIn", "dplyr")
# Packages used by individual appendices; missing ones only disable that table.
.optional <- c(
    "performance",
    "car",
    "broom.mixed",
    "partR2",
    "r2glmm",
    "DHARMa",
    "ncf",
    "lme4"
)

.have <- function(pkg) requireNamespace(pkg, quietly = TRUE)

.miss_required <- .need[!vapply(.need, .have, logical(1))]
if (length(.miss_required)) {
    stop(
        "Required packages not installed: ",
        paste(.miss_required, collapse = ", "),
        "\nInstall them, e.g. install.packages(c(",
        paste0('"', .miss_required, '"', collapse = ", "),
        "))"
    )
}
suppressPackageStartupMessages({
    library(MuMIn)
    library(dplyr)
    # Attach lme4 so that stored model calls referencing glmerControl() can be
    # re-evaluated by update() in S4 (and simulateResiduals() in S6).
    if (.have("lme4")) {
        library(lme4)
    }
})

# ---- Configuration --------------------------------------------------------
cfg <- list(
    # Model data frame (scaled predictors, one row per site-visit).
    data_file = file.path(
        root,
        "0_data/manual/for_models",
        "bd_cov_processed_scaled_filtered_2023-04-19.rData"
    ),
    data_obj = "bd_cov_processed_scaled_filtered",
    # Same filter used throughout the modelling notebook.
    n_count_max = 5,

    # Output location.
    out_dir = file.path(root, "3_output/tables/appendix"),

    # ΔAIC cut-off for the candidate-model tables (S1).
    delta_cut = 6,

    # Attempt semi-partial R2 in S2 (can be slow; only runs for supported
    # families). Set FALSE to skip and return NA with a note.
    compute_semipartial = TRUE,

    # Column in the data identifying the survey platform (for S4).
    platform_col = "surveyType",
    # Values (case-insensitive) that define the retained single-platform subset.
    platform_keep = "ptcnt",

    # S6 coordinate lookup. Set coords_file to an .rData/.csv keyed by `SS`
    # containing longitude & latitude, and name the columns in coords_cols.
    # Leave coords_file = NA to attempt to use x/y already present in the model
    # frame; if none are found S6 is skipped.
    coords_file = NA_character_,
    coords_obj = NA_character_,
    coords_key = "SS",
    coords_cols = c(x = "longitude", y = "latitude")
)

dir.create(cfg$out_dir, showWarnings = FALSE, recursive = TRUE)

# ---- Response registry ----------------------------------------------------
# Maps each response to its saved top model (`*_m2`) and reduced model set
# (`*_dredge`). Update the file names here if models are refit.
responses <- tibble::tribble(
    ~key       , ~label                         , ~family      , ~resp_col  ,
    "richness" , "Taxonomic richness"           , "poisson"    , "richness" ,
    "shan"     , "Shannon diversity"            , "Gamma(log)" , "shan"     ,
    "FRic"     , "Functional richness (FRic)"   , "Gamma(log)" , "FRic"     ,
    "FEve"     , "Functional evenness (FEve)"   , "Gamma(log)" , "FEve"     ,
    "FDiv"     , "Functional divergence (FDiv)" , "Gamma(log)" , "FDiv"     ,
    "FDis"     , "Functional dispersion (FDis)" , "Gamma(log)" , "FDis"
) %>%
    mutate(
        top_file = file.path(
            root,
            "3_output/models",
            c(
                "richness_m2_2023-04-25.rData",
                "shan_m2_2023-04-21.rData",
                "FRic_m2_2023-04-21.rData",
                "FEve_m2_2023-04-21.rData",
                "FDiv_m2_2023-04-21.rData",
                "FDis_m2_2023-04-21.rData"
            )
        ),
        top_obj = c(
            "richness_m2",
            "shan_m2",
            "FRic_m2",
            "FEve_m2",
            "FDiv_m2",
            "FDis_m2"
        ),
        dredge_file = file.path(
            root,
            "2_pipeline/store/models",
            c(
                "richness_dredge_2023-03-28.rData",
                "shan_dredge_2023-03-27.rData",
                "FRic_dredge_2023-03-27.rData",
                "FEve_dredge_2023-03-27.rData",
                "FDiv_dredge_2023-03-28.rData",
                "FDis_dredge_2023-03-28.rData"
            )
        ),
        dredge_obj = c(
            "richness_dredge",
            "shan_dredge",
            "FRic_dredge",
            "FEve_dredge",
            "FDiv_dredge",
            "FDis_dredge"
        )
    )

# Candidate (global-model) predictors, main effects, matching the notebook's
# global models. Used for the collinearity diagnostics (S3). The
# timelag x dNBR_perc interaction and the poly() terms are built from these.
candidate_predictors <- c(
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
    "lat"
)

# ---------------------------------------------------------------------------
# Helper functions ----------------------------------------------------------
# ---------------------------------------------------------------------------

#' Load a single named object from an .rData file into a fresh environment.
load_obj <- function(file, obj) {
    if (!file.exists(file)) {
        stop("File not found: ", file)
    }
    e <- new.env(parent = emptyenv())
    load(file, envir = e)
    if (!obj %in% ls(e)) {
        stop(
            "Object '",
            obj,
            "' not found in ",
            basename(file),
            ". Available: ",
            paste(ls(e), collapse = ", ")
        )
    }
    get(obj, envir = e)
}

#' Load the model data frame with the standard n_count filter applied.
load_model_data <- function() {
    d <- load_obj(cfg$data_file, cfg$data_obj)
    d[d$n_count <= cfg$n_count_max, , drop = FALSE]
}

#' Write a table to both .rData and .csv in the appendix output directory.
save_table <- function(x, stem) {
    assign(stem, x)
    save(list = stem, file = file.path(cfg$out_dir, paste0(stem, ".rData")))
    utils::write.csv(
        x,
        file = file.path(cfg$out_dir, paste0(stem, ".csv")),
        row.names = FALSE
    )
    invisible(x)
}

#' Identify the term (predictor-presence) columns of a MuMIn model.selection
#' data frame, i.e. everything that is not a fit statistic.
dredge_term_cols <- function(df) {
    stat_cols <- c(
        "df",
        "logLik",
        "loglik",
        "AIC",
        "AICc",
        "BIC",
        "delta",
        "weight",
        "r2.R2m",
        "r2.R2c",
        "R2m",
        "R2c"
    )
    setdiff(names(df), stat_cols)
}

# ---------------------------------------------------------------------------
# S1. Full candidate-model / AIC tables -------------------------------------
# ---------------------------------------------------------------------------
#' For each response, all models within ΔAIC < cfg$delta_cut of the best model,
#' with df, AIC, ΔAIC, Akaike weight and marginal/conditional R2. AIC and its
#' weights are recomputed from the stored logLik and df so the table is on an
#' AIC (not AICc) scale as requested; weights are normalised over the full
#' candidate set before the ΔAIC filter is applied.
build_S1_aic <- function(resp_row) {
    dr <- load_obj(resp_row$dredge_file, resp_row$dredge_obj)
    ms <- as.data.frame(dr)

    if (!all(c("df", "logLik") %in% names(ms))) {
        stop(
            "Dredge object for '",
            resp_row$key,
            "' lacks df/logLik columns needed to recompute AIC."
        )
    }

    ms$AIC <- -2 * ms$logLik + 2 * ms$df
    ms$dAIC <- ms$AIC - min(ms$AIC, na.rm = TRUE)
    ms$w_AIC <- exp(-0.5 * ms$dAIC) / sum(exp(-0.5 * ms$dAIC), na.rm = TRUE)

    term_cols <- dredge_term_cols(ms)
    # Human-readable list of included terms per model.
    ms$terms <- apply(ms[, term_cols, drop = FALSE], 1, function(r) {
        inc <- term_cols[!is.na(r)]
        if (!length(inc)) "(intercept only)" else paste(inc, collapse = " + ")
    })

    r2m <- if ("r2.R2m" %in% names(ms)) ms$r2.R2m else NA_real_
    r2c <- if ("r2.R2c" %in% names(ms)) ms$r2.R2c else NA_real_

    # NOTE: build the table from pre-extracted vectors. A tibble column named
    # `df` would otherwise shadow the data-frame `df` for later arguments in
    # the same tibble() call (tibble evaluates columns sequentially with data
    # masking), causing a spurious "$ operator is invalid" error.
    out <- tibble::tibble(
        response = resp_row$label,
        model = seq_len(nrow(ms)),
        terms = ms$terms,
        df = ms$df,
        AIC = round(ms$AIC, 2),
        dAIC = round(ms$dAIC, 2),
        weight = round(ms$w_AIC, 4),
        R2m = round(as.numeric(r2m), 3),
        R2c = round(as.numeric(r2c), 3)
    ) %>%
        arrange(dAIC) %>%
        filter(dAIC < cfg$delta_cut)

    out
}

# ---------------------------------------------------------------------------
# S2. Full top-model coefficient tables -------------------------------------
# ---------------------------------------------------------------------------
#' Every fixed effect of the reported top model with estimate, SE, 95% CI and
#' (where the family permits) semi-partial R2.
build_S2_coefs <- function(resp_row) {
    m <- load_obj(resp_row$top_file, resp_row$top_obj)

    # Fixed-effect estimates, SE and Wald 95% CI.
    if (.have("broom.mixed")) {
        tab <- broom.mixed::tidy(
            m,
            effects = "fixed",
            conf.int = TRUE,
            conf.method = "Wald"
        )
        coefs <- tibble::tibble(
            term = tab$term,
            estimate = tab$estimate,
            std_error = tab$std.error,
            conf_low = tab$conf.low,
            conf_high = tab$conf.high
        )
    } else {
        ss <- summary(m)$coefficients
        est <- ss[, "Estimate"]
        se <- ss[, "Std. Error"]
        coefs <- tibble::tibble(
            term = rownames(ss),
            estimate = est,
            std_error = se,
            conf_low = est - 1.96 * se,
            conf_high = est + 1.96 * se
        )
    }

    # Semi-partial R2 (family-dependent; NA + note otherwise).
    fam <- tryCatch(stats::family(m)$family, error = function(e) NA_character_)
    sp <- rep(NA_real_, nrow(coefs))
    note <- NA_character_

    if (isTRUE(cfg$compute_semipartial)) {
        supported <- !is.na(fam) &&
            grepl("poisson|binomial|gaussian", fam, ignore.case = TRUE)
        if (supported && .have("partR2")) {
            pr <- tryCatch(
                partR2::partR2(m, partvars = NULL, nboot = NULL),
                error = function(e) NULL
            )
            if (!is.null(pr) && !is.null(pr$R2)) {
                # Match partR2 term names back to coefficient names where possible.
                r2df <- pr$R2
                idx <- match(coefs$term, r2df[[1]])
                sp <- as.numeric(r2df$estimate[idx])
                note <- "semi-partial R2 via partR2 (point estimate, no bootstrap CI)"
            } else {
                note <- "partR2 failed for this model; semi-partial R2 not computed"
            }
        } else if (!supported) {
            note <- paste0(
                "semi-partial R2 undefined/unsupported for family '",
                fam,
                "'; reported as NA"
            )
        } else {
            note <- "partR2 not installed; semi-partial R2 not computed"
        }
    } else {
        note <- "semi-partial R2 disabled via cfg$compute_semipartial"
    }

    tibble::tibble(
        response = resp_row$label,
        term = coefs$term,
        estimate = round(coefs$estimate, 4),
        std_error = round(coefs$std_error, 4),
        conf_low = round(coefs$conf_low, 4),
        conf_high = round(coefs$conf_high, 4),
        semipartial_R2 = round(sp, 4),
        note = note
    )
}

# ---------------------------------------------------------------------------
# S3. Collinearity diagnostics ----------------------------------------------
# ---------------------------------------------------------------------------
#' Manual variance inflation factors from predictor-only regressions
#' (independent of the response). VIF_j = 1 / (1 - R2_j) where R2_j is from
#' regressing predictor j on all other predictors in the set.
vif_manual <- function(pred_df) {
    pred_df <- pred_df[stats::complete.cases(pred_df), , drop = FALSE]
    vapply_names <- names(pred_df)
    out <- vapply(
        vapply_names,
        function(v) {
            others <- setdiff(vapply_names, v)
            if (!length(others)) {
                return(NA_real_)
            }
            fml <- stats::as.formula(paste(
                v,
                "~",
                paste(others, collapse = " + ")
            ))
            r2 <- summary(stats::lm(fml, data = pred_df))$r.squared
            1 / (1 - r2)
        },
        numeric(1)
    )
    out
}

#' Full pairwise correlation matrix (long form) and VIFs for all candidate
#' predictors (pre-removal) and for the reduced set retained in each response's
#' top model (post-removal).
build_S3_collinearity <- function() {
    d <- load_model_data()

    preds <- intersect(candidate_predictors, names(d))
    pred_df <- as.data.frame(lapply(d[preds], function(x) as.numeric(x)))
    names(pred_df) <- preds

    # --- Correlation matrix (long form) ---
    cm <- stats::cor(pred_df, use = "pairwise.complete.obs")
    cor_long <- as.data.frame(as.table(cm), stringsAsFactors = FALSE)
    names(cor_long) <- c("var1", "var2", "correlation")
    cor_long$correlation <- round(cor_long$correlation, 3)

    # --- VIFs pre-removal (all candidate predictors) ---
    vif_pre_vals <- vif_manual(pred_df)
    vif_pre <- tibble::tibble(
        predictor = names(vif_pre_vals),
        VIF = round(as.numeric(vif_pre_vals), 3),
        stage = "pre-removal (all candidate predictors)",
        response = "candidate set"
    )

    # --- VIFs post-removal (predictors retained per top model) ---
    post_list <- lapply(seq_len(nrow(responses)), function(i) {
        rr <- responses[i, ]
        m <- load_obj(rr$top_file, rr$top_obj)
        retained <- intersect(preds, all.vars(stats::formula(m)))
        if (length(retained) < 2) {
            return(NULL)
        }
        v <- vif_manual(pred_df[retained])
        tibble::tibble(
            predictor = names(v),
            VIF = round(as.numeric(v), 3),
            stage = "post-removal (retained in top model)",
            response = rr$label
        )
    })
    vif_post <- dplyr::bind_rows(post_list)

    list(
        correlation = cor_long,
        vif = dplyr::bind_rows(vif_pre, vif_post)
    )
}

# ---------------------------------------------------------------------------
# S4. Detectability / effort sensitivity ------------------------------------
# ---------------------------------------------------------------------------
#' Refit each reported top model on a single-platform subset (default: point
#' counts only) and compare fixed-effect estimates against the full-data fit.
#' This tests whether retained predictors and their signs are robust to
#' observation method. NOTE: the data set has no fixed-radius / distance-band
#' column and QPAD offsets are not attached here, so the sensitivity is over
#' survey platform (`surveyType`) and effort (already encoded via
#' sampling_intensity), not detection radius.
build_S4_effort <- function() {
    d <- load_model_data()
    pcol <- cfg$platform_col
    if (!pcol %in% names(d)) {
        message("S4 skipped: platform column '", pcol, "' not in data.")
        return(NULL)
    }
    keep <- tolower(as.character(d[[pcol]])) %in% tolower(cfg$platform_keep)
    d_sub <- d[keep, , drop = FALSE]

    fixef_tbl <- function(m, subset_label) {
        ss <- summary(m)$coefficients
        tibble::tibble(
            term = rownames(ss),
            estimate = round(ss[, "Estimate"], 4),
            std_error = round(ss[, "Std. Error"], 4),
            subset = subset_label,
            n = stats::nobs(m)
        )
    }

    out <- lapply(seq_len(nrow(responses)), function(i) {
        rr <- responses[i, ]
        m_full <- load_obj(rr$top_file, rr$top_obj)

        # Restrict the platform subset to rows usable by this model: complete
        # cases over all model variables, plus a strictly positive response for
        # the Gamma(log) models. This mirrors the per-response filtering used
        # when the models were originally fit (na.action = na.fail otherwise
        # errors on any NA in the model frame).
        vars <- intersect(all.vars(stats::formula(m_full)), names(d_sub))
        ok <- stats::complete.cases(d_sub[, vars, drop = FALSE])
        fam <- tryCatch(
            stats::family(m_full)$family,
            error = function(e) NA_character_
        )
        if (!is.na(fam) && grepl("Gamma", fam) && rr$resp_col %in% names(d_sub)) {
            ok <- ok & (d_sub[[rr$resp_col]] > 0)
        }
        d_fit <- d_sub[ok, , drop = FALSE]

        # Refit the same formula/family on the cleaned platform subset.
        refit <- tryCatch(
            stats::update(m_full, data = d_fit),
            error = function(e) {
                message(
                    "S4: refit failed for '",
                    rr$key,
                    "': ",
                    conditionMessage(e)
                )
                NULL
            }
        )

        full_tbl <- fixef_tbl(m_full, "full data")
        if (is.null(refit)) {
            full_tbl$response <- rr$label
            return(full_tbl)
        }
        sub_tbl <- fixef_tbl(refit, paste0(cfg$platform_keep, " only"))

        comp <- dplyr::full_join(
            full_tbl %>%
                dplyr::select(
                    term,
                    est_full = estimate,
                    se_full = std_error,
                    n_full = n
                ),
            sub_tbl %>%
                dplyr::select(
                    term,
                    est_sub = estimate,
                    se_sub = std_error,
                    n_sub = n
                ),
            by = "term"
        )
        comp$sign_change <- with(comp, sign(est_full) != sign(est_sub))
        comp$response <- rr$label
        comp
    })

    dplyr::bind_rows(out) %>%
        dplyr::select(response, dplyr::everything())
}

# ---------------------------------------------------------------------------
# S5. Functional-index computability ----------------------------------------
# ---------------------------------------------------------------------------
#' For each response: N usable sites, the distribution of site species richness
#' (nbsp), and the number/percentage of sites where FRic/FEve/FDiv were NA
#' (unstable / not computable), plus how they were handled.
build_S5_computability <- function() {
    d <- load_model_data()

    # Per-index usable-site counts and NA counts.
    index_cols <- c("richness", "shan", "FRic", "FEve", "FDiv", "FDis")
    index_cols <- intersect(index_cols, names(d))
    per_index <- tibble::tibble(
        index = index_cols,
        n_total = nrow(d),
        n_usable = vapply(
            index_cols,
            function(c) sum(!is.na(d[[c]])),
            integer(1)
        ),
        n_NA = vapply(index_cols, function(c) sum(is.na(d[[c]])), integer(1))
    ) %>%
        mutate(
            pct_NA = round(100 * n_NA / n_total, 2),
            handling = dplyr::case_when(
                index %in% c("FRic", "FEve", "FDiv") ~
                    "NA when site richness too low for functional-space estimation; dropped via filter(!is.na(.)) before modelling",
                TRUE ~ "no NA; all sites retained"
            )
        )

    # Distribution of site richness (nbsp) used to build functional indices.
    nbsp <- d[["nbsp"]]
    richness_dist <- tibble::tibble(
        statistic = c(
            "n_sites",
            "min",
            "q25",
            "median",
            "mean",
            "q75",
            "max",
            "n_singleton_sites (sing.sp)"
        ),
        value = c(
            length(nbsp),
            suppressWarnings(min(nbsp, na.rm = TRUE)),
            as.numeric(stats::quantile(nbsp, 0.25, na.rm = TRUE)),
            stats::median(nbsp, na.rm = TRUE),
            round(mean(nbsp, na.rm = TRUE), 2),
            as.numeric(stats::quantile(nbsp, 0.75, na.rm = TRUE)),
            suppressWarnings(max(nbsp, na.rm = TRUE)),
            if ("sing.sp" %in% names(d)) {
                sum(d$sing.sp > 0, na.rm = TRUE)
            } else {
                NA
            }
        )
    )

    # FRic reduced-space quality (qual.FRic) summary, if present.
    qual <- if ("qual.FRic" %in% names(d)) {
        q <- d$qual.FRic
        tibble::tibble(
            statistic = c("qual.FRic_min", "qual.FRic_mean", "qual.FRic_max"),
            value = round(
                c(
                    min(q, na.rm = TRUE),
                    mean(q, na.rm = TRUE),
                    max(q, na.rm = TRUE)
                ),
                3
            )
        )
    } else {
        NULL
    }

    list(
        per_index = per_index,
        richness_distribution = richness_dist,
        fric_quality = qual
    )
}

# ---------------------------------------------------------------------------
# S6. Residual spatial autocorrelation --------------------------------------
# ---------------------------------------------------------------------------
#' Moran's I (via DHARMa) and a spline correlogram (via ncf) on the residuals
#' of each reported top model. Requires 2D coordinates; because the model frame
#' has latitude only, coordinates are resolved from cfg$coords_file keyed by SS,
#' or from x/y columns already present. If neither is available the appendix is
#' skipped (no fabricated coordinates).
resolve_coords <- function(d) {
    # 1. Already-present x/y style columns.
    xy_candidates <- list(
        c("x", "y"),
        c("longitude", "latitude"),
        c("lon", "lat"),
        c("easting", "northing")
    )
    for (pair in xy_candidates) {
        if (all(pair %in% names(d))) {
            return(data.frame(x = d[[pair[1]]], y = d[[pair[2]]]))
        }
    }
    # 2. External lookup keyed by SS.
    if (!is.na(cfg$coords_file) && file.exists(cfg$coords_file)) {
        if (grepl("\\.csv$", cfg$coords_file, ignore.case = TRUE)) {
            lut <- utils::read.csv(cfg$coords_file, stringsAsFactors = FALSE)
        } else {
            lut <- load_obj(cfg$coords_file, cfg$coords_obj)
        }
        key <- cfg$coords_key
        if (all(c(key, cfg$coords_cols) %in% names(lut))) {
            m <- match(d[[key]], lut[[key]])
            return(data.frame(
                x = lut[[cfg$coords_cols["x"]]][m],
                y = lut[[cfg$coords_cols["y"]]][m]
            ))
        }
    }
    NULL
}

build_S6_spatial <- function() {
    if (!.have("DHARMa")) {
        message("S6 skipped: package 'DHARMa' not installed.")
        return(NULL)
    }
    d <- load_model_data()

    out <- lapply(seq_len(nrow(responses)), function(i) {
        rr <- responses[i, ]
        m <- load_obj(rr$top_file, rr$top_obj)

        # Rows actually used by the model (drops NA responses).
        used <- rownames(stats::model.frame(m))
        d_used <- d[rownames(d) %in% used, , drop = FALSE]
        coords <- resolve_coords(d_used)
        if (is.null(coords) || anyNA(coords)) {
            message(
                "S6: coordinates unavailable for '",
                rr$key,
                "'; configure cfg$coords_file. Skipping this response."
            )
            return(tibble::tibble(
                response = rr$label,
                morans_I = NA_real_,
                p_value = NA_real_,
                note = "coordinates unavailable"
            ))
        }

        sim <- DHARMa::simulateResiduals(m, plot = FALSE)
        # Aggregate residuals to unique coordinates to satisfy DHARMa's
        # distance-based test (duplicate locations are not allowed).
        grp <- DHARMa::recalculateResiduals(
            sim,
            group = interaction(coords$x, coords$y, drop = TRUE)
        )
        ux <- tapply(
            coords$x,
            interaction(coords$x, coords$y, drop = TRUE),
            mean
        )
        uy <- tapply(
            coords$y,
            interaction(coords$x, coords$y, drop = TRUE),
            mean
        )
        mt <- DHARMa::testSpatialAutocorrelation(
            grp,
            x = as.numeric(ux),
            y = as.numeric(uy),
            plot = FALSE
        )

        # Optional spline correlogram (saved as a figure) if ncf is available.
        if (.have("ncf")) {
            cg <- tryCatch(
                ncf::spline.correlog(
                    x = as.numeric(ux),
                    y = as.numeric(uy),
                    z = as.numeric(grp$scaledResiduals),
                    resamp = 100,
                    quiet = TRUE
                ),
                error = function(e) NULL
            )
            if (!is.null(cg)) {
                grDevices::png(
                    file.path(
                        cfg$out_dir,
                        paste0("S6_correlogram_", rr$key, ".png")
                    ),
                    width = 700,
                    height = 500
                )
                plot(cg, main = paste("Spline correlogram -", rr$label))
                grDevices::dev.off()
            }
        }

        tibble::tibble(
            response = rr$label,
            morans_I = round(as.numeric(mt$statistic["observed"]), 4),
            p_value = round(as.numeric(mt$p.value), 4),
            note = "Moran's I on DHARMa residuals aggregated to unique sites"
        )
    })

    dplyr::bind_rows(out)
}

# ---------------------------------------------------------------------------
# Run all -------------------------------------------------------------------
# ---------------------------------------------------------------------------
run_all_appendices <- function() {
    message("Building S1 (candidate-model AIC tables) ...")
    s1 <- dplyr::bind_rows(lapply(seq_len(nrow(responses)), function(i) {
        build_S1_aic(responses[i, ])
    }))
    save_table(s1, "S1_candidate_models_AIC")

    message("Building S2 (top-model coefficients) ...")
    s2 <- dplyr::bind_rows(lapply(seq_len(nrow(responses)), function(i) {
        build_S2_coefs(responses[i, ])
    }))
    save_table(s2, "S2_top_model_coefficients")

    message("Building S3 (collinearity diagnostics) ...")
    s3 <- build_S3_collinearity()
    save_table(s3$correlation, "S3_correlation_matrix")
    save_table(s3$vif, "S3_vif_pre_post")

    message("Building S4 (effort / platform sensitivity) ...")
    s4 <- build_S4_effort()
    if (!is.null(s4)) {
        save_table(s4, "S4_effort_sensitivity")
    }

    message("Building S5 (functional-index computability) ...")
    s5 <- build_S5_computability()
    save_table(s5$per_index, "S5_index_computability")
    save_table(s5$richness_distribution, "S5_site_richness_distribution")
    if (!is.null(s5$fric_quality)) {
        save_table(s5$fric_quality, "S5_fric_quality")
    }

    message("Building S6 (residual spatial autocorrelation) ...")
    s6 <- build_S6_spatial()
    if (!is.null(s6)) {
        save_table(s6, "S6_spatial_autocorrelation")
    }

    message("Appendix tables written to: ", cfg$out_dir)
    invisible(list(S1 = s1, S2 = s2, S3 = s3, S4 = s4, S5 = s5, S6 = s6))
}

# Build all tables when the script is sourced or run. To load the build_*
# functions WITHOUT running everything, set options(appendix.autorun = FALSE)
# before sourcing.
if (isTRUE(getOption("appendix.autorun", TRUE))) {
    appendix_tables <- run_all_appendices()
}
