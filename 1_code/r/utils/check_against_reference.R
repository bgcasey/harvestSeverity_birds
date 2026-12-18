#' Compare a rebuilt data object with its file of record
#'
#' The data-preparation scripts (01_01 to 02_02) rebuild the inputs
#' of the accepted manuscript. Before saving, each compares its
#' result with the frozen copy in 0_data/reference/, so a rerun
#' with different software or raw data cannot silently change the
#' model data. Factor levels may be compared as sets, because their
#' order follows the system collation (see 01_01 Section 1.2).
#' With `tolerance`, a rebuild that differs only by floating-point
#' noise, the internal row order of dplyr's grouping attribute, or
#' the WKT text of an equal sf CRS (PROJ versions write it
#' differently), counts as "equivalent". The caller then keeps the
#' file of record, so downstream inputs stay bit-identical.
#'
#' @param new object. The rebuilt object.
#' @param reference_file character. Path to the .rData file of
#'   record.
#' @param object character. Name of the object in reference_file;
#'   defaults to the name of `new` in the caller.
#' @param ignore_level_order logical. Compare factor levels as sets.
#' @param tolerance numeric or NULL. If given, objects that are not
#'   identical are compared with all.equal() at this tolerance,
#'   after dropping dplyr grouping (grouping variables must match).
#' @param accept_mismatch logical. If FALSE (default), stop on any
#'   difference; if TRUE, warn and return "different".
#' @return character, invisibly: "identical", "equivalent" (within
#'   `tolerance`), "unchecked" (no reference file) or "different"
#'   (only when accept_mismatch is TRUE).
#'
#' @example
#' # check_against_reference(ss_xy_harvest_df,
#' #   "0_data/reference/harvest/ss_xy_harvest_df_2023-03-16.rData")
check_against_reference <- function(new, reference_file,
                                    object = deparse(substitute(new)),
                                    ignore_level_order = FALSE,
                                    tolerance = NULL,
                                    accept_mismatch = FALSE) {
  if (!file.exists(reference_file)) {
    message("No reference file (", reference_file, "); not checked.")
    return(invisible("unchecked"))
  }
  ref_env <- new.env()
  load(reference_file, envir = ref_env)
  old <- ref_env[[object]]
  stopifnot(!is.null(old))

  # Factors become character so level order is not compared; level
  # sets are checked separately.
  unfactor <- function(d) {
    if (!is.list(d)) {
      return(d)
    }
    keep <- attributes(d)
    d <- lapply(d, function(v) {
      if (is.factor(v)) as.character(v) else v
    })
    attributes(d) <- keep
    d
  }
  same <- if (ignore_level_order) {
    level_sets_match <- all(vapply(names(old), function(v) {
      !is.factor(old[[v]]) ||
        setequal(levels(old[[v]]), levels(new[[v]]))
    }, logical(1)))
    level_sets_match && identical(unfactor(old), unfactor(new))
  } else {
    identical(old, new)
  }

  if (same) {
    cat("Check:", object, "matches", basename(reference_file), "\n")
    return(invisible("identical"))
  }

  # Drop dplyr grouping: its row order follows the dplyr version's
  # sort rules, not the data.
  ungroup_plain <- function(d) {
    attr(d, "groups") <- NULL
    class(d) <- setdiff(class(d), "grouped_df")
    d
  }
  if (!is.null(tolerance)) {
    same_groups <- identical(
      names(attr(old, "groups")), names(attr(new, "groups"))
    )
    # Compare sf CRSs as CRSs, then give both the same WKT text.
    if (inherits(old, "sf") && inherits(new, "sf")) {
      same_groups <- same_groups && sf::st_crs(old) == sf::st_crs(new)
      geom_col <- attr(old, "sf_column")
      attr(new[[geom_col]], "crs") <- attr(old[[geom_col]], "crs")
    }
    near <- isTRUE(all.equal(
      ungroup_plain(old), ungroup_plain(new),
      tolerance = tolerance
    ))
    if (same_groups && near) {
      cat(
        "Check:", object, "matches", basename(reference_file),
        "within tolerance", tolerance, "\n"
      )
      return(invisible("equivalent"))
    }
  }
  diffs <- all.equal(old, new)
  msg <- paste0(
    object, " differs from ", basename(reference_file), ":\n  ",
    paste(utils::head(as.character(diffs), 10), collapse = "\n  ")
  )
  if (!accept_mismatch) {
    stop(msg, "\nNothing was saved; the file of record is unchanged.",
      " Set accept_reference_mismatch <- TRUE to save anyway.",
      call. = FALSE
    )
  }
  warning(msg, call. = FALSE)
  invisible("different")
}
