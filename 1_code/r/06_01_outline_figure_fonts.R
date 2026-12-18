# ---
# title: Convert recovery-curve figure text to vector outlines
# author: Brendan Casey
# created: 2026-12-18
# inputs:
#   - 3_output/v2/figures/manuscript_m3f/
#     recovery_curves_{taxonomic,functional}_H2_LC_VS_SP_m3f_
#     2026-10-24.pdf (Figures 3 and 4)
#     recovery_curves_all_H3_LC_VS_SP_m3f_2026-10-24.pdf (Fig. S1)
#     recovery_curves_all_total_H2_LC_SP_m3f_2026-10-24.pdf
#     (Fig. S2)
#   - Ghostscript (TinyTeX's bundled copy, run through `rungs`, or
#     a system gswin64c / gs)
# outputs:
#   - the same files with the suffix _outlined.pdf, read by
#     4_writing/manuscript/manuscript.md and supplementary.Rmd
# notes:
#   The ggsave() PDFs of the 2026-10-24 run reference Helvetica and
#   Symbol without embedding them, so the Delta in the legend is
#   lost on systems that lack those fonts. Ghostscript rewrites each
#   PDF with its text drawn as vector paths: ps2write with
#   -dNoOutputFonts, then pdfwrite. The figure content is unchanged.
#   - This step was done by hand for the accepted manuscript; this
#     script reproduces it. Its output was checked against the
#     submitted _outlined files by rendering both (see README).
#   - Run from the project root after 04_01 and before rendering
#     the manuscript.
# ---

# 1. Setup ----

## 1.1 Paths ----
fig_dir <- file.path("3_output", "v2", "figures", "manuscript_m3f")
fig_stems <- c(
  "recovery_curves_taxonomic_H2_LC_VS_SP_m3f_2026-10-24",
  "recovery_curves_functional_H2_LC_VS_SP_m3f_2026-10-24",
  "recovery_curves_all_H3_LC_VS_SP_m3f_2026-10-24",
  "recovery_curves_all_total_H2_LC_SP_m3f_2026-10-24"
)
in_files <- file.path(fig_dir, paste0(fig_stems, ".pdf"))
out_files <- file.path(fig_dir, paste0(fig_stems, "_outlined.pdf"))
stopifnot(all(file.exists(in_files)))

## 1.2 Find Ghostscript ----
# TinyTeX ships Ghostscript behind `rungs` on Windows; elsewhere
# use the system gs.
gs_cmd <- Sys.which(c("rungs", "gswin64c", "gs"))
gs_cmd <- gs_cmd[nzchar(gs_cmd)]
if (!length(gs_cmd)) {
  stop("Ghostscript not found: install it or TinyTeX.")
}
gs_cmd <- unname(gs_cmd[1])

#' Run Ghostscript and stop on failure
#'
#' @param args character. Ghostscript arguments.
#' @return invisible NULL.
#'
#' @example
#' run_gs(c("-o", "out.pdf", "-sDEVICE=pdfwrite", "in.pdf"))
run_gs <- function(args) {
  status <- system2(gs_cmd, c(
    "-q", "-dSAFER", "-dNOPAUSE", "-dBATCH",
    args
  ))
  if (status != 0) {
    stop("Ghostscript failed: ", paste(args, collapse = " "))
  }
  invisible(NULL)
}

# 2. Outline text ----
# PostScript with glyphs as paths, then back to PDF.
for (i in seq_along(in_files)) {
  ps_file <- tempfile(fileext = ".ps")
  run_gs(c(
    "-dNoOutputFonts", "-sDEVICE=ps2write",
    paste0("-sOutputFile=", ps_file), shQuote(in_files[i])
  ))
  run_gs(c(
    "-sDEVICE=pdfwrite",
    paste0("-sOutputFile=", shQuote(out_files[i])),
    ps_file
  ))
  unlink(ps_file)
  cat("Wrote", out_files[i], "\n")
}

# End of script ----
