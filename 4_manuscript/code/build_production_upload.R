# ---
# title: Build the CJFR production (First Look) upload folder
# author: Brendan Casey
# created: 2026-12-16
# inputs:
#   - index.rmd + manuscript.md (main text, via bookdown)
#   - supplementary.Rmd (Tables S1-S5, Figs. S1-S2)
#   - title_page.tex (named title page)
#   - 3_output/maps/study_area_map_2026-10-02.png (Figure 1)
#   - 3_output/figures/NBR_workflow_2_final_cropped.pdf (Figure 2)
#   - 3_output/cjfm_revisions/v2/figures/manuscript_m3f/
#       recovery_curves_{taxonomic,functional}_H2_LC_VS_SP_m3f_
#       2026-10-24_outlined.pdf (Figures 3-4)
# outputs:
#   - cjfm_submission/v3_production_upload/ (for upload)
#       harvestSeverity_manuscript_anonymized.tex / .pdf (reviewer
#       copy, LaTeX source with flat figure paths, compiled there)
#       harvestSeverity_title_page.tex / .pdf (named title page)
#       Figure1.pdf ... Figure4.pdf
#       cjfr-2026-0265suppla.pdf
#       footnotehyper.sty, orcidlink.sty, xurl.sty (packages the
#       journal system lacks)
#   - cjfm_submission/v3_publication_version/
#       harvestSeverity_manuscript.tex / .pdf (named version, not
#       for review)
# notes:
#   Run from 4_manuscript/ with R 4.5.0:
#     Rscript code/build_production_upload.R
#   The .tex is compiled inside the upload folder, so a clean
#   compile shows that it needs nothing outside the folder.
#   Figure 1 is the 300 dpi PNG wrapped pixel-for-pixel in a PDF
#   (colour imagery: 300 dpi meets CJFR's halftone rule). Figures
#   3-4 are vector PDFs with text converted to outlines by
#   Ghostscript (ps2write then pdfwrite). The ggsave PDFs used
#   non-embedded Helvetica and Symbol, so the Delta in the legend
#   was lost on systems without those fonts. The _outlined files
#   were made once with TinyTeX's bundled Ghostscript (tlgs); see
#   cjfm_submission/v3_editorial_task_list.md.
#   Figure 2 is a vector PDF of 3_output/figures/
#   NBR_workflow_2.pptx with CMU Serif embedded, cropped to the
#   diagram (supplied by the author, 2026-12-17).
# ---

# 1. Setup ----

## 1.1 Load packages ----
library(bookdown) # renders the main manuscript (version: 0.47)
library(rmarkdown) # renders the supplementary file (version: 2.32)
library(png) # reads the Figure 1 PNG (version: 0.1.8)

## 1.2 Paths ----
stopifnot(
  file.exists("index.rmd"), file.exists("supplementary.Rmd"),
  file.exists("title_page.tex")
)
upload_dir <- file.path("cjfm_submission", "v3_production_upload")
dir.create(upload_dir, showWarnings = FALSE, recursive = TRUE)
fig_dir <- "../3_output/cjfm_revisions/v2/figures/manuscript_m3f"
stem <- "harvestSeverity_manuscript"

# Source of each figure as it appears in the bookdown .tex
# (no extension), and its flat name in the upload folder.
figures <- data.frame(
  tex_path = c(
    "../3_output/maps/study_area_map_2026-10-02",
    "../3_output/figures/NBR_workflow_2_final_cropped",
    file.path(fig_dir, paste0(
      "recovery_curves_taxonomic_H2_LC_VS_SP_m3f_2026-10-24",
      "_outlined"
    )),
    file.path(fig_dir, paste0(
      "recovery_curves_functional_H2_LC_VS_SP_m3f_2026-10-24",
      "_outlined"
    ))
  ),
  upload = paste0("Figure", 1:4, ".pdf")
)

# 2. Render ----
# Main text, then the supplementary file. Both are rendered in
# 4_manuscript/ so their relative figure paths resolve.

## 2.1 Main manuscript ----
bookdown::render_book(input = "index.rmd")
main_tex <- file.path("manuscript", paste0(stem, ".tex"))
stopifnot(file.exists(main_tex))

## 2.2 Supplementary file ----
rmarkdown::render("supplementary.Rmd",
  output_file = "cjfr-2026-0265suppla.pdf"
)
stopifnot(file.rename(
  "cjfr-2026-0265suppla.pdf",
  file.path(upload_dir, "cjfr-2026-0265suppla.pdf")
))

# 3. Figures ----

## 3.1 Figure 1: PNG wrapped in a PDF at its native 300 dpi ----
img <- png::readPNG(paste0(figures$tex_path[1], ".png"))
pdf(file.path(upload_dir, figures$upload[1]),
  width = dim(img)[2] / 300, height = dim(img)[1] / 300
)
par(mar = c(0, 0, 0, 0))
plot.new()
plot.window(c(0, 1), c(0, 1), xaxs = "i", yaxs = "i")
rasterImage(img, 0, 0, 1, 1, interpolate = FALSE)
invisible(dev.off())

## 3.2 Figures 2-4: copy the PDFs ----
for (i in 2:4) {
  stopifnot(file.copy(
    paste0(figures$tex_path[i], ".pdf"),
    file.path(upload_dir, figures$upload[i]),
    overwrite = TRUE
  ))
}

# 4. LaTeX source with flat figure paths ----
# Rewrite each \includegraphics target to its upload name, then
# check that no path outside the folder remains.
tex <- readLines(main_tex, encoding = "UTF-8", warn = FALSE)
for (i in seq_len(nrow(figures))) {
  tex <- gsub(paste0("{", figures$tex_path[i], "}"),
    paste0("{", figures$upload[i], "}"), tex,
    fixed = TRUE, useBytes = TRUE
  )
}
if (any(grepl("../", tex, fixed = TRUE, useBytes = TRUE))) {
  stop("Relative paths remain in the .tex")
}
# kableExtra loads xltabular, but no table uses it, and the journal
# system's TeX install lacks it and its ltablex dependency. Drop it.
if (any(grepl("\\begin{xltabular}", tex, fixed = TRUE))) {
  stop("xltabular is used; it can't be dropped")
}
tex <- tex[tex != "\\usepackage{xltabular}"]

## 4.1 Anonymized copy for double-anonymous review ----
# CJFR reviews double-anonymously (submissions after 2026-12-01).
# The reviewer copy drops the authors, ORCIDs, affiliations, email
# and PDF author metadata, and withholds the Dryad DOI and dataset
# reference, which name the authors. These move to the title page.
# Citations of earlier work in the third person stay.
anon <- sub("pdfauthor=\\{[^}]*\\}", "pdfauthor={}", tex)
i_author <- grep("^\\\\author\\{", anon)
i_date <- grep("^\\\\date\\{", anon)
stopifnot(
  length(i_author) == 1, length(i_date) == 1,
  i_date > i_author
)
anon <- c(
  anon[seq_len(i_author - 1)], "\\author{}", "\\date{}",
  anon[(i_date + 1):length(anon)]
)
dryad_cite <- paste0(
  "in Dryad at \\url{https://doi.org/10.5061/dryad.x0k6djj1v} ",
  "(\\citeproc{ref-caseyDryad2026}{Casey and Bayne, 2026})"
)
stopifnot(sum(grepl(dryad_cite, anon, fixed = TRUE)) == 1)
anon <- sub(dryad_cite,
  "in Dryad (DOI withheld for double-anonymous review)",
  anon,
  fixed = TRUE
)
# The funding and thanks paragraph names the project, grant and
# partners, so it is withheld; the AI-use paragraph stays.
i_ack <- grep("^This research was conducted as part of the", anon)
stopifnot(length(i_ack) == 1, anon[i_ack + 1] == "")
anon[i_ack] <- paste(
  "Acknowledgements of funding and contributors are withheld",
  "for double-anonymous review."
)
i_bib <- grep("{ref-caseyDryad2026}", anon, fixed = TRUE)
stopifnot(length(i_bib) == 1, anon[i_bib + 2] == "")
anon <- anon[-(i_bib + 0:2)]
leaks <- c(
  "x0k6djj1v", "ualberta", "Brendan Casey", "Erin Bayne",
  "0000-0003-4524-2364", "0000-0002-0679-4521", "caseyDryad2026",
  "ALLRP", "bera-project", "Jennifer Hird"
)
found <- leaks[vapply(leaks, function(x) {
  any(grepl(x, anon, fixed = TRUE))
}, logical(1))]
if (length(found)) stop("Identifying text left: ", toString(found))

## 4.2 Write the .tex files ----
# The full (publication) version, the anonymized reviewer copy, and
# the title page (from title_page.tex).
anon_stem <- paste0(stem, "_anonymized")
title_stem <- "harvestSeverity_title_page"
writeLines(tex, file.path(upload_dir, paste0(stem, ".tex")),
  useBytes = TRUE
)
writeLines(anon, file.path(upload_dir, paste0(anon_stem, ".tex")),
  useBytes = TRUE
)
stopifnot(file.copy("title_page.tex",
  file.path(upload_dir, paste0(title_stem, ".tex")),
  overwrite = TRUE
))

## 4.3 Bundle packages the journal system lacks ----
# ScholarOne reported footnotehyper, orcidlink and xurl as missing
# resources (2026-12-17). Each is one .sty file whose dependencies
# (hyperref, tikz, url) are standard, so copies from TinyTeX are
# uploaded beside the .tex.
for (sty in c("footnotehyper.sty", "orcidlink.sty", "xurl.sty")) {
  sty_path <- system2("kpsewhich", sty, stdout = TRUE)
  stopifnot(length(sty_path) == 1, file.exists(sty_path))
  stopifnot(file.copy(sty_path, file.path(upload_dir, sty),
    overwrite = TRUE
  ))
}

# 5. Compile in the upload folder ----
# Three passes settle cross-references. pdflatex writes a PDF even
# after errors, so each log is checked for lines starting with "!".
compile_tex <- function(tex_stem, passes = 3) {
  for (i in seq_len(passes)) {
    system2("pdflatex",
      c("-interaction=nonstopmode", paste0(tex_stem, ".tex")),
      stdout = FALSE
    )
  }
  log_txt <- readLines(paste0(tex_stem, ".log"), warn = FALSE)
  n_err <- sum(grepl("^!", log_txt))
  unlink(paste0(tex_stem, c(".aux", ".log", ".out")))
  if (n_err > 0) stop(n_err, " LaTeX errors in ", tex_stem)
  invisible(TRUE)
}
old_wd <- setwd(upload_dir)
compile_tex(stem)
compile_tex(anon_stem)
compile_tex(title_stem, passes = 2)
setwd(old_wd)

# 6. Keep the publication version out of the upload folder ----
# Reviewers must not receive the named manuscript, so it moves to
# its own folder. Its .tex uses the flat figure names, so it
# compiles only beside the upload folder's figures.
pub_dir <- file.path("cjfm_submission", "v3_publication_version")
dir.create(pub_dir, showWarnings = FALSE)
for (ext in c(".tex", ".pdf")) {
  stopifnot(file.copy(file.path(upload_dir, paste0(stem, ext)),
    pub_dir,
    overwrite = TRUE
  ))
  unlink(file.path(upload_dir, paste0(stem, ext)))
}
message("Upload folder ready: ", upload_dir)
print(list.files(upload_dir))
message("Publication version: ", pub_dir)

# End of script ----
