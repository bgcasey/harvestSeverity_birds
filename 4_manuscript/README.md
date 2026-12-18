# Manuscript

Bookdown project for the manuscript *"Predicting avian response to forest
harvesting using the Normalized Burn Ratio"*.

## Objective

This project assembles and renders the manuscript, which evaluates the impact of
variable retention forestry on the taxonomic and functional diversity of boreal
birds. It uses remote sensing, point count and acoustic data, and mixed-effects
models to assess Normalized Burn Ratio (NBR) time-series metrics as a continuous
alternative to categorical harvest-intensity classes for predicting post-harvest
bird communities and their recovery over time.

## Structure

- `index.rmd` — front matter only (title, abstract, YAML/LaTeX config). **Not the
  full document.**
- `manuscript.md` — the manuscript body (Introduction, Methods, etc.).
- `supplementary.Rmd` — standalone supplementary file (Tables S1–S5,
  Figs. S1–S2), rendered separately as `cjfr-2026-0265suppla.pdf`. The
  main text cites these items as fixed text ("Table S1"), not `\@ref()`.
- `library.bib` — only the references the manuscript cites (78). It
  was trimmed from the full Zotero export, which is in git history. A
  new Zotero export would bring back the full library. A new citation
  needs its entry added here by hand.
- `code/build_production_upload.R` — builds the CJFR production upload
  folder (see below).
- `code/figures_tables.R` — code chunks for tables/figures, pulled in via
  `knitr::read_chunk()`.
- `_bookdown.yml` / `_output.yml` — build configuration.
- `preamble.tex` — LaTeX preamble.
- `manuscript/` — rendered output (`harvestSeverity_manuscript.pdf` / `.tex`).

## How to render

The full document only assembles when bookdown merges `index.rmd` +
`manuscript.md`. **Do not** knit `index.rmd` on its own — that produces
an abstract-only file.

From this directory (`4_manuscript`), run from the shell:

```bash
Rscript -e 'bookdown::render_book(input = "index.rmd")'
```

Or, from an R console with the working directory set to `4_manuscript`:

```r
setwd("4_manuscript")  # if not already in this folder
bookdown::render_book(input = "index.rmd")
```

If `rmarkdown` reports that Pandoc was not found, start R in `4_manuscript` (or
set the working directory there before startup). The local `.Rprofile` sets
`RSTUDIO_PANDOC` automatically for standard Windows RStudio installs.

Output is written to `manuscript/harvestSeverity_manuscript.pdf`.

## Requirements

- R packages: `bookdown`, `knitr`, `kableExtra`, `tinytex`, `dplyr`, `readxl`.
- A LaTeX distribution (`tinytex::install_tinytex()` if not already installed).
- `pandoc` (bundled with RStudio, or install separately). For non-RStudio R
  sessions on Windows, this folder's `.Rprofile` points `rmarkdown` at the
  bundled RStudio Pandoc when available.

## Production upload folder (CJFR First Look)

From `4_manuscript/`, with R 4.5.0:

```bash
Rscript code/build_production_upload.R
```

This renders the main text and the supplementary file. It writes
`cjfm_submission/v3_production_upload/` with the LaTeX source (flat
figure paths), `Figure1.pdf` … `Figure4.pdf`, and
`cjfr-2026-0265suppla.pdf`. It then compiles the `.tex` inside that
folder and stops if there are LaTeX errors. A clean compile shows the
folder needs nothing outside itself.

- Figure 1 is the 300 dpi map PNG wrapped pixel-for-pixel in a PDF.
- Figures 3–4 and S1–S2 use the `*_outlined.pdf` versions of the
  recovery curves. Their text was converted to vector outlines with
  Ghostscript, because the original ggsave PDFs left Helvetica and
  Symbol unembedded and the Δ in the legend was lost. The pipeline now
  saves PDFs with `cairo_pdf`, which embeds fonts.
- What was changed for each editorial request is recorded in
  `cjfm_submission/v3_editorial_task_list.md`.

## Tracked-changes PDF (CJFR revision)

Submitted and revised versions are kept by hand in `cjfm_submission/`:

- `harvestSeverity_manuscript_v1_clean.tex` / `.pdf` — as submitted.
  **Do not overwrite**; this is the baseline for the diff.
- `harvestSeverity_manuscript_v{n}_clean.tex` / `.pdf` — each revision.
  After rendering, move it here with the snippet below.
- `harvestSeverity_manuscript_v{n}_track_changes.tex` / `.pdf` — marked
  up against v1 (deletions in red strikeout, additions in blue
  underline).

To move a freshly rendered manuscript into `cjfm_submission/` as the next
version (highest existing `_v{n}_clean` + 1), run in R from
`4_manuscript`:

```r
# Find the highest existing version number in cjfm_submission/
sub_dir <- "cjfm_submission"
stem <- "harvestSeverity_manuscript"
clean_rx <- paste0("^", stem, "_v(\\d+)_clean\\.tex$")
existing <- list.files(sub_dir, pattern = clean_rx)
vers <- as.integer(sub(clean_rx, "\\1", existing))
next_v <- if (length(vers) == 0) 1 else max(vers) + 1

# Move the rendered .tex and .pdf, refusing to overwrite anything
for (ext in c("tex", "pdf")) {
  from <- file.path("manuscript", paste0(stem, ".", ext))
  to <- file.path(
    sub_dir, paste0(stem, "_v", next_v, "_clean.", ext)
  )
  stopifnot(file.exists(from), !file.exists(to))
  file.rename(from, to)
  message("Moved ", from, " -> ", to)
}
```

Each run creates a new version. Run it only when a render is final, not
after every intermediate render.

Requires `latexdiff` (`tlmgr install latexdiff`). Run in R with the
working directory set to `4_manuscript` so figure paths in the `.tex`
resolve. The snippet diffs the submitted `_v1` against the latest
version:

```r
# Compare the submitted v1 against the latest version
sub_dir <- "cjfm_submission"
stem <- "harvestSeverity_manuscript"
clean_rx <- paste0("^", stem, "_v(\\d+)_clean\\.tex$")
existing <- list.files(sub_dir, pattern = clean_rx)
vers <- as.integer(sub(clean_rx, "\\1", existing))
v_old <- 1
v_new <- max(vers)
stopifnot(v_new > v_old)
old_tex <- file.path(sub_dir, paste0(stem, "_v", v_old, "_clean.tex"))
new_tex <- file.path(sub_dir, paste0(stem, "_v", v_new, "_clean.tex"))
diff_tex <- file.path(
  sub_dir, paste0(stem, "_v", v_new, "_track_changes.tex")
)

# The appendix tables were rebuilt, so a cell-by-cell diff is
# unreadable. Copy them into a temporary old version so latexdiff
# finds no changes there and leaves them unmarked.
appendix_tables <- function(x) {
  app <- grep("^\\\\section\\*\\{Appendix", x, useBytes = TRUE)[1]
  begs <- grep("^\\\\begin\\{longtable\\}", x, useBytes = TRUE)
  ends <- grep("^\\\\end\\{longtable\\}", x, useBytes = TRUE)
  stopifnot(!is.na(app), any(begs > app), any(ends > app))
  c(min(begs[begs > app]), max(ends))
}
old_lines <- readLines(old_tex, encoding = "UTF-8", warn = FALSE)
new_lines <- readLines(new_tex, encoding = "UTF-8", warn = FALSE)
old_span <- appendix_tables(old_lines)
new_span <- appendix_tables(new_lines)
old_base <- file.path(sub_dir, paste0(stem, "_old_base.tex"))
writeLines(
  c(old_lines[seq_len(old_span[1] - 1)],
    new_lines[new_span[1]:new_span[2]],
    old_lines[(old_span[2] + 1):length(old_lines)]),
  old_base, useBytes = TRUE
)

# Write the marked-up .tex (system2 keeps the bytes intact)
system2(
  "latexdiff",
  c("--type=UNDERLINE", "--math-markup=whole",
    "--graphics-markup=none", old_base, new_tex),
  stdout = diff_tex
)
unlink(old_base)

# Colour added text green; latexdiff's default blue matches the
# citation links, which keep the same colours as the clean version.
# Inserted after latexdiff's preamble so it overrides \DIFadd.
add_cmd <- paste0(
  "\\renewcommand{\\DIFadd}[1]",
  "{{\\protect\\color[RGB]{0,170,0}\\uwave{#1}}}"
)
tex <- readLines(diff_tex, encoding = "UTF-8", warn = FALSE)
doc_line <- grep("^\\\\begin\\{document\\}", tex, useBytes = TRUE)[1]
stopifnot(!is.na(doc_line))
tex <- append(tex, add_cmd, after = doc_line - 1)

# \addlinespace must open a table row; latexdiff leaves it after
# \DIFaddbegin, which ends the longtable and hits TeX's error limit.
trailing <- grepl(".+ \\\\addlinespace$", tex, useBytes = TRUE)
tex[trailing] <- paste0(
  "\\addlinespace ",
  sub(" \\\\addlinespace$", "", tex[trailing], useBytes = TRUE)
)

# latexdiff drops the space after \textunderscore in deleted text
tex <- gsub(
  "\\\\textunderscore([a-z])", "\\\\textunderscore \\1", tex,
  useBytes = TRUE
)
writeLines(tex, diff_tex, useBytes = TRUE)

# Compile twice so cross-references settle
for (i in 1:2) {
  system2(
    "xelatex",
    c("-interaction=nonstopmode",
      paste0("-output-directory=", sub_dir), diff_tex),
    stdout = FALSE
  )
}

# xelatex still writes a PDF after errors, so a truncated run looks
# successful. Stop here to keep the .log for inspection.
log_txt <- readLines(
  sub("\\.tex$", ".log", diff_tex), warn = FALSE, encoding = "bytes"
)
n_err <- sum(grepl("^!", log_txt, useBytes = TRUE))
if (n_err > 0) stop(n_err, " LaTeX errors; see the .log")

# Remove LaTeX auxiliary files
unlink(paste0(
  sub("\\.tex$", "", diff_tex), c(".aux", ".log", ".out")
))
message("Wrote ", sub("\\.tex$", ".pdf", diff_tex))
```

Notes:

- Don't run `latexdiff ... > file.tex` in Windows PowerShell. It has no
  `\` line continuation, and `>` writes UTF-16, which xelatex can't
  read.

- `--graphics-markup=none` is required: graphics markup needs the
  `settobox` package, which TinyTeX's frozen repository can't install.
  Figure changes are not marked up. Describe them in the response letter.
- Appendix tables (and their captions) are shown as in the new version,
  with no markup. Describe changes to them in the response letter. The
  appendix heading, text between tables, and figures are still compared.
- References come already formatted from pandoc citeproc, so no bib step is
  needed.
- If the snippet stops with LaTeX errors, or the PDF is missing or looks
  wrong, check the `.log` for lines starting with `!`. It is kept when
  the snippet stops; otherwise comment out the `unlink()` line.