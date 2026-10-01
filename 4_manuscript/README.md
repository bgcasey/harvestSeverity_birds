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

# Write the marked-up .tex (system2 keeps the bytes intact)
system2(
  "latexdiff",
  c("--type=UNDERLINE", "--math-markup=whole",
    "--graphics-markup=none", old_tex, new_tex),
  stdout = diff_tex
)

# Colour added text green; latexdiff's default blue matches the
# citation links, which keep the same colours as the clean version.
# Inserted after latexdiff's preamble so it overrides \DIFadd.
add_cmd <- paste0(
  "\\renewcommand{\\DIFadd}[1]",
  "{{\\protect\\color[RGB]{0,170,0}\\uwave{#1}}}"
)
tex <- readLines(diff_tex, encoding = "UTF-8", warn = FALSE)
doc_line <- grep("^\\\\begin\\{document\\}", tex)[1]
stopifnot(!is.na(doc_line))
tex <- append(tex, add_cmd, after = doc_line - 1)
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
- References come already formatted from pandoc citeproc, so no bib step is
  needed.
- If the PDF is missing or looks wrong, comment out the `unlink()` line
  and check the `.log` for lines starting with `!`.