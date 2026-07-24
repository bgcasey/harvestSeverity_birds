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
- `scrivener_manuscript.md` — the manuscript body (Introduction, Methods, etc.).
- `code/figures_tables.R` — code chunks for tables/figures, pulled in via
  `knitr::read_chunk()`.
- `_bookdown.yml` / `_output.yml` — build configuration.
- `preamble.tex` — LaTeX preamble.
- `manuscript/` — rendered output (`harvestSeverity_manuscript.pdf` / `.tex`).

## How to render

The full document only assembles when bookdown merges `index.rmd` +
`scrivener_manuscript.md`. **Do not** knit `index.rmd` on its own — that produces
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
