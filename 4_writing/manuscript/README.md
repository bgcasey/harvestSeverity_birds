# Manuscript

Bookdown project for the accepted CJFR manuscript *"Predicting avian
response to forest harvesting using the Landsat Normalized Burn
Ratio"* and its supplementary material.

## Structure

- `index.rmd`: front matter only (title, abstract, YAML/LaTeX
  setup). **It is not the full document.** Bookdown merges it with
  `manuscript.md`.
- `manuscript.md`: the manuscript body.
- `supplementary.Rmd`: the supplementary file (Tables S1–S5,
  Figs. S1–S2), rendered separately as `cjfr-2026-0265suppla.pdf`.
  The main text cites these items as fixed text ("Table S1").
- `code/figures_tables.R`: the table and figure chunks, read in by
  `knitr::read_chunk()` in `index.rmd`.
- `code/build_production_upload.R`: renders everything and builds
  the upload folders (see below).
- `static/`: inputs that no script makes. These are the covariate
  and response tables (`.xlsx`) and the NBR workflow diagram
  (Figure 2: `NBR_workflow_2_final_cropped.pdf`, source
  `NBR_workflow_2.pptx`). `NBR_workflow.pdf` is the earlier
  diagram that the modelling pipeline copies into its m3 figure
  folder.
- `library.bib`: only the 78 references the manuscript cites. A new
  citation needs its entry added by hand.
- `preamble.tex`, `title_page.tex`, `_bookdown.yml`, `_output.yml`:
  build configuration.
- `cjfm_submission/v3_production_upload/`: the files uploaded to
  CJFR (anonymized LaTeX source and PDF, title page, Figures 1–4,
  supplement, and three `.sty` files the journal system lacks).
- `cjfm_submission/v3_publication_version/`: the named version.
- `manuscript/`: bookdown's output folder (gitignored; recreated on
  every render).

Earlier submissions (v1, v2 with tracked changes, v3 clean), the
editorial task list and the latexdiff workflow are in the
gitignored `archive/manuscript/` folder.

## Inputs from the pipeline

All of these come from `1_code/r/` (see the repository README):

| Item | File | Script |
|---|---|---|
| Figure 1 | `3_output/v2/maps/study_area_map.png` | `02_03_study_area_map.R` |
| Study design table | `3_output/v2/tables/study_design/T2b_design_by_region_rdnbr_bin.csv` | `03_01_study_design_table.R` |
| Table S5 | `3_output/v2/tables/harvest_area_by_rdnbr_bin.csv` | `03_03_harvest_area_by_rdnbr_bin.R` |
| Tables S1–S4 | `3_output/v2/tables/manuscript_m3f/` | `04_01_apriori_models_pipeline.R` |
| Figures 3–4, S1–S2 | `3_output/v2/figures/manuscript_m3f/*_outlined.pdf` | `04_01_…` then `06_01_outline_figure_fonts.R` |

The numbers in the Methods text come from
`3_output/v2/tables/methods_descriptives.md`
(`03_02_methods_descriptives.R`). The numbers in the Results text
come from the m3f tables. Both are quoted by hand, so check them
against those files after any change.

## How to render

From this folder (`4_writing/manuscript/`), with R 4.5.0:

```bash
Rscript code/build_production_upload.R
```

This renders the main text and the supplement, then writes
`cjfm_submission/v3_production_upload/` and
`cjfm_submission/v3_publication_version/`. It compiles the `.tex`
inside the upload folder and stops if there are LaTeX errors, so a
clean run shows that the folder needs nothing outside itself.

To render only the main text:

```bash
Rscript -e 'bookdown::render_book(input = "index.rmd")'
```

Do **not** knit `index.rmd` on its own: that produces an
abstract-only file.

- Figure 1 is the 300 dpi map PNG, wrapped pixel for pixel in a
  PDF.
- Figures 3–4 and S1–S2 use the `*_outlined.pdf` recovery curves,
  whose text Ghostscript converted to vector outlines (see
  `1_code/r/06_01_outline_figure_fonts.R`).

## Requirements

- R packages: `bookdown`, `rmarkdown`, `knitr`, `kableExtra`,
  `tinytex`, `dplyr`, `readxl`, `png`.
- A LaTeX distribution (`tinytex::install_tinytex()`).
- `pandoc` (bundled with RStudio). In non-RStudio sessions on
  Windows, this folder's `.Rprofile` points `rmarkdown` at
  RStudio's Pandoc when it is installed.
