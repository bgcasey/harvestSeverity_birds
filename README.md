# Harvest severity and boreal bird recovery

![status](https://img.shields.io/badge/status-published-brightgreen)
![languages](https://img.shields.io/badge/languages-R%20%7C%20JavaScript%20(GEE)-blue)

Code for *Predicting avian response to forest harvesting using the
Landsat Normalized Burn Ratio* (Casey & Bayne, accepted in the
*Canadian Journal of Forest Research*). The study asks whether
relative change in the Normalized Burn Ratio (RΔNBR), a continuous
Landsat measure of harvest intensity, explains how bird taxonomic
and functional diversity recover after harvest in the Boreal and
Foothills Natural Regions of Alberta.

The repository runs end to end: bird and harvest data cleaning,
Earth Engine covariates, model data, a priori GLMMs with
selection-inside-bootstrap recovery curves, and the rendered
manuscript and supplement.

The anonymized model data and a standalone analysis script are
published on Dryad (<https://doi.org/10.5061/dryad.x0k6djj1v>) and
kept in [`5_dryad/`](5_dryad/).

## Repository layout

| Folder | Contents |
|---|---|
| `0_data/external/` | Raw inputs (gitignored; see [Data](#data)) |
| `0_data/processed/` | Intermediate and model-ready data (gitignored) |
| `0_data/reference/` | Read-only files of record: the 2023 hand-off files the published results were built from, and the pinned m2 outputs (gitignored) |
| `1_code/r/` | The pipeline, in run order (`MM_NN_*.R`), and `utils/` |
| `1_code/javascript/` | Google Earth Engine scripts |
| `2_pipeline/` | Caches: hillshade, map tiles, private Dryad ID key (gitignored) |
| `3_output/v2/` | Every final output: models, bootstrap, tables, figures, maps, logs (gitignored) |
| `4_writing/manuscript/` | Bookdown manuscript, supplement and the CJFR upload folders |
| `5_dryad/` | Dryad package: `model_data.csv`, `harvest_severity_models.R`, README |
| `archive/` | Deprecated code, earlier outputs and submissions (gitignored, local only; see `archive/README.md`) |

## Run order

Run every script from the repository root with R 4.5.0, e.g.
`Rscript 1_code/r/02_02_prepare_model_data.R`. The manuscript build
runs from `4_writing/manuscript/`.

| Step | Script | Does | Main output | Time |
|---|---|---|---|---|
| 01_01 | `01_01_clean_bird_data` | Combine BAM and WildTrax detections; filter species; richness, Shannon and FD indices | `0_data/processed/bird/bd_community.rData`, `spatial/bird/ss_xy` | ~12 min |
| 01_02 | `01_02_process_harvest_polygons` | CAS-FRI and HFI harvest polygons; join to stations (distance to edge, perimeter-area ratio) | `0_data/processed/spatial/ss_xy_harvest_df.rData`; polygons for GEE | ~10 min |
| GEE | `1_code/javascript/landcover_metrics.js`, `NBR_landtrendr.js` | Land cover and canopy per station-year; LandTrendr NBR metrics per harvest area (run in the Earth Engine code editor) | `0_data/processed/gee_tables/*.csv` | — |
| 02_01 | `02_01_process_gee_metrics` | Reshape GEE exports; NBR confidence scores and pixel flags | `gee_landcover.rData`, `gee_tables/finalFullTable_flag.rData` | ~3 min |
| 02_02 | `02_02_prepare_model_data` | Join, filter and scale the model data | `0_data/processed/for_models/bd_cov_processed_scaled_filtered.rData` | < 1 min |
| 02_03 | `02_03_study_area_map` | Figure 1 | `3_output/v2/maps/study_area_map.png` | ~5 min |
| 03_01 | `03_01_study_design_table` | Survey effort by Natural Region and RΔNBR bin | `3_output/v2/tables/study_design/` | < 1 min |
| 03_02 | `03_02_methods_descriptives` | Every number quoted in the Methods | `3_output/v2/tables/methods_descriptives.*` | < 1 min |
| 03_03 | `03_03_harvest_area_by_rdnbr_bin` | Table S5 | `3_output/v2/tables/harvest_area_by_rdnbr_bin.csv` | < 1 min |
| 04_01 | `04_01_apriori_models_pipeline` | 25 a priori GLMMs per response, selection-inside-bootstrap (500 replicates), recovery curves, CV, manuscript tables and figures | `3_output/v2/`; the script header lists every output, and `tables/manuscript_m3f/manuscript_outputs_index_m3f_2026-10-24.md` maps each manuscript item to its file | ~15 h from scratch; minutes with saved fits and chunks |
| 05_01 | `05_01_prepare_dryad_data` | Anonymized Dryad data | `5_dryad/model_data.csv` | < 1 min |
| 06_01 | `06_01_outline_figure_fonts` | Text to vector outlines in the recovery-curve PDFs | `*_outlined.pdf` | seconds |
| — | `4_writing/manuscript/code/build_production_upload.R` | Render manuscript and supplement from the bookdown source; build the upload folder and the self-contained LaTeX record (`v3_publication_version/`, compiles with `pdflatex` alone) | `4_writing/manuscript/cjfm_submission/` | ~3 min |

`04_01` has run modes for partial reruns from saved outputs
(`tables`, `m3e`, `curvefig`, `m3f`, `test`); see its header. It
saves candidate fits and bootstrap chunks under fixed run dates
(m3 2026-10-20, m3e 2026-10-23, m3f 2026-10-24) and reuses them, so
a rerun resumes rather than refits.

### Files of record and reproducibility checks

The published results were built from data files made in 2023.
Each data-preparation script (01_01 to 02_02) rebuilds its output
and, before saving, compares it with the frozen copy in
`0_data/reference/` (`utils/check_against_reference.R`). If the rebuild is
identical it is saved. If it differs only by floating-point noise
or software-version metadata (01_01), the file of record is kept.
On any other difference the script stops and keeps the file of
record, unless `accept_reference_mismatch <- TRUE`. Checked on 2026-12-18 with R
4.5.0 on Windows:

| Script | Rebuilt from | Result |
|---|---|---|
| 01_01 | WildTrax snapshot 2023-02-09, BAM, IBP, EltonTraits | Same values and row order. Not bit-identical: diversity indices differ by < 1e-13 (floating point), and dplyr's grouping attribute and the CRS WKT text differ by software version. Within tolerance, so the files of record are kept. |
| 01_02 (station join) | processed polygons | Identical except `dist_to_edge` at 3 stations: each lies inside overlapping HFI polygons, and today's GEOS breaks the distance-0 tie in `st_nearest_feature()` differently. The check stops; the 2023 file is kept. |
| 01_02 (polygons) | raw geodatabases | Not rerun: the raw data are not on file here |
| 02_01 | GEE exports | Identical |
| 02_02 | 2023 hand-off files | Identical to `bd_cov_processed_scaled_filtered_2023-04-19.rData` |
| 03_01–03_03, 05_01 | model data | Identical to the outputs the manuscript used |
| 06_01 | m3f PDFs | Pixel-identical to the submitted figures |
| 04_01 (default run from saved fits and chunks) | model data | Same selected models, verdicts and labels in every table; numbers agree to < 1e-9 (relative), lme4 refit noise. Figures redraw with this platform's fonts (same curves, slightly shifted layout) |
| Manuscript build | accepted outputs | `.tex` byte-identical; all 54 PDF pages pixel-identical to the accepted upload |

The accepted outputs in `3_output/v2/` were kept as the files of
record. The 2026-12-18 verification rerun is in the local archive
(`archive/outputs/rerun_check_2026-12-18/`).

Two details keep reruns identical across platforms. First, 01_01 and
02_02 set ICU collation (`icuSetCollate(locale = "en_US")`), so
string sorting, and therefore row order and factor levels, matches
the original macOS run. Second, row order matters downstream,
because the bootstrap and CV draw harvest areas in order of first
appearance.

## Data

Raw data are not in the repository. Put them in `0_data/external/`:

| Input | Path | Source |
|---|---|---|
| BAM point counts | `BAM_ss_spp.csv` | Boreal Avian Modelling Project (by request) |
| WildTrax ARU reports | `wildtrax/wildtrax_raw_2023-02-09.rData` | WildTrax (<https://wildtrax.ca>); the 2023-02-09 download is the input of record |
| Species codes | `IBP-Alpha-Codes20.csv` | Institute for Bird Populations alpha codes |
| CAS-FRI | `casfri/alberta_geo.gdb`, `casfri/alberta_dst.csv` | Cumming et al. 2011 (by request) |
| Human Footprint Inventory 2019 | `hfi_2019/HFI_2019_v2.gdb` | ABMI |
| Natural Regions | `natural_regions_subregions_of_alberta/` | Government of Alberta (Open Government Licence – Alberta) |

Earth Engine exports go in `0_data/processed/gee_tables/`. Station
coordinates and original identifiers are not shared. The Dryad
dataset holds the anonymized model data.

## Requirements

R 4.5.0 with `tidyverse`, `lme4`, `MuMIn`, `r2glmm`, `sf`, `terra`,
`tidyterra`, `ggspatial`, `maptiles`, `elevatr`, `cowplot`,
`patchwork`, `vegan`, `FD`, `expss`, `fuzzyjoin`, `traitdata`
(GitHub: `RS-eco/traitdata`), `nngeo` and `data.table`. Each
script's header lists its packages and versions. The manuscript
also needs `bookdown`, `kableExtra`, `readxl`, `png` and TinyTeX,
whose bundled Ghostscript is used by `06_01`.
