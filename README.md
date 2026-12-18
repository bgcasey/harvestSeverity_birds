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

The repository runs end to end, from bird and harvest data
cleaning through Earth Engine covariates and model data to a priori
GLMMs with selection-inside-bootstrap recovery curves, and the
tables and figures in the article.

**The article** is published in the *Canadian Journal of Forest
Research*: [DOI to be added]. The accepted manuscript is openly
available at [ERA link to be added]. 

The anonymized model data and a standalone analysis script are
published on Dryad (<https://doi.org/10.5061/dryad.x0k6djj1v>) and
kept in [`5_dryad/`](5_dryad/).

## Repository layout

Dashed folders are gitignored: they exist locally but their contents
are not in the repository.




```mermaid
treeView-beta
    harvestSeverity_birds/
        0_data/ ## gitignored, data are not shared
            external/ ## raw inputs
            processed/ ## intermediate and model-ready data
            reference/ ## read-only files of record
        1_code/
            r/
                01_01_clean_bird_data.R
                01_02_process_harvest_polygons.R
                02_01_process_gee_metrics.R
                02_02_prepare_model_data.R
                02_03_study_area_map.R ## Figure 1
                03_01_study_design_table.R
                03_02_methods_descriptives.R
                03_03_harvest_area_by_rdnbr_bin.R ## Table S5
                04_01_apriori_models_pipeline.R :::highlight ## models, Tables S1–S4, Figs 3–4
                05_01_prepare_dryad_data.R
                06_01_outline_figure_fonts.R
                utils/ ## reference checks, CAS-FRI helpers
            javascript/ ## Earth Engine scripts
        2_pipeline/ ## gitignored, caches and private Dryad ID key
        3_output/v2/ ## gitignored, models, tables, figures, maps
        4_writing/ ## gitignored, manuscript sources
        5_dryad/ ## Dryad package
            model_data.csv
            harvest_severity_models.R
            README.md
        archive/ ## gitignored, local only
        AGENTS.md
        README.md
```

## Run order

Run every script from the repository root with R 4.5.0, e.g.
`Rscript 1_code/r/02_02_prepare_model_data.R`.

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
| 06_01 | `06_01_outline_figure_fonts` | Text to vector outlines in the recovery-curve PDFs (the article's Figures 3–4, S1–S2) | `*_outlined.pdf` | seconds |


## Requirements

R 4.5.0 with `tidyverse`, `lme4`, `MuMIn`, `r2glmm`, `sf`, `terra`,
`tidyterra`, `ggspatial`, `maptiles`, `elevatr`, `cowplot`,
`patchwork`, `vegan`, `FD`, `expss`, `fuzzyjoin`, `traitdata`
(GitHub: `RS-eco/traitdata`), `nngeo` and `data.table`. Each
script's header lists its packages and versions. `06_01` needs
Ghostscript (TinyTeX's bundled copy or a system install).
