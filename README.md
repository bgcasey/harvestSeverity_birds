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

Folders marked *gitignored* exist locally, but their contents are
not in the repository.

```mermaid
treeView-beta
    harvestSeverity_birds/
        0_data/ ## gitignored, data are not shared
            external/ ## raw inputs (BAM, WildTrax, CAS-FRI, HFI)
            processed/ ## intermediate and model-ready data
            reference/ ## read-only files of record
        1_code/ ## analysis code
            r/ ## pipeline, in run order
                01_01_clean_bird_data.R icon(logos:r-lang) ## bird detections and diversity indices
                01_02_process_harvest_polygons.R icon(logos:r-lang) ## harvest polygons, station join
                02_01_process_gee_metrics.R icon(logos:r-lang) ## land cover and NBR metrics
                02_02_prepare_model_data.R icon(logos:r-lang) ## join, filter and scale model data
                02_03_study_area_map.R icon(logos:r-lang) ## Figure 1
                03_01_study_design_table.R icon(logos:r-lang) ## survey effort by region and bin
                03_02_methods_descriptives.R icon(logos:r-lang) ## numbers quoted in the Methods
                03_03_harvest_area_by_rdnbr_bin.R icon(logos:r-lang) ## Table S5
                04_01_apriori_models_pipeline.R :::highlight icon(logos:r-lang) ## models, Tables S1–S4, Figs 3–4
                05_01_prepare_dryad_data.R icon(logos:r-lang) ## anonymized Dryad data
                06_01_outline_figure_fonts.R icon(logos:r-lang) ## figure text to vector outlines
                utils/ ## reference checks, CAS-FRI helpers
            javascript/ ## Earth Engine scripts
        2_pipeline/ ## gitignored, caches and private Dryad ID key
        3_output/v2/ ## gitignored, models, tables, figures, maps
        4_writing/ ## gitignored, manuscript sources
        5_dryad/ ## Dryad package
            model_data.csv ## anonymized model data
            harvest_severity_models.R icon(logos:r-lang) ## standalone analysis script
            README.md ## Dryad dataset description
        README.md ## this file
```
