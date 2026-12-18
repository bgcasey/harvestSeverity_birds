# Predicting avian response to forest harvesting using the Landsat Normalized Burn Ratio

![status](https://img.shields.io/badge/status-accepted-brightgreen)
![languages](https://img.shields.io/badge/languages-R%20%7C%20JavaScript%20(GEE)-blue)

Code for the article of this title (Casey & Bayne, accepted in the
*Canadian Journal of Forest Research*). The study asks whether
relative change in the Normalized Burn Ratio (RΔNBR), a continuous
Landsat measure of harvest intensity, can explain how bird taxonomic
and functional diversity recover after harvest in the Boreal and
Foothills Natural Regions of Alberta.

**The article** is in press in the *Canadian Journal of Forest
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
                01_01_clean_bird_data.R ## bird detections and diversity indices
                01_02_process_harvest_polygons.R ## harvest polygons, station join
                02_01_process_gee_metrics.R ## land cover and NBR metrics
                02_02_prepare_model_data.R ## join, filter and scale model data
                02_03_study_area_map.R ## Figure 1
                03_01_study_design_table.R ## survey effort by region and bin
                03_02_methods_descriptives.R ## numbers quoted in the Methods
                03_03_harvest_area_by_rdnbr_bin.R ## Table S5
                04_01_apriori_models_pipeline.R ## models, Tables S1–S4, Figs 3–4
                05_01_prepare_dryad_data.R ## anonymized Dryad data
                06_01_outline_figure_fonts.R ## figure text to vector outlines
                utils/ ## reference checks, CAS-FRI helpers
            javascript/ ## Earth Engine scripts
        2_pipeline/ ## gitignored, caches and private Dryad ID key
        3_output/v2/ ## gitignored, models, tables, figures, maps
        4_writing/ ## gitignored, manuscript sources
        5_dryad/ ## Dryad package
            model_data.csv ## anonymized model data
            harvest_severity_models.R ## standalone analysis script
            README.md ## Dryad dataset description
        README.md ## this file
```

## Running the pipeline

Run the scripts in `1_code/r/` in numeric order from the repository
root (e.g. `Rscript 1_code/r/01_01_clean_bird_data.R`). Each
script's header lists its inputs and outputs.

- **Data not shared.** `01_01` needs the BAM and WildTrax bird data,
  `01_02` the CAS-FRI and HFI 2019 harvest polygons, and `02_01` the
  tables exported by the Earth Engine scripts in `1_code/javascript/`.
  None of the data in `0_data/` is in this repository; to
  reproduce the models, use the anonymized data in `5_dryad/`.
- **Requirements.** R 4.5 with the packages loaded at the top of
  each script (versions in [`session_info.txt`](session_info.txt));
  Ghostscript for `06_01` (TinyTeX's bundled copy or a system
  install).

## Licence

The code is released under the [MIT License](LICENSE). The article
and the Dryad data have their own terms.
