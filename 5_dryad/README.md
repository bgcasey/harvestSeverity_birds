# Data and code for: Predicting avian response to forest harvesting using the Normalized Burn Ratio

Casey, B. & Bayne, E.

Dataset DOI: <https://doi.org/10.5061/dryad.x0k6djj1v>

This package contains the analysis dataset and the R script that
reproduces the model results of the manuscript. Each row of
`model_data.csv` is one surveyed location in one breeding season, in
harvested or unharvested reference forest in the Boreal Forest and
Foothills Natural Regions of Alberta, Canada. Rows give site-level
bird community metrics (the responses, summarized across the visits
made to that location in that year) and the covariates used to model
them.

`model_data.csv`: 2,964 rows × 22 columns. CSV, UTF-8,
comma-separated, `.` decimal, header row, `NA` = missing.

---

## Files

| File | Description |
| --- | --- |
| `model_data.csv` | The analysis dataset described below. |
| `harvest_severity_models.R` | Fits the GLMMs, checks convergence, computes hypothesis weights, runs the block bootstrap and grouped cross-validation, and writes the manuscript tables and figures. |
| `README.md` | This file. |

---

## Running the code

Requires R (tested with 4.5.0) and the packages `dplyr` (1.2.1),
`tidyr` (1.3.2), `purrr` (1.0.4), `tibble` (3.3.1), `lme4` (1.1.37),
`MuMIn` (1.48.11), `ggplot2` (4.0.3) and `patchwork` (1.3.2), plus
base `parallel`. Run it from the folder that holds `model_data.csv`:

```
Rscript harvest_severity_models.R          # full analysis
Rscript harvest_severity_models.R test     # 5 bootstrap replicates
Rscript harvest_severity_models.R tables   # rebuild tables/figures
```

- **Runtime.** The full analysis takes about 15 h on 20 cores, almost
  all of it in the bootstrap (500 replicates × 25 models × 6
  responses). The script uses all cores but two. `test` runs the whole
  workflow with 5 replicates (writing to `output_test/`) to check the
  setup. `tables` rebuilds the summaries, tables and figures from
  saved outputs without refitting the bootstrap.
- **Caching.** Candidate fits, the convergence check and each
  bootstrap chunk of 100 replicates are saved under `output/` and
  reused, so an interrupted run resumes where it stopped. Delete
  `output/` to start again from scratch.
- **Reproducibility.** Every bootstrap replicate and every
  cross-validation split has a fixed seed, so results do not depend on
  the number of cores. Results can still differ slightly across
  versions of `lme4` and of the numerical libraries.

### Outputs and manuscript items

Formatted tables are in `output/tables/manuscript/` (`.csv` and `.md`)
and figures in `output/figures/` (`.png` and `.pdf`).

| Output | Manuscript item |
| --- | --- |
| `tables/manuscript/hypothesis_weights_full` | Table 4: summed Akaike weights and evidence ratio for harvest intensity, all 25 models |
| `tables/manuscript/recovery_years_main` | Tables 5 and 6: first and second baseline crossings by RΔNBR bin |
| `tables/manuscript/cv_estimation` | Table 7: grouped cross-validation |
| `tables/manuscript/candidate_sets_all` | Table S1: all 25 candidate models per response |
| `tables/manuscript/coefficients_estimation` | Table S2: coefficients of the recovery estimation model (and its interaction form) |
| `tables/manuscript/hypothesis_weights_total` | Table S3: hypothesis support without vegetation structure |
| `tables/manuscript/recovery_years_sensitivity` | Table S4: recovery years from the four modelling approaches |
| `tables/manuscript/intensity_effect_with_without_VS` | RΔNBR effect with and without vegetation structure (Results text) |
| `tables/interaction_check` | H3 vs H2 with the same covariate groups (Methods and Results text) |
| `figures/recovery_curves_taxonomic_H2_LC_VS_SP` | Figure 3: recovery curves, taxonomic diversity |
| `figures/recovery_curves_functional_H2_LC_VS_SP` | Figure 4: recovery curves, functional diversity |
| `figures/recovery_curves_all_H3_LC_VS_SP` | Figure S1: recovery curves from the interaction model |
| `figures/recovery_curves_all_total_H2_LC_SP` | Figure S2: recovery curves without vegetation structure |

`output/tables/` also holds the unformatted results (selection table
with convergence verdicts, convergence check, bootstrap failure rates,
hypothesis frequencies, recovery years and coefficients for every
approach).

**Not reproducible from this package.** The study-design table (Table
1), the harvest-area table by RΔNBR bin (Table S5), the study-area map
(Figure 1), and the comparison of RΔNBR with CAS-FRI disturbance
classes (mentioned in the Discussion) need harvest polygons, site
coordinates or CAS-FRI attributes that are not shared (see *Original
data* below). Data cleaning and filtering were done before export.

---

## READ THIS FIRST: interpreting the values

1. **Predictors are standardized (z-scores), not raw units.** The 11
   scaled predictors were centred and scaled with R's `scale()` on the
   full dataset before filtering. Back-transform with
   `raw = z * scale + center` (constants below). Responses,
   `survey_year` and `sampling_intensity` are in raw units. The script
   standardizes `sampling_intensity` itself (`si_z`), with the mean
   (956.873) and SD (522.777) of the original analysis. These were
   computed on 2,974 rows, before 10 rows with missing harvest area
   or covariates were dropped.
2. **Grouping identifiers are anonymized.** Real site (`SS`) and
   harvest-area (`HFI_ID`) IDs are replaced by `site_0001` …
   `site_1604` and `harvest_0001` … `harvest_1097`, one label per
   original value. Site labels are numbered in order of first
   appearance in the file. Harvest labels are numbered in the sorted
   order of the original IDs (random alphanumeric codes), so `lme4`
   orders the random-effect levels as in the original analysis; for
   the less stable functional-diversity models this ordering affects
   which solution the optimizer reaches. The nested random-effect
   structure of the models, `(1 | harvest/survey_year)`, is fully
   preserved. The labels are arbitrary and cannot be geolocated. Row
   order matches the order used in the original analysis, which the
   bootstrap and cross-validation rely on to reproduce the published
   resamples; do not re-sort the file, and keep the labels as they
   are.
3. **Reference rows.** Rows with `harvested = "n"` are unharvested
   mature-forest reference locations, 500–1,000 m from sampled harvest
   areas. Their time since harvest and RΔNBR are both 0 (on the raw
   scale), and `harvest` gives the polygon they were grouped with for
   the random effects. Of the 1,097 `harvest` labels, 610 are harvest
   areas with harvested rows (the 610 harvest areas of the manuscript)
   and 487 occur only in reference rows.
4. **Not every row is used by every model.** `FRic`, `FEve` and `FDiv`
   are `NA` at 218 species-poor rows (too few species to estimate a
   functional space). 100 single-species rows have `shan = 0` and
   `FDis = 0`; the Gamma (log) models exclude them, but the Poisson
   richness model does not. Rows used per response: richness 2,964;
   `shan` and `FDis` 2,864; `FRic`, `FEve` and `FDiv` 2,746.
5. **Data already filtered.** The file holds only the modelling rows:
   locations wholly inside the Boreal Forest or Foothills Natural
   Regions, at most five visits per location and year, a mapped
   harvest area, and complete covariates.
6. **Latitude is included, longitude is not.** `lat` is a model
   covariate (survey-context group) and is given as a z-score. Without
   longitude it places a location only within an east–west band across
   Alberta. No other coordinate is included.

---

## Column dictionary

Role: R = response, P = fixed-effect predictor, G = random-effect
grouping, I = information only (not used in the models). "Scaled" =
stored as a z-score. Land-cover columns are fractions (0–1) of a 300 m
circular buffer around the survey location. Raw ranges are in original
units.

| Column | Role | Units (raw range) | Scaled | Description |
| --- | --- | --- | :-: | --- |
| `harvest` | G | label | no | Anonymized harvest-area ID; upper random-effect grouping level (originally `HFI_ID`). |
| `site` | I | label | no | Anonymized survey-location ID (originally `SS`). Not a model term. |
| `survey_year` | G | year (1993–2022) | no | Calendar year of survey; nested grouping within harvest area. |
| `harvested` | I | `y` / `n` | no | `y` = location in a harvest area; `n` = unharvested reference location (note 3). |
| `richness` | R | count (1–25) | no | Species richness: species detected across visits in a season. Poisson (log). |
| `shan` | R | index (0–3.01) | no | Shannon diversity, H′ = −Σ pᵢ ln pᵢ. Gamma (log). |
| `FRic` | R | 0–0.086 | no | Functional richness: convex-hull volume of the trait space. Gamma (log). `NA` where not estimable. |
| `FEve` | R | 0.32–0.99 | no | Functional evenness: regularity of abundance along the minimum spanning tree in trait space. Gamma (log). `NA` where not estimable. |
| `FDiv` | R | 0.16–0.98 | no | Functional divergence: how far abundance is spread toward trait extremes. Gamma (log). `NA` where not estimable. |
| `FDis` | R | 0–0.13 | no | Functional dispersion: abundance-weighted mean distance to the trait centroid. Gamma (log). |
| `ss_dst_timelag_nbr` | P | years (0–31) | **yes** | Time since harvest (harvest year to survey year); 0 for reference rows. |
| `dNBR_perc` | P | proportion (0–0.99) | **yes** | Relative ΔNBR (RΔNBR): harvest-intensity metric from the Landsat Normalized Burn Ratio (NBR); higher = more intense harvest (less retention). 0 for reference rows. |
| `Coniferous` | P | proportion (0–0.94) | **yes** | Fractional coniferous cover (land-cover group). |
| `Mixedwood` | P | proportion (0–0.57) | **yes** | Fractional mixedwood cover (land-cover group). |
| `Exposed_Barren_land` | P | proportion (0–0.66) | **yes** | Fractional exposed or barren land (land-cover group). |
| `Water` | P | proportion (0–0.50) | **yes** | Fractional water cover (land-cover group). |
| `canopy_standard_deviation` | P | metres (1.0–12.3) | **yes** | SD of canopy height within 300 m (vegetation-structure group). |
| `Shrubs` | P | proportion (0–0.77) | **yes** | Fractional shrub cover (vegetation-structure group). |
| `Herbs` | P | proportion (0–0.75) | **yes** | Fractional herbaceous cover (vegetation-structure group). |
| `lat` | P | decimal degrees (52.2–59.1) | **yes** | Latitude of the survey location (survey-context group). |
| `dist_to_edge` | P | metres (0–624) | **yes** | Distance from survey location to the nearest harvest edge (survey-context group). |
| `sampling_intensity` | P | survey-seconds (60–3,000) | no | Survey effort = number of counts × count duration. Standardized in the script (`si_z`) and entered as a covariate in every model. |

---

## Back-transformation (scaled predictors → original units)

`original = z_value * scale + center`, using the constants of the
`scale()` call on the full dataset before filtering.

| Column | center | scale | Original units |
| --- | --: | --: | --- |
| `ss_dst_timelag_nbr` | 7.16760 | 7.62957 | years |
| `dNBR_perc` | 0.385766 | 0.296077 | proportion |
| `Coniferous` | 0.219441 | 0.224224 | proportion |
| `Mixedwood` | 0.0391341 | 0.0648888 | proportion |
| `Exposed_Barren_land` | 0.00779662 | 0.0319375 | proportion |
| `Water` | 0.0143037 | 0.0608185 | proportion |
| `canopy_standard_deviation` | 7.17787 | 1.40393 | metres |
| `Shrubs` | 0.0473159 | 0.109438 | proportion |
| `Herbs` | 0.112974 | 0.122662 | proportion |
| `lat` | 55.2770 | 0.897818 | decimal degrees |
| `dist_to_edge` | 94.0512 | 104.379 | metres |

Example (R):
`tsh_years <- model_data$ss_dst_timelag_nbr * 7.62957 + 7.16760`

The script holds full-precision constants for time since harvest and
RΔNBR, which it needs to predict on the raw scale.

---

## Models in brief

For each response, 25 GLMMs (`lme4::glmer`) were fitted to identical
rows: three hypotheses (H1 time since harvest as a quadratic; H2 plus
a linear RΔNBR term; H3 plus their interaction), each crossed with
every subset of three covariate groups (land cover: `Coniferous`,
`Mixedwood`, `Exposed_Barren_land`, `Water`; vegetation structure:
`canopy_standard_deviation`, `Shrubs`, `Herbs`; survey context: `lat`,
`dist_to_edge`), plus a model with random effects only. All models
include `si_z` and the random intercepts `(1 | harvest/survey_year)`.
Models were ranked by AICc, and Akaike weights were summed by
hypothesis. Recovery trajectories come from H2 with all three groups
(`H2_LC_VS_SP`), with 95 % intervals from 500 bootstrap replicates
that resample whole harvest areas.

---

## Data sources

- **Bird detections:** Boreal Avian Modelling Project (BAM) and the
  University of Alberta Bioacoustic Unit; breeding-season point counts
  (human observers and autonomous recording units), 1993–2022.
- **Harvest intensity:** Landsat time series processed with LandTrendr
  in Google Earth Engine (`dNBR_perc` = relative ΔNBR; Miller & Thode
  2007).
- **Land cover:** Hermosilla et al. 2022.
- **Canopy height:** Lang et al. 2022.
- **Harvest areas:** CAS-FRI and the ABMI Human Footprint Inventory.
- **Study area:** Boreal Forest and Foothills Natural Regions,
  Alberta, Canada.

**Original data.** This file is de-identified, so site coordinates,
original identifiers and harvest polygons must be obtained from the
providers under their data-sharing terms: avian point counts from BAM
and ABMI's WildTrax platform (<https://wildtrax.ca>); Landsat imagery
(public domain) from the USGS via Google Earth Engine; harvest
polygons from CAS-FRI and the ABMI Human Footprint Inventory.

Contact: Brendan Casey
([brendan.casey@ualberta.ca](mailto:brendan.casey@ualberta.ca)),
University of Alberta.
