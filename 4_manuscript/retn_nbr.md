---
title: retn_nbr
date: 2024-11-12
date_modified: 2026-10-24
description:
next:
previous:
prompt:
status:
tags:
  - abmi/MANUSC
  - academic/phd/thesis/retn_nbr
  - tgt/nbr_retention
type: writing
wordcountgoal:
---

# retn_nbr

# Abstract

Forest harvesting is a dominant pressure in the boreal and can contribute to forest degradation, yet its effects on bird communities are difficult to measure consistently across broad areas. Remote sensing offers one solution: continuous measures of harvest intensity and recovery can be derived from the Normalized Burn Ratio (NBR), a spectral index calculated from publicly available satellite imagery. We combined these satellite-derived measures with bird point count data from human observers and autonomous recording units, and mixed-effects regression models, to evaluate the impact of variable retention forestry on the taxonomic and functional diversity of birds, relative to unharvested mature forest reference areas. Time since harvest and fractional land cover variables related to low-lying vegetation and water were consistent predictors of post-harvest bird communities. Holding vegetation structure constant, harvest intensity was supported for species richness, functional richness, and functional divergence, weakly supported for functional evenness, and not supported for Shannon diversity or functional dispersion. Lower-intensity harvests, which retain more vegetation, reached reference levels sooner for functional divergence, and median recovery times for richness and functional richness followed the same pattern, with overlapping intervals. Shannon diversity and functional dispersion reached unharvested levels within approximately 12 years at all harvest intensities, species richness within 16 years at intensities below 80%, functional richness within 22 years below 60%, and functional divergence within 17.5 to 24 years below 80%, whereas functional evenness did not reach unharvested levels above 40% intensity. Metrics derived from a time series of NBR provide a continuous and repeatable measure of harvest intensity for relating forest harvesting to changes in bird diversity.

# Introduction

Canada's boreal region contains large intact forest spanning over 270 million hectares, providing critical breeding habitat and stopover sites for North American bird species that migrate to the tropics during winter months [@Blancher2005; @NaturalResourcesCanada2017]. Almost half of all bird species in North America rely on this region for food, shelter, and nesting sites [@wells2014boreal]. However, forestry and energy exploration have altered the composition, structure, and age distribution of boreal forests, altering bird communities and populations [@Brandt2013; @Venier2014]. Therefore, understanding the impact of forestry activities on bird communities is crucial for the conservation of migratory birds in boreal forests.

Where such human-driven changes reduce a forest's ecological function or capacity to provide ecosystem services, they constitute forest degradation, a global concern that has prompted international calls for improved measurement [@venierMeasuringRespondingForest2025]. However, whether a given harvest constitutes degradation is not straightforward; the concept is inherently subjective, and retention-based harvesting is intended to maintain ecological structure and functioning post-harvest [@Lindenmayer2012]. Consistent approaches for measuring and responding to forest degradation remain underdeveloped, particularly for managed forests where harvesting is a dominant pressure but is increasingly designed to limit its effects on forest function and biodiversity.

Retention harvesting is one such practice, adopted increasingly by forestry companies to reduce the negative effects of forestry on biodiversity and emulate natural disturbance regimes [@FedrowitzKoricheva2014; @galettoVariableRetentionHarvesting2019]. Variable retention forestry is used to promote multifunctional landscapes by maintaining pre-harvest legacy structures, such as patches of live standing trees, dead woody debris, and understory vegetation, throughout the harvest cycle [@Franklin2000; @Lindenmayer2012]. Retention accelerates the recovery of harvest areas by increasing structural complexity relative to clear cuts, emulates natural disturbances like fire and insect outbreaks, and optimizes habitat for "keystone" or protected species [@galettoVariableRetentionHarvesting2019; @Lindermayer2002]. By maintaining legacy structures, retention can improve the continuity of ecological processes and organisms across forest generations by maintaining habitat for species with low dispersal and/or small home ranges, enhancing ecological connectivity via residual stepping stones, accelerating stand recolonization by late-successional species, moderating changes to microclimate, and maximizing niche availability through the maintenance of structural complexity [@Franklin2000; @FedrowitzKoricheva2014; @ChanMcleod2007; @BakerJordan2016; @TewsBrose2004].

Research has shown that retention forestry can accelerate post-harvest ecological recovery [@FedrowitzKoricheva2014]. However, the nonlinear effects of the interaction between forest harvest intensity and recovery time on the functional attributes of bird communities remain unclear, and may differ among forest cover types, which follow different successional trajectories and support partly distinct bird communities [@Schieck2006]. Furthermore, the duration needed for post-harvest bird communities in different retention treatments to reach parity with those of undisturbed, mature forests is uncertain.

Studies assessing the impacts of retention on bird communities often compare a small number of discrete retention levels, defined by broad categorical harvest intensity metrics based on basal area or percent canopy coverage (e.g., 1-25%, 26-50%, 51-75%, 75-95%, 96-100% disturbance) to assess the short-term (<15 years) effects of harvesting on taxonomic diversity or the abundance of specific indicator species [@gustafssonTreeRetentionConservation2010]. While categorical harvest intensity metrics can predict post-harvest bird communities [@odsenBorealSongbirdsVariable2018; @priceLongtermResponseForest2020], they bring limitations and reflect a broader scarcity of convsistent, repeatable indicator data for measuring forest change. They are often obtained from intensive fieldwork or from digital land cover maps that can be slow to update, require specialized knowledge to produce, may not capture the full range of harvest intensities present in the landscape, and are produced with non-standardized methods that reduce comparability across studies. Furthermore, common harvest intensity variables do not differentiate between possible retention treatments, including understory protection, structural retention, dispersed single-tree retention, and aggregated retention.

Remote sensing can provide detailed, up-to-date information on the magnitude and recovery of harvests, offering a promising alternative to categorical harvest intensity metrics, without intensive field-based vegetation surveys. Continuous measures of disturbance magnitude from remote sensing may reveal subtler relationships between forestry practices and bird communities. The Landsat program has collected a continuous 50-year archive of global land surface imagery, making it well suited for monitoring long-term vegetation change over broad spatial extents [@cohenLandsatsRoleEcological2004; @kennedyRemoteSensingChange2009]. A growing body of image processing and change detection methods, along with the public availability of the full Landsat archive, are providing new ways to analyze optical time series data [@zhuChangeDetectionUsing2017a]. For example, algorithms such as Landsat-based detection of Trends in Disturbance and Recovery (LandTrendr) [@Kennedy2018], Breaks For Additive Seasonal and Trend (BFAST) [@verbesseltDetectingTrendSeasonal2010], and the Continuous Change Detection and Classification (CCDC) [@zhuContinuousChangeDetection2014] can produce spectral recovery and disturbance metrics using Google Earth Engine.

A time series of normalized burn ratio (NBR) can be used to assess changes in forest structure and vegetation following disturbances. NBR is a spectral index that is calculated using near-infrared (NIR) and shortwave-infrared (SWIR) reflectance bandwidths [@keyLandscapeAssessmentGround2006]. The index can be used to differentiate between undisturbed forests and harvested or burned stands by leveraging differences in the way healthy green vegetation and bare soil reflect light. NBR is calculated by subtracting SWIR from NIR and then dividing the result by the sum of SWIR and NIR: $$NBR=\frac{NIR-SWIR}{NIR+SWIR}$$

A decrease in NBR indicates a loss of green vegetation structure and moisture content. When harvest areas regenerate, NBR increases with the return of green vegetation and forest structure [@hislopUsingLandsatSpectral2018; @whiteConfirmationPostharvestSpectral2018].

For measuring harvest intensity, NBR offers several advantages over other indices calculated from Landsat imagery such as the Normalized Difference Vegetation Index (NDVI), Tasseled Cap Greenness (TCG), and the Normalized Difference Moisture Index (NDMI) [@schultzPerformanceVegetationIndices2016]. First, the Short-Wave Infrared (SWIR) reflectance band used in NBR is sensitive to forest structure and vegetation moisture, making it well-suited for assessing the characteristics of regenerating stands [@hislopUsingLandsatSpectral2018]. Second, NBR has a slower saturation rate than other indices, allowing for more accurate measurement of long-term forest changes, and may allow researchers to study forestry impacts at later stages of succession [@pickellForestRecoveryTrends2016]. Third, NBR has been shown to outperform other SWIR-based indices for forest disturbance monitoring [@cohenLandTrendrMultispectralEnsemble2018]. In addition, NBR measures of harvest intensity tend to be more predictive of post-harvest bird abundance than LiDAR-derived vegetation height and structure metrics [@caseyPredictingEffectsForestry2022].

Here, we used continuous NBR measures of harvest intensity to explore the impacts of retention forestry on bird communities and estimate the time for communities to reach parity with mature forest reference areas. Importantly, choice of community response variables can influence whether a harvest is considered "recovered". Taxonomic diversity metrics (e.g. richness and the Shannon diversity index) are common response variables in forestry. Alternatively, functional diversity (i.e. the diversity of species niches), quantifies the distribution of traits within a community and is more directly connected with underlying ecological phenomenon [@petchey2006functional; @gagicFunctionalIdentityDiversity2015]. By prioritizing the "types" of species over species richness and abundance, trait-based measures of diversity can offer a more generalizable understanding of the mechanisms shaping post-harvest communities [@lelliBiodiversityResponseForest2018] and enable researchers to compare forestry treatments across broader spatial scales [@aubin2013can]. Given these advantages, functional diversity response variables have been used to study forest structure and productivity [@Bae2018], ecosystem processes [@gagicFunctionalIdentityDiversity2015], land cover change [@bregmanUsingAvianFunctional2016; @mouillotFunctionalApproachReveals2013], and forest management [@aubin2013can; @CurzonKern2020; @leaver2019response].

In this study, we used bird point count data, acoustic monitoring tools, and a 25 year time series of Landsat NBR to examine how forest harvest intensity and successional age influence bird communities compared against mature forest reference areas. Our objectives were to (1) quantify the influence of variable retention on the functional and taxonomic diversity of birds along a successional gradient of 0-25 years, (2) evaluate the time required for bird communities to recover to mature forest reference conditions following different harvest treatments, and (3) assess the efficacy of NBR as a continuous indicator of harvest intensity for predicting bird community responses. We evaluated three hypotheses: (H1) bird diversity changes with time since harvest alone; (H2) harvest intensity shifts diversity independently of time since harvest; and (H3) harvest intensity alters the recovery trajectory, so that the effect of time since harvest depends on harvest intensity.

# Methods

## Study area

Bird community data were collected within harvest areas across 413,161 km$^2$ of the Foothills and Boreal Forest Natural Regions of Alberta, Canada [@Downing2006] (Figure \@ref(fig:4studyArea)). The Foothills Natural Region is situated at the eastern edge of the Rocky Mountains and is dominated by mixedwood forests comprising lodgepole pine (*Pinus contorta* Douglas ex Loudon), white spruce (*Picea glauca* (Moench) Voss), trembling aspen (*Populus tremuloides* Michx.), and balsam poplar (*Populus balsamifera* L.) at lower elevations. Lodgepole pine forests are typical of higher elevations [@Downing2006]. The Boreal Forest Natural Region, which spans across most of northern Alberta, comprises coniferous forests dominated by black spruce (*Picea mariana* (Mill.) Britton, Sterns & Poggenb.), white spruce, and jack pine (*Pinus banksiana* Lamb.), mixedwood forests with trembling aspen and balsam poplar, and shrubby black spruce fens [@Downing2006]. Despite the differences in vegetation and topography, there is a significant overlap of bird species between the foothills and boreal. In both regions, oil and gas development (e.g., well sites, pipelines, and seismic lines) and the harvesting of aspen and conifer are common. Natural Region was not used to stratify sampling. Surveys in the adjacent Rocky Mountain Natural Region, whose succession and harvest regimes differ, were excluded.

```{r 4studyArea, fig.cap="Locations of point counts in the Foothills and Boreal Forest Natural Regions of Alberta, Canada.", out.width="100%", fig.pos="H"}
```

## Forest harvest data

We used two sources of data to identify harvest areas (individual mapped harvest polygons): the Common Attribute Schema for Forest Resource Inventories (CAS-FRI) [@Cumming2011a] and the Wall-to-Wall Human Footprint Inventory (HFI) [@abmi2019HFI]. CAS-FRI provides standardized 2 ha forest attributes derived from 1:10,000 to 1:40,000 aerial photography flown between 1987 and 2010 [@Cumming2011a]. HFI contains human footprint attributes interpreted from aerial and SPOT satellite imagery acquired between 1950 and 2019 [@abmi2019HFI]. We selected harvests spanning a range of CAS-FRI disturbance extent classes (1–25, 25–50, 50–75, 75–95, and 95–100%), which estimate the proportion of each harvest polygon affected by harvesting [@Cumming2011a]; the remainder of each polygon was unharvested. No explicit minimum-area threshold was applied when selecting harvest areas; however, the pixel-availability filters applied to the NBR metrics (Section \@ref(model-covariates)) imposed an effective minimum size, and harvest areas included in the analysis ranged from 2.2 to 677.6 ha (median = 20.6 ha, interquartile range = 11.8–42.1 ha). Unharvested mature forest reference areas (stand age >60 years) were identified using CAS-FRI, HFI, and historical wildfire data [@Cumming2011a; @abmi2019HFI; @governmentofalbertaHistoricalWildfirePerimeter2022]. Reference areas were within 500 to 1000 m of sampled harvest areas.

## Bird data

Bird detection data came from databases managed by the Boreal Avian Modelling Project (BAM) [@BAM2018] and the University of Alberta's Bioacoustic Unit (<http://bioacoustic.abmi.ca/>). Because surveys were drawn from these existing databases, sampling effort reflects the distribution of available surveys rather than an allocation between Natural Regions (Table \@ref(tab:designTable)). We included point counts conducted from 1995 to 2021, during the breeding season (May 16 to July 7), between sunrise and 10:00 h. The final dataset comprised 8,494 point counts at 1,604 survey locations associated with 610 harvest areas (Table \@ref(tab:designTable)). Point counts within harvest areas sampled bird communities 1 to 31 years after harvest, while those outside harvest areas were in unharvested mature forest reference areas 500–1000 m from harvest edges (Section \@ref(forest-harvest-data)). The distance between each point count and the nearest harvest edge was included as a model covariate (Section \@ref(model-covariates)).

Point counts were conducted by human observers (1,069 locations) and autonomous recording units (535 locations; Figure \@ref(fig:4studyArea)). Surveys were conducted within sampling radii ranging from 50-150 m and lasted 1-10 minutes. Each location was surveyed 1 to 5 times per year (median = 3), approximately three days apart. To account for differences in sampling effort, we included standardized sampling effort (number of survey days × point count duration) as a fixed covariate in all models.

```{r designTable}
# Survey effort by Natural Region and RdNBR class, from
# 1_code/r_scripts/study_design_table.R restricted to the Boreal
# and Foothills (the v2 modelling rows).
design_tab <- read.csv(
  "../3_output/cjfm_revisions/v2/tables/study_design/T2b_design_by_region_rdnbr_bin.csv",
  check.names = FALSE,
  stringsAsFactors = FALSE,
  fileEncoding = "UTF-8-BOM"
)
# Harvest areas and survey locations only (station-year rows
# dropped). Reference locations lie outside harvest polygons, so
# their harvest-area cell is not applicable.
design_tab <- design_tab[design_tab$measure != "Station-years", ]
design_tab[is.na(design_tab)] <- "—"
kable(
  design_tab, "latex", booktabs = TRUE, row.names = FALSE,
  col.names = c("Natural Region", "Measure", "0–20", "20–40",
                "40–60", "60–80", "80–100",
                "Reference (outside harvest areas)", "Total"),
  caption = "Harvest areas and survey locations in the modelling data, by Natural Region and R$\\Delta$NBR class (\\%) of the harvest area surveyed. Reference locations lie outside harvest polygons, in unharvested mature forest 500–1000 m from harvest edges, and are not assigned to a harvest area (—)."
) %>%
  kable_styling(latex_options = c("scale_down", "hold_position"),
                font_size = 8)
```

For each point count location, we computed site-level bird species richness, Shannon diversity, and functional diversity indices based on the diet, foraging, and nesting traits of species [@EltonTraits2021] (Table \@ref(tab:4responseDes)). We calculated functional divergence (FDiv), functional evenness (FEve), functional richness (FRic), and functional dispersion (FDis) using the *dbFD* function in the *FD* package in R [@laliberteDistancebasedFrameworkMeasuring2010; @masonFunctionalRichnessFunctional2005; @villegerNewMultidimensionalFunctional2008; @R-FD]. Shannon diversity was calculated using the *diversity* function in the *vegan* package in R [@R-vegan]. The functional indices could not be estimated at a small number of species-poor sites, which were excluded prior to modelling, as were zero values in responses modelled with a Gamma distribution. Of 2,964 station-years (one location surveyed in one year), 2,864 were retained for Shannon diversity and functional dispersion, and 2,746 for functional richness, evenness, and divergence. Our analysis was limited to bird species with known breeding ranges in the Foothills and Boreal Forest Natural Regions of Alberta, Canada and that were observed at > 3 point count locations.

\renewcommand{\arraystretch}{2}

(ref:laliberteDistancebasedFrameworkMeasuring2010) [@laliberteDistancebasedFrameworkMeasuring2010]

(ref:masonFunctionalRichnessFunctional2005) [@masonFunctionalRichnessFunctional2005]

(ref:villegerNewMultidimensionalFunctional2008) [@villegerNewMultidimensionalFunctional2008]

(ref:R-vegan) [@R-vegan]

```{r 4responseDes}
```

## Model covariates

Model covariates fell into five groups (Table \@ref(tab:4covDes)): harvest intensity, time since harvest, land cover, vegetation structure, and survey context. Harvest intensity, measured as R$\Delta$NBR, an inverse proxy for the level of retention (see below), and time since harvest were the focal predictors, used to quantify the effects of variable retention along the successional gradient (Objective 1), estimate the time required for recovery to reference conditions (Objective 2), and evaluate NBR as an indicator of harvest intensity (Objective 3). Land cover and vegetation structure covariates were included to account for variation in habitat among harvest areas that could otherwise confound harvest effects. Vegetation structure is itself partly shaped by harvest intensity and time since harvest. Effects of harvest intensity in models that include it are therefore conditional on post-harvest structure, and we report models without vegetation structure as a sensitivity analysis (Section \@ref(analyses)). Given the shared avifauna of the two regions, we assumed that bird responses to harvesting were broadly similar between the Boreal and Foothills; Natural Region was therefore not used as a sampling stratum or model term, and regional differences in forest composition were represented through fractional land cover and vegetation structure covariates. Survey context covariates included the distance between each point count and the nearest harvest edge, to account for edge effects and the position of surveys relative to harvest boundaries, and latitude, to account for broad geographic variation across the study area.

We represented harvest intensity using relative spectral change in NBR (R$\Delta$NBR), calculated using methods developed by Hird et al. [-@hirdSatelliteTimeSeries2021] (Figure \@ref(fig:4NBRworkflow)). First, we pre-processed polygons of selected harvest areas using the *sf* package in R [@R-sf]. We repaired errors in polygon geometries, dissolved "doughnut shaped" polygons, buffered polygons by -30 m to minimize the influence of harvest edges on NBR estimates, and simplified polygons using a tolerance of 5 m. Once processed, we uploaded the harvest polygons as a shapefile to Google Earth Engine [@gorelickGoogleEarthEngine2017]. Next, we generated 30 m summer (June-September) composite NBR rasters from 1984 to 2021 using images from the Landsat 5 Thematic Mapper (bands 4 and 7), Landsat 7 Enhanced Thematic Mapper (bands 4 and 7), and Landsat 8 Operational Land Imager (bands 5 and 7) via Google Earth Engine's JavaScript API [@geologicalsurveyLandsat47Surface2018]. Snow, cloud, and cloud shadow pixels were masked and removed using the CFMask algorithm [@fogaCloudDetectionAlgorithm2017]. Finally, we applied the LandTrendr algorithm to NBR composites to derive, for each harvest area, the mean NBR value for the five years pre-harvest (NBR~pre-disturbance~), the lowest post-harvest NBR value (NBR~post-disturbance~), NBR spectral change ($\Delta$NBR = NBR~pre-disturbance~ $-$ NBR~post-disturbance~), and the year of harvest. From these, we calculated relative spectral change (R$\Delta$NBR):

$$R\Delta NBR = \frac{NBR_{pre-disturbance} - NBR_{post-disturbance}}{NBR_{pre-disturbance}}$$

Unlike absolute spectral change ($\Delta$NBR), R$\Delta$NBR expresses the loss of NBR as a proportion of pre-disturbance NBR, allowing harvests in stands with different pre-harvest vegetation to be compared on a common scale. This proportional form differs from the relative differenced NBR of Miller and Thode [-@MillerThode2007], which divides $\Delta$NBR by the square root of pre-disturbance NBR. Harvests with greater retention remove less canopy vegetation and therefore produce smaller post-harvest declines in NBR. The magnitude of NBR change follows the gradient of canopy cover removed, being largest in clearcuts and smallest in partial cuts, with residual trees reducing the magnitude of change [@jarronDifferentiationAlternateHarvesting2016]. We therefore treated R$\Delta$NBR as a continuous, inverse proxy for the level of retention, with lower values indicating more retained structure. R$\Delta$NBR reflects the amount of vegetation removed but not the type or spatial arrangement of retention (e.g., dispersed versus aggregated retention; see Section \@ref(moving-forward)).

We filtered harvest areas to ensure that NBR metrics were based on enough reliable pixels. Harvest areas were retained only if at least 20% of pixels within the buffered polygon were unmasked and the largest patch of contiguous unmasked pixels contained at least five 30 m pixels ($\approx$ 0.45 ha). We also excluded harvest areas with an uncertain year of harvest, defined as a standard deviation of the pixel-level LandTrendr year of disturbance $\geq$ 1.5 years, and harvest areas with R$\Delta$NBR > 100%. Because the $-$30 m buffer removed polygons narrower than approximately 60 m, these filters also set an effective minimum harvest size.

Time since harvest was calculated as the number of years between the LandTrendr-detected harvest year and the year of the point count survey.

```{r 4NBRworkflow, fig.cap="Workflow for deriving NBR-based harvest intensity and recovery metrics from the Landsat archive.", out.width="100%", fig.pos="H"}
```

(ref:Cumming2011a) [@Cumming2011a]

(ref:abmi2019HFI) [@abmi2019HFI]

(ref:gorelickGoogleEarthEngine2017) [@gorelickGoogleEarthEngine2017]

In addition to spectral change metrics, we calculated the Euclidean distance between point count locations and the nearest harvest edge using the *sf* package in R [@R-sf]. We also calculated fractional land cover (% cover of habitat types) for the year of the point count, mean canopy height, and the standard deviation of canopy height within a 300 m circular buffer of point count locations using Google Earth Engine [@hermosillaLandCoverClassification2022; @lang2022high]. Model covariates and their definitions can be found in Table \@ref(tab:4covDes).

```{r 4covDes}
```

(ref:lang2022high) [@lang2022high]

(ref:hermosillaLandCoverClassification2022) [@hermosillaLandCoverClassification2022]

(ref:MillerThode2007) [@MillerThode2007]

(ref:nakagawaGeneralSimpleMethod2013) [@nakagawaGeneralSimpleMethod2013]

(ref:Schieck2006) [@Schieck2006]

(ref:Culbert2013) [@Culbert2013]

(ref:Tews2004) [@Tews2004]

\renewcommand{\arraystretch}{2}

## Analyses

We employed mixed-effects regression models to investigate the impact of NBR harvest intensity indices and time since harvest on bird community metrics using the *glmer* function in the *lme4* package [@batesFittingLinearMixedeffects2015]. We used a Poisson generalized linear mixed model with a log link to predict species richness. To predict Shannon diversity, functional divergence, functional evenness, functional richness, and functional dispersion, we employed Gamma generalized linear mixed models with a log link. Continuous covariates were standardized to a mean of 0 and a standard deviation of 1, and standardized sampling effort was included as a fixed covariate in every model.

We evaluated the three hypotheses using an a priori candidate model set, fitted identically for each response variable. Harvest terms defined each hypothesis: time since harvest as a quadratic term (H1); time since harvest plus a linear term for R$\Delta$NBR (H2); and their interaction (H3). Each was combined with every subset of three covariate groups (land cover, vegetation structure, and survey context; Table \@ref(tab:4covDes)), giving 24 models plus a model with sampling effort and random effects only. All models included nested random intercepts for harvest area and survey year, and all models for a given response were fitted to identical observations. Covariates were screened for collinearity before fitting, and only those with pairwise *r* < 0.5 and VIF < 3 were retained; mean canopy height was removed at this step. Thirteen of the 150 fits (11 for functional richness) returned convergence warnings, and their estimates differed among alternative optimizers. All 13 converged when refitted with nAGQ = 0, so they were retained in the candidate set with their original likelihoods (Table \@ref(tab:S7conv)).

Models were ranked by AICc, and Akaike weights were summed for each hypothesis across all 25 models [@burnhamModelSelectionMultimodel2002]. Support for an effect of harvest intensity was summarized as the evidence ratio (ER) of H2 and H3 combined against H1. We describe ER > 2.7 (equivalent to a difference of 2 AICc units) as support, ER between 1 and 2.7 as weak support, and ER < 1 as no support. The interaction was considered supported only where the H3 model improved on the H2 model with the same covariate groups by at least 2 AICc units. As a sensitivity analysis, hypothesis weights were recalculated among the 13 models without vegetation structure (Table \@ref(tab:S5hypTotal)). Marginal and conditional $R^2$ were calculated for all models using the *MuMIn* package [@nakagawaGeneralSimpleMethod2013; @bartonMuMInMultimodelInference2020]. All 25 models for each response are reported in Table \@ref(tab:S1aic).

Hypothesis testing and estimation of recovery trajectories address different questions (Objectives 1 and 2), so we estimated recovery trajectories from a single model specified for all responses: H2 with all three covariate groups. We used the additive form because the interaction model with all covariate groups did not improve on it by 2 or more AICc units for any response, and fitted a common model so that trajectories remained comparable across responses. Sensitivity of recovery estimates was assessed with (i) the corresponding interaction model, (ii) the same additive model without vegetation structure, and (iii) bootstrap-unconditional trajectories (Section \@ref(model-evaluation-and-validation)). Because the estimation model holds vegetation structure at its mean, its trajectories describe effects conditional on post-harvest structure. Fixed-effect coefficients of the estimation model and its interaction alternative are reported in Table \@ref(tab:S2coef).

We also compared R$\Delta$NBR with a conventional categorical metric by refitting the additive model with land cover and survey context covariates, with R$\Delta$NBR replaced by the CAS-FRI disturbance extent class, on harvest areas with a CAS-FRI class. The 96–100% class made up approximately 90% of the classified harvested observations and the 1–25% class contained four harvest areas, so we report this comparison in the supplement only (Table \@ref(tab:S6obj3)).

## Model evaluation and validation

We cross-validated and bootstrapped the estimation model to estimate out-of-sample predictive skill and prediction uncertainty, resampling at the level of the harvest area throughout.

We cross-validated each model over 10 folds of whole harvest areas, so that no harvest area appeared in both the training and test sets. Models were refit on the training folds and used to predict held-out harvest areas from the fixed effects only, since an unsampled harvest area has no estimable random effect. We summarized skill as the Spearman correlation between observed and predicted values, the root-mean-square error, and an out-of-sample $R^2$.

Uncertainty in the recovery trajectories was quantified with a cluster bootstrap (500 replicates) that resampled whole harvest areas. In each replicate, all candidate models were refitted, a single model was selected as the one with the fewest parameters among those within 2 AICc units of the best, and predictions were made across a grid of time since harvest (0–25 yr) and five R$\Delta$NBR classes (midpoints 10–90%). Other covariates, including vegetation structure, and sampling effort were held at their means. Trajectories were summarized from the estimation model, the two sensitivity models, and each replicate's selected model (unconditional trajectories, which incorporate model-selection uncertainty). Observed R$\Delta$NBR in harvest areas ranged from 29.5 to 99.4%, so predictions for the 0–20% class and the lower part of the 20–40% class extrapolate below the observed range. The reference level was the mean prediction at R$\Delta$NBR = 0 averaged across the time grid, with other covariates at their means; reference areas were coded with R$\Delta$NBR and time since harvest of 0. Recovery was defined as the first year a trajectory crossed the reference level.

# Results

## Support for the harvest hypotheses

Support for an effect of harvest intensity differed among responses (Table \@ref(tab:hypSupport)). Models with harvest intensity carried most of the Akaike weight for functional richness (ER = 13.2), functional divergence (ER = 11.4), and species richness (ER = 7.7), weak support for functional evenness (ER = 2.4), and no support for Shannon diversity (ER = 0.56) or functional dispersion (ER = 0.65), for which the time-only hypothesis (H1) had the most weight. The best-supported model for every response included vegetation structure, and the model with sampling effort and random effects only received no weight ($\Delta$AICc $\geq$ 46.0). Marginal $R^2$ of the best-supported models ranged from 0.095 (functional evenness) to 0.268 (richness).

| Response                     | w(H1) | w(H2) | w(H3) | ER~intensity~ | Best-supported model |
| ---------------------------- | ----- | ----- | ----- | ------------- | -------------------- |
| Richness                     | 0.116 | 0.423 | 0.462 | 7.66          | H3 (LC, VS, SP)      |
| Shannon diversity            | 0.643 | 0.298 | 0.059 | 0.56          | H1 (LC, VS, SP)      |
| Functional richness (FRic)   | 0.070 | 0.747 | 0.182 | 13.24         | H2 (LC, VS)          |
| Functional evenness (FEve)   | 0.291 | 0.228 | 0.481 | 2.44          | H3 (VS, SP)          |
| Functional divergence (FDiv) | 0.081 | 0.774 | 0.146 | 11.41         | H2 (LC, VS, SP)      |
| Functional dispersion (FDis) | 0.606 | 0.343 | 0.051 | 0.65          | H1 (LC, VS, SP)      |

Table: (\#tab:hypSupport) Summed Akaike weights (w) of each hypothesis across all 25 candidate models, and the evidence ratio for an effect of harvest intensity (ER~intensity~ = [w(H2) + w(H3)] / w(H1)). Covariate groups in the best-supported model: LC, land cover; VS, vegetation structure; SP, survey context. The model with sampling effort and random effects only had a weight < 0.001 for every response.

The interaction between time since harvest and harvest intensity was not supported under our criterion, although it carried substantial weight for two responses. With all covariate groups included, the interaction model (H3) improved on the additive model (H2) by 0.2 AICc units for richness and 1.1 units for functional evenness, below the 2-unit threshold, and was 2.8 to 3.8 units worse for the other responses. The interaction model was nonetheless the single best-ranked model for richness and functional evenness, with summed weights of 0.46 and 0.48. H3 improved on H2 by at least 2 AICc units in seven comparisons with fewer covariate groups (richness with no covariates or survey context only, and functional evenness with no covariates, land cover only, survey context only, land cover and survey context, or land cover and vegetation structure), all of which were at least 10.0 AICc units below the best-supported model.

Excluding vegetation structure changed the strength of evidence for intensity but not its direction for most responses (Table \@ref(tab:S5hypTotal)). Among models without vegetation structure, support weakened for richness (ER = 1.1), remained for functional richness (ER = 9.1) and functional divergence (ER > 1,000), and remained absent for Shannon diversity (ER = 0.45) and functional dispersion (ER = 0.42). For functional evenness, the interaction model had the most weight among models without vegetation structure (w = 0.89). Adding vegetation structure to the additive model reduced AICc by 4.6 to 31.3 units for every response.

## Recovery to the pre-harvest baseline

Cluster-bootstrap curves from the estimation model estimated the time since harvest at which each diversity metric reached its modelled pre-harvest baseline (Figures \@ref(fig:recovTax) and \@ref(fig:recovFunc)). We report the first crossing of the baseline, irrespective of whether the metric approaches it from above or below (Table \@ref(tab:firstCross)). Richness, functional evenness, and functional dispersion did not remain at baseline thereafter, instead departing to the opposite side before returning late in the 25-year window; where this occurred we also report the second crossing (Table \@ref(tab:secondCross)), and the interval between the two gives the duration of the departure. Shannon diversity at 60–100% intensity and functional richness at 40–60% intensity returned to the baseline only at the end of the window.

| Response                     | 0-20             | 20-40            | 40-60            | 60-80            | 80-100          |
| ---------------------------- | ---------------- | ---------------- | ---------------- | ---------------- | --------------- |
| Richness                     | 10.0 (8.5–11.5)  | 11.5 (9.0–13.5)  | 13.0 (9.0–16.5)  | 15.5 (8.7–18.0)  | —               |
| Shannon diversity            | 9.5 (7.5–11.0)   | 10.0 (6.5–13.0)  | 10.5 (5.0–15.0)  | 11.0 (4.0–18.0)  | 12.0 (3.0–17.0) |
| Functional richness (FRic)   | 12.5 (11.0–14.0) | 15.5 (11.5–18.5) | 21.5 (11.0–23.0) | —                | —               |
| Functional evenness (FEve)   | 1.0 (0.5–16.5)   | 3.0 (0.5–16.5)   | —                | —                | —               |
| Functional divergence (FDiv) | 17.5 (1.5–18.5)  | 20.0 (17.7–22.5) | 22.5 (19.0–24.7) | 24.0 (19.5–25.0) | —               |
| Functional dispersion (FDis) | 7.5 (5.0–9.0)    | 8.0 (4.5–11.5)   | 9.0 (4.0–14.0)   | 10.5 (3.0–14.0)  | 12.0 (2.5–13.0) |

Table: (\#tab:firstCross) Years since harvest at which each diversity metric first crosses its modelled pre-harvest baseline, by R$\Delta$NBR class (%), from the estimation model, with 95% bootstrap percentile intervals. — = the median trajectory did not cross within the 25-year window. The 0–20% class lies below the observed range of R$\Delta$NBR (29.5–99.4%).

| Response                     | 0-20             | 20-40            | 40-60            | 60-80            | 80-100           |
| ---------------------------- | ---------------- | ---------------- | ---------------- | ---------------- | ---------------- |
| Richness                     | —                | 25.0 (20.5–25.0) | 23.0 (18.5–25.0) | 20.5 (18.5–25.0) | —                |
| Shannon diversity            | —                | —                | —                | 25.0 (19.0–25.0) | 24.5 (18.5–25.0) |
| Functional richness (FRic)   | —                | —                | 25.0 (21.7–24.5) | —                | —                |
| Functional evenness (FEve)   | 16.0 (15.0–19.0) | 14.0 (10.5–17.0) | —                | —                | —                |
| Functional dispersion (FDis) | 22.0 (20.0–24.0) | 21.0 (19.0–23.5) | 20.0 (16.5–23.3) | 18.5 (16.0–23.5) | 17.0 (15.5–24.0) |

Table: (\#tab:secondCross) Second baseline crossing (years since harvest) by response and R$\Delta$NBR class, from the estimation model; — = no second crossing within the 25-year window. Functional divergence had no second crossing in any class. Crossings at 24.5–25.0 years mark median curves that return to the baseline only at the end of the window; their intervals come from the replicates that crossed.

```{r recovTax, fig.cap="Modelled taxonomic diversity over time since harvest by R$\\Delta$NBR class: (a) species richness, (b) Shannon diversity. Trajectories are from the additive model with all covariate groups, with vegetation structure held at its mean. Coloured lines are median predictions with 95\\% bootstrap intervals (shading). The dashed horizontal line and grey band give the modelled pre-harvest baseline and its 95\\% interval. Dotted verticals mark the year each curve first crosses the baseline; classes without a vertical did not cross within the 25-year window. Harvest intensity was not supported for Shannon diversity, and its five class curves lie close together.", out.width="100%", fig.pos="H"}
knitr::include_graphics("../3_output/cjfm_revisions/v2/figures/manuscript_m3f/recovery_curves_taxonomic_H2_LC_VS_SP_m3f_2026-10-24.png")
```

```{r recovFunc, fig.cap="Modelled functional diversity over time since harvest by R$\\Delta$NBR class: (a) functional richness (FRic), (b) functional evenness (FEve), (c) functional divergence (FDiv), (d) functional dispersion (FDis). Trajectories are from the additive model with all covariate groups, with vegetation structure held at its mean. Coloured lines are median predictions with 95\\% bootstrap intervals (shading). The dashed horizontal line and grey band give the modelled pre-harvest baseline and its 95\\% interval. Dotted verticals mark the year each curve first crosses the baseline; classes without a vertical did not cross within the 25-year window. Support for harvest intensity was weak for (b) and absent for (d), in which the five class curves lie close together.", out.width="100%", fig.pos="H"}
knitr::include_graphics("../3_output/cjfm_revisions/v2/figures/manuscript_m3f/recovery_curves_functional_H2_LC_VS_SP_m3f_2026-10-24.png")
```

Recovery estimates were similar across modelling approaches for functional divergence and functional richness, which reached reference levels later at higher intensity in every approach, and less so for richness, Shannon diversity, functional dispersion, and functional evenness (Table \@ref(tab:S3sens)). The increase in crossing year with intensity for Shannon diversity (9.5 to 12.0 years) and functional dispersion (7.5 to 12.0 years) in the estimation model was small or absent in the other approaches (Shannon diversity, 7.5 to 10.0 years; functional dispersion, 6.5 to 8.5 years). For richness, crossing years ranged from 9.0 to 10.5 years without vegetation structure, and increased with intensity from 9.0 to 17.5 years in the unconditional trajectories (no crossing at 80–100%) and from 7.5 to 21.5 years in the interaction model (no crossing at 60–80%). Functional evenness was the most sensitive: the interaction model and the unconditional trajectories reached its baseline in classes up to 80% intensity at 15.5 to 23.5 years, whereas the estimation model did so only below 40%.

## Species diversity

Species richness was negatively associated with the percentage of shrub and coniferous cover, latitude, and the distance to the nearest harvest edge, and positively associated with fractional water and herb cover. Richness followed a hump-shaped response to time since harvest, peaking at approximately 17 to 18.5 years, and was lower at higher harvest intensity throughout the window. Richness reached its modelled pre-harvest baseline at a median of 10.0 years at 0–20% R$\Delta$NBR, increasing to 15.5 years at 60–80%; at 80–100% the median curve peaked just below the baseline, which was not reached in 58% of bootstrap replicates. Bootstrap intervals for the crossing years overlapped among classes. At 20–80% intensity, richness exceeded baseline levels for 5.0 to 13.5 years before returning to them at 20.5 to 25.0 years, and at 0–20% it remained above baseline to the end of the window.

Harvest intensity was negatively associated with richness, but the effect was small and its bootstrap interval included zero (*b* = -0.040, SE = 0.018, *p* = 0.031; bootstrap 95% CI -0.081 to 0.004), corresponding to approximately 1.3% fewer species per 10-point increase in R$\Delta$NBR. Among the harvest and habitat terms, the linear term for time since harvest had the largest standardized coefficient (*b* = 0.202, SE = 0.025, *p* < 0.001), followed by fractional cover of water (*b* = 0.085, SE = 0.008, *p* < 0.001), the quadratic term for time since harvest (*b* = -0.073, SE = 0.014, *p* < 0.001), and herb cover (*b* = 0.068, SE = 0.013, *p* < 0.001).

Shannon diversity index decreased with the percentage of exposed barren land and coniferous cover and the distance to the nearest harvest edge, and increased with fractional cover of water and herbs; associations with shrub cover and the standard deviation of canopy height were weak (*p* $\geq$ 0.11). Harvest intensity was not supported for Shannon diversity (ER = 0.56; *b* = -0.012, SE = 0.017; bootstrap 95% CI -0.043 to 0.021). Shannon diversity followed a hump-shaped response to time since harvest, peaking at approximately 17.5 to 18.5 years, and differed little among intensity classes. It reached its modelled pre-harvest baseline at 9.5 to 12.0 years in all classes and remained above it for the rest of the window below 60% intensity.

The linear term for time since harvest had the largest standardized coefficient for Shannon diversity (*b* = 0.109, SE = 0.025, *p* < 0.001), followed by the proportion of exposed barren land (*b* = -0.041, SE = 0.008, *p* < 0.001), the quadratic term for time since harvest (*b* = -0.038, SE = 0.014, *p* < 0.01), and the proportion of water (*b* = 0.037, SE = 0.004, *p* < 0.001).

## Functional diversity

Functional richness had a negative response to shrub and coniferous cover and a positive response to fractional cover of water, herbs, and mixedwood. Harvest intensity was supported for functional richness (ER = 13.2; *b* = -0.105, SE = 0.047, *p* = 0.024; bootstrap 95% CI -0.209 to -0.003), corresponding to approximately 3.5% lower functional richness per 10-point increase in R$\Delta$NBR. Functional richness increased with time since harvest and levelled off after approximately 20 years, and was lower at higher harvest intensity throughout the window. It reached the modelled pre-harvest baseline at medians of 12.5, 15.5, and 21.5 years at 0–20, 20–40, and 40–60% intensity. At 60–100% intensity the median curves remained below the baseline, which was not reached in 66–79% of replicates. Convergence warnings affected 42% of bootstrap fits of the estimation model for functional richness, so these estimates are less certain than those for other responses.

Among the predictors, the linear term of time since harvest had the largest standardized coefficient for functional richness (*b* = 0.297, SE = 0.065, *p* < 0.001), followed by shrub cover (*b* = -0.141, SE = 0.031, *p* < 0.001), fractional cover of water (*b* = 0.128, SE = 0.017, *p* < 0.001), and R$\Delta$NBR.

Functional divergence increased with R$\Delta$NBR, herb cover, and fractional water cover, and decreased with the distance to the nearest harvest edge. Harvest intensity was supported for functional divergence (ER = 11.4; *b* = 0.017, SE = 0.007, *p* = 0.011; bootstrap 95% CI 0.007 to 0.028). Functional divergence was above the baseline at the start of the window in all intensity classes, was higher at higher intensity throughout, and declined toward the baseline after approximately 5 years. It reached the baseline at a median of 17.5 years at 0–20% intensity, 20.0 years at 20–40%, and 22.5 to 24.0 years at 40–80%; at 80–100% it remained above the baseline at 25 years, with no crossing in 61% of replicates. The crossing interval for the 0–20% class did not overlap those for classes above 40%. Functional divergence was the only metric that did not subsequently depart from the baseline.

Herb cover had the largest standardized coefficient for functional divergence (*b* = 0.024, SE = 0.004, *p* < 0.001), followed by the distance to the nearest harvest edge (*b* = -0.020, SE = 0.002, *p* < 0.001), R$\Delta$NBR, and the quadratic term of time since harvest (*b* = -0.011, SE = 0.006, *p* = 0.056).

Functional dispersion was negatively associated with coniferous cover, exposed barren land, and the distance to the nearest harvest edge, and positively associated with fractional water and herb cover. Harvest intensity was not supported for functional dispersion (ER = 0.65; *b* = -0.012, SE = 0.012; bootstrap 95% CI -0.032 to 0.010), and the five intensity classes lay close together. Functional dispersion followed a hump-shaped response to time since harvest, peaking at approximately 14 years. It reached the modelled pre-harvest baseline at 7.5 to 12.0 years in all classes, exceeded baseline levels for 5.0 to 14.5 years, and returned at 17.0 to 22.0 years, ending the window below reference levels. Differences in crossing years among classes were small relative to their intervals.

The linear term of time since harvest had the largest standardized coefficient for functional dispersion (*b* = 0.074, SE = 0.017, *p* < 0.001), followed by the quadratic term of time since harvest (*b* = -0.038, SE = 0.010, *p* < 0.001), herb cover (*b* = 0.022, SE = 0.007, *p* < 0.01), and coniferous cover (*b* = -0.022, SE = 0.008, *p* < 0.01).

Functional evenness decreased with herb cover and increased with latitude and the distance to the nearest harvest edge; associations with water, shrubs, and the standard deviation of canopy height were weak (*p* $\geq$ 0.14). Support for an effect of harvest intensity was weak (ER = 2.4; *b* = -0.010, SE = 0.008, *p* = 0.21; bootstrap 95% CI -0.023 to 0.003), and neither time since harvest term differed from zero (*p* $\geq$ 0.066). Functional evenness rose slightly to a peak at approximately 8 years and then declined, and was lower at higher intensity throughout. At 0–20% intensity it was at the baseline from the start of the window and fell below it at 16.0 years; at 20–40% it reached the baseline at 3.0 years and fell below it at 14.0 years. Above 40% intensity the median curves remained below the baseline throughout, which was not reached in 48–71% of replicates. All classes ended the window below reference levels.

Latitude had the largest standardized coefficient for functional evenness (*b* = 0.020, SE = 0.005, *p* < 0.001), followed by herb cover (*b* = -0.017, SE = 0.005, *p* < 0.001) and the distance to the nearest harvest edge (*b* = 0.006, SE = 0.002, *p* < 0.05).

## Validation

Out-of-sample skill of the estimation model was assessed by grouped 10-fold cross-validation, with whole harvest areas assigned to folds so that no harvest area was split between training and test sets. Out-of-sample $R^2$ ranged from 0.043 (functional richness, FRic) to 0.336 (richness), and Spearman rank correlations between observed and predicted values from 0.31 to 0.61 (Table \@ref(tab:cvPerf)).

| Response                     | Spearman | RMSE  | $R^2$ |
| ---------------------------- | -------- | ----- | ------ |
| Richness                     | 0.611    | 2.944 | 0.336  |
| Shannon diversity            | 0.507    | 0.391 | 0.213  |
| Functional richness (FRic)   | 0.419    | 0.016 | 0.043  |
| Functional evenness (FEve)   | 0.353    | 0.091 | 0.103  |
| Functional divergence (FDiv) | 0.403    | 0.088 | 0.123  |
| Functional dispersion (FDis) | 0.309    | 0.014 | 0.091  |

Table: (\#tab:cvPerf) Grouped cross-validation performance of the estimation model by response. $R^2$ is the out-of-sample coefficient of determination.

# Discussion

Lower-intensity harvests, which retain more vegetation, departed less from reference conditions for some but not all measures of bird diversity. Holding post-harvest vegetation structure constant, harvest intensity was supported for functional richness, functional divergence, and species richness, weakly supported for functional evenness, and not supported for Shannon diversity or functional dispersion, which changed with time since harvest alone. Where intensity was supported, its effects were small relative to those of time since harvest and fractional cover of water and low-lying vegetation, and median recovery times to reference conditions were longer at higher intensity. That ordering was clearest for functional divergence, which returned to reference levels 5.0 years later at 40–60% than at 0–20% intensity, with non-overlapping intervals. For richness and functional richness, the median crossing year increased with intensity, by 5.5 years between the lowest and the 60–80% class and by 9.0 years between the lowest and the 40–60% class, and the highest-intensity classes did not reach reference levels in most replicates, but crossing intervals overlapped. Shannon diversity and functional dispersion reached reference levels within approximately 12 years at all harvest intensities, whereas functional evenness did not reach them above 40% intensity.

## The influence of harvest intensity on diversity

Our results suggest that lower harvest intensity (i.e., magnitude of spectral change) is associated with higher species richness in post-harvest stands, although the estimated effect was small. We found that both richness and Shannon diversity followed a hump-shaped response to time since harvest, peaking at approximately 17 to 18.5 years. Richness was lower at higher harvest intensity throughout the window, so the median curves for higher-intensity harvests reached the reference level later and, at 80–100% intensity, not within 25 years. Harvest intensity was not supported for Shannon diversity, which reached reference levels at approximately 9.5 to 12 years at all intensities. Harvest intensity was therefore associated with richness but not with Shannon diversity, which may indicate increased evenness in the distribution of species abundances post-harvest [@hill1973diversity].

Median recovery times for species richness increased with harvest intensity. Median richness reached reference levels at 10.0 to 11.5 years at intensities below 40% and at 13.0 to 15.5 years at 40–80%, but did not reach them within the 25-year window at 80–100% intensity; the lowest class, however, lies below the observed range of harvest intensity. Shannon diversity reached reference levels at 9.5 to 12.0 years at all harvest intensities and, below 60% intensity, remained above them for the rest of the 25-year time window.

Our findings are consistent with studies that have reported a decrease in species richness following harvests and higher levels of richness in areas with high retention compared to clear-cuts [@priceLongtermResponseForest2020; @odsenBorealSongbirdsVariable2018; @FedrowitzKoricheva2014]. This is likely due to harvest residuals increasing the horizontal and vertical vegetation heterogeneity of regenerating stands. Increases in vegetation heterogeneity can expand the niche space, leading to higher bird species richness [@TewsBrose2004; @Culbert2013].

Functional diversity indices differed in their responses to harvest intensity and time since harvest. Functional richness increased steadily with time since harvest, reaching the functional trait space of unharvested reference areas at approximately 12.5 to 21.5 years at intensities below 60%, and levelled off after approximately 20 years. At higher intensities functional richness remained below reference levels throughout the window, and harvest intensity was supported for this metric, with an interval that excluded zero. Lower harvest intensity therefore appears to help maintain the size of the functional trait space. Given the low out-of-sample skill and unstable fits of the functional richness model, we interpret this pattern as indicative rather than definitive.

Functional evenness, the regularity of the abundance distribution of species with different traits [@villegerNewMultidimensionalFunctional2008], was below reference levels for most of the window at all but the lowest harvest intensities, and all intensity classes ended the window below reference levels. This depression is consistent with increased dominance of cavity-nesting birds and birds that nest and forage in shrubs, as new recruits establish in open stands [@Schieck2006], and with the reductions in functional evenness reported by Leaver et al. [-@leaver2019response] and Edwards et al. [-@edwards2013impacts] following timber harvests. Support for an effect of harvest intensity on functional evenness was weak and depended on model form, because the interaction model carried the most weight, so the lower evenness at higher intensities should be interpreted with caution.

Functional divergence was elevated relative to reference levels early in the observed window. Functional divergence refers to the extent to which the distribution of individual species abundances maximizes differences between functional traits [@masonFunctionalRichnessFunctional2005]. We found that harvest intensity had a positive linear relationship with functional divergence, consistent with the increased dominance of a few functionally distinct species at higher harvest intensities. Functional divergence then declined across all harvest intensities after approximately 5 years, reaching reference levels at 17.5 years at the lowest intensity class and at 22.5 to 24.0 years at 40–80%. At 80–100% intensity it remained above reference levels at 25 years in most bootstrap replicates.

Functional dispersion, a measure of community heterogeneity that estimates the mean distance of species to the centroid of all species in the functional trait space [@laliberteDistancebasedFrameworkMeasuring2010], followed a hump-shaped response to time since harvest and was not associated with harvest intensity. It reached reference levels at approximately 7.5 to 12 years at all intensities, peaked at approximately 14 years, and declined back below reference by 17 to 22 years. The elevation of functional heterogeneity between approximately 8 and 20 years post-harvest could be associated with the establishment of early-seral specialists, as also noted by Swanson et al. [-@swanson2011forgotten]. Functional dispersion had low out-of-sample skill ($R^2$ = 0.09), and we therefore interpret its trajectory as indicative rather than definitive.

## Convergence with reference areas

The differential response of community metrics to harvest intensity suggests that minimum retention recommendations, which represent a direct and actionable response to degradation risk, may depend on which metrics are used to define recovery and on the timeline over which it is assessed. Harvest intensity had its strongest influence on recovery for functional divergence, which returned to reference levels at 17.5 years at the lowest intensity class and at 22.5 years or later above 40%. For richness and functional richness, median recovery times increased with intensity (richness, 10.0 to 15.5 years below 80%; functional richness, 12.5 to 21.5 years below 60%), and the highest-intensity classes did not reach reference levels within 25 years, but intervals overlapped among classes. Shannon diversity and functional dispersion reached reference levels within approximately 12 years irrespective of harvest intensity. Functional evenness did not reach reference levels above 40% intensity, although support for an intensity effect on this metric was weak. Among the metrics assessed, functional divergence was the slowest to recover. Our findings are broadly consistent with forestry research showing that retention can reduce community change and accelerate post-harvest recovery [@gustafssonTreeRetentionConservation2010; @odsenBorealSongbirdsVariable2018].

## Moving forward

Our research suggests that spectral measures of disturbance derived from Landsat Time Series (LTS) data, particularly the proportional loss of NBR between pre- and post-disturbance forests, can help predict harvest-related change in some bird community metrics, notably functional richness and divergence. These measures are continuous and repeatable, unlike common harvest intensity metrics from ground-based stem volume and canopy cover measurements or photo-interpretation of canopy cover, which are often temporally and spatially limited [@bartelsTrendsPostdisturbanceRecovery2016; @whiteConfirmationPostharvestSpectral2018]. We could not compare the two formally, however, because the CAS-FRI classes available for our harvest areas were dominated by the 96–100% class (Table \@ref(tab:S6obj3)).

However, while $\Delta$NBR is a useful measure of harvest intensity, it does not distinguish between the various silvicultural treatments present in the landscape, nor does it on its own separate the harvest signal from other co-occurring drivers of forest change. On its own, therefore, $\Delta$NBR is best interpreted as a measure of harvest disturbance rather than of degradation; it is the pairing of this spectral signal with biodiversity indicators, such as the taxonomic and functional diversity metrics used here, that begins to capture the biodiversity-relevant change central to assessing degradation. Furthermore, spectral saturation may limit the ability of $\Delta$NBR to detect subtle differences between high-intensity disturbances [@allen2008assessing]. Our study included a variety of treatments, such as understory protection, structural retention, dispersed single-tree retention, and aggregated retention, but we could not differentiate between these treatments when estimating harvest intensity. This is a common limitation in retention studies [@gustafssonTreeRetentionConservation2010]. Because of its 30m resolution, Landsat alone is insufficient to overcome this challenge. At this resolution, it is hard to identify dispersed residual trees and make precise measurements related to the shape and spatial arrangement of residual patches. However, canopy closure and the availability of large trees are closely linked to percent retention and may compensate for the lack of differentiation between treatments [@VANDERWEL2007]. Our recovery trajectories also hold post-harvest vegetation structure at its mean, so they describe the effect of harvest intensity conditional on structure. Because harvest intensity itself shapes structure, these conditional effects may differ from the total effect of harvesting. In our data, the intensity effect on richness was stronger when structure was held constant (*b* = -0.040 with structure vs. -0.008 without; Table \@ref(tab:S4intensity)), the effect on functional richness was similar (-0.105 vs. -0.103), and the effects on functional divergence (0.017 vs. 0.031) and functional evenness (-0.010 vs. -0.019) were weaker. This suggests that the herb and shrub cover that develops after harvest offsets part of the direct effect of harvest intensity on richness, and carries part of its effect on functional divergence and evenness.

Nevertheless, distinguishing between treatments in future research could inform managers about the optimum density and spatial configuration of retained vegetation. For example, aggregated retention may create different habitat conditions than dispersed single tree retention, influencing tree mortality, edge habitat, vegetation heterogeneity, microclimate, which may in turn affect the persistence of mature forest and early-successional bird species [@CurzonKern2020; @VANDERWEL2007; @priceLongtermResponseForest2020; @FedrowitzKoricheva2014; @venierBenefitsAggregateGreen2015]. Responses to harvest intensity may also vary between Natural Regions, which differ in forest composition and, therefore, in post-harvest successional trajectories. Because region was not included as a model term and most harvest areas were in the Boreal (Table \@ref(tab:designTable)), we could not test this, and responses in the Foothills may be less well represented.

Retention forestry should aim to provide suitable conditions for a range of species representing different functional guilds [@gustafssonRetentionForestryMaintain2012]. Taxonomic and functional diversity models can be useful for detecting broad patterns and informing forestry management strategies that benefit multiple species simultaneously [@lindenmayerComplementaritySinglespeciesEcosystemoriented2007]. However, for managing specific taxa, single-species models are often needed to understand the mechanisms driving changes in abundance. Even species with similar functional traits may have unique response patterns to stand age and harvest intensity [@akreshMetaanalysisEffectsTree2021]. To gain a more comprehensive understanding of the impact of forestry on birds, future research could take a combined approach that incorporates both single-species and functional diversity response variables.

To better address the needs of forestry managers, future research should also target specific federally listed species at risk or those representative of important functional guilds. Furthermore, comparing natural disturbance regimes like fire with retention forestry is crucial to understanding whether the variability of post-harvest bird communities falls within natural bounds.

# Conclusion

Conserving boreal birds requires understanding how forestry affects their populations. Our study used an annual time series of Landsat normalized burn ratio to measure forest harvest intensity and assess its impact on the functional and taxonomic diversity of birds in recovering harvest areas. While previous studies have used categorical harvest intensity metrics to assess retention effects on bird communities, ours is the first to use continuous spectral measures. Our findings indicate that lower-intensity harvests, which retain more vegetation, are associated with smaller departures from reference conditions for functional richness, functional divergence, and species richness, but not for Shannon diversity or functional dispersion, and that including functional indices as response variables provides a more comprehensive understanding of community response than taxonomic diversity alone [@mouillotFunctionalApproachReveals2013]. We also demonstrated the value of LandTrendr, a cloud-based change detection algorithm, for assessing harvest intensity and recovery in boreal forests: the resulting Landsat change metrics are a scalable, repeatable indicator that, paired with community functional indices, can track the decline and recovery of bird taxonomic and functional diversity following harvest. These tools can guide retention targets that help limit forest degradation and support the post-harvest recovery of bird communities.

\pagebreak

# References {-}

<div id="refs"></div>

\pagebreak

# Appendix: Supplementary tables {-}

\renewcommand{\thetable}{S\arabic{table}}

\setcounter{table}{0}

\renewcommand{\arraystretch}{1}

```{r appendixSetup, include=FALSE}
# Supplementary tables and figures come from the v2 (Boreal and
# Foothills) m3f run of 1_code/cjfm_revisions/apriori_models_pipeline.R. Until a file
# exists, its table prints a one-row placeholder (and its figure a
# note) so the appendix still knits and S-numbering stays fixed.
app_dir <- "../3_output/cjfm_revisions/v2/tables/manuscript_m3f"
app_fig_dir <- "../3_output/cjfm_revisions/v2/figures/manuscript_m3f"

# Most recent m3f table for a file stem, or NULL if not yet written.
read_app <- function(stem) {
  f <- list.files(
    app_dir,
    pattern = paste0("^", stem, "_m3f_.*\\.csv$"),
    full.names = TRUE
  )
  if (!length(f)) return(NULL)
  read.csv(
    sort(f, decreasing = TRUE)[1],
    check.names = FALSE,
    stringsAsFactors = FALSE,
    fileEncoding = "UTF-8"
  )
}
# Most recent m3f figure matching a pattern, or NULL.
find_fig <- function(pattern) {
  f <- list.files(app_fig_dir, pattern = pattern, full.names = TRUE)
  if (!length(f)) NULL else sort(f, decreasing = TRUE)[1]
}
pending_tab <- function(caption) {
  kable(
    data.frame(Status = "Pending the m3f pipeline run"),
    "latex", booktabs = TRUE, caption = caption
  )
}

# LaTeX-safe display text: escape underscores, percent signs and
# ampersands, and typeset the intensity metric and products.
tex <- function(x) {
  x <- gsub("([_%&])", "\\\\\\1", x)
  x <- gsub("RΔNBR|RdNBR|dNBR\\\\_perc", "R$\\\\Delta$NBR", x)
  gsub(" × ", " $\\times$ ", x, fixed = TRUE)
}
# Round numeric columns and make text columns LaTeX-safe.
tidy_tab <- function(d, digits = 3) {
  d[] <- lapply(d, function(col) {
    if (is.numeric(col)) round(col, digits) else tex(col)
  })
  names(d) <- tex(names(d))
  d
}
# Short response codes so repeated label columns fit the page.
rlab <- c(
  "Richness" = "Richness", "Taxonomic richness" = "Richness",
  "Shannon diversity" = "Shannon",
  "Functional richness (FRic)" = "FRic",
  "Functional evenness (FEve)" = "FEve",
  "Functional divergence (FDiv)" = "FDiv",
  "Functional dispersion (FDis)" = "FDis"
)
short_resp <- function(x) ifelse(x %in% names(rlab), rlab[x], x)
# Harvest terms of each hypothesis, for the candidate-set table.
render_harvest <- function(h) {
  t2 <- "T + T\\textsuperscript{2}"
  unname(c(
    H1 = t2,
    H2 = paste0(t2, " + R$\\Delta$NBR"),
    H3 = paste0("(", t2, ") $\\times$ R$\\Delta$NBR"),
    M0 = "--"
  )[h])
}
# Coefficient names: time terms, intensity, effort and products.
render_term <- function(x) {
  x <- gsub("ss_dst_timelag_nbr^2", "T\\textsuperscript{2}", x,
            fixed = TRUE)
  x <- gsub("ss_dst_timelag_nbr", "T", x, fixed = TRUE)
  x <- gsub("^si_z$", "Sampling effort", x)
  tex(x)
}
```

```{r S1aic}
s1 <- read_app("candidate_sets_all")
cap_s1 <- "All 25 candidate models for each response, ranked by AICc, with degrees of freedom (df), $\\Delta$AICc, Akaike weight, and marginal ($R^2_m$) and conditional ($R^2_c$) $R^2$. Harvest terms: T, time since harvest; T\\textsuperscript{2}, its quadratic term. Covariate groups: LC, land cover; VS, vegetation structure; SP, survey context."
if (is.null(s1)) {
  pending_tab(cap_s1)
} else {
  s1 <- data.frame(
    Response = short_resp(s1$Response),
    Harvest = render_harvest(s1$Hypothesis),
    Groups = gsub("_", ", ", sub("^none$", "--", s1[["Covariate groups"]])),
    VS = ifelse(grepl("VS", s1[["Covariate groups"]]), "Yes", "No"),
    df = s1$df,
    AICc = round(s1$AICc, 1),
    dAICc = round(s1[["dAICc (all 25)"]], 2),
    Weight = round(s1$Weight, 3),
    R2m = round(s1$R2m, 3),
    R2c = round(s1$R2c, 3)
  )
  kable(
    s1, "latex", booktabs = TRUE, longtable = TRUE, escape = FALSE,
    row.names = FALSE,
    col.names = c("Response", "Harvest terms", "Covariate groups",
                  "VS", "df", "AICc", "$\\Delta$AICc", "Weight",
                  "$R^2_m$", "$R^2_c$"),
    caption = cap_s1
  ) %>%
    kable_styling(latex_options = c("repeat_header"), font_size = 7,
                  repeat_header_method = "replace",
                  repeat_header_text = "\\textit{(continued)}")
}
```

```{r S2coef}
s2 <- read_app("coefficients_estimation")
cap_s2 <- "Fixed-effect coefficients of the estimation model (additive, H2, with all covariate groups) and its interaction alternative (H3) for each response, with standard errors (SE), Wald 95\\% confidence intervals, and bootstrap 95\\% percentile intervals. Continuous predictors are standardized. T, time since harvest."
if (is.null(s2)) {
  pending_tab(cap_s2)
} else {
  s2 <- data.frame(
    Response = short_resp(s2$Response),
    Model = ifelse(grepl("^H3", s2$Model), "H3", "H2"),
    Term = render_term(s2$Term),
    Estimate = round(s2$estimate, 3),
    SE = round(s2$se, 3),
    Wald = sprintf("%.3f to %.3f", s2$wald_lwr, s2$wald_upr),
    Boot = sprintf("%.3f to %.3f", s2$boot_lwr, s2$boot_upr)
  )
  kable(
    s2, "latex", booktabs = TRUE, longtable = TRUE, escape = FALSE,
    row.names = FALSE,
    col.names = c("Response", "Model", "Term", "Estimate", "SE",
                  "Wald 95\\% CI", "Bootstrap 95\\% CI"),
    caption = cap_s2
  ) %>%
    kable_styling(latex_options = c("repeat_header"), font_size = 7,
                  repeat_header_method = "replace",
                  repeat_header_text = "\\textit{(continued)}")
}
```

```{r S3sens}
s3 <- read_app("recovery_years_sensitivity")
cap_s3 <- "First and second baseline crossings (years since harvest, with 95\\% bootstrap intervals) by R$\\Delta$NBR class from the estimation model and the three sensitivity approaches: the interaction model, the additive model without vegetation structure, and unconditional trajectories from each replicate's selected model."
if (is.null(s3)) {
  pending_tab(cap_s3)
} else {
  kable(
    tidy_tab(s3), "latex", booktabs = TRUE, longtable = TRUE,
    escape = FALSE, row.names = FALSE, caption = cap_s3
  ) %>%
    kable_styling(latex_options = c("repeat_header"), font_size = 7,
                  repeat_header_method = "replace",
                  repeat_header_text = "\\textit{(continued)}")
}
```

```{r S4intensity}
s4 <- read_app("intensity_effect_with_without_VS")
cap_s4 <- "Coefficient of R$\\Delta$NBR in the additive model with and without vegetation structure, with bootstrap 95\\% intervals, and the change in AICc and marginal $R^2$ from adding vegetation structure."
if (is.null(s4)) {
  pending_tab(cap_s4)
} else {
  kable(
    tidy_tab(s4), "latex", booktabs = TRUE, escape = FALSE,
    row.names = FALSE, caption = cap_s4
  ) %>%
    kable_styling(latex_options = c("scale_down", "hold_position"),
                  font_size = 7)
}
```

```{r S5hypTotal}
s5 <- read_app("hypothesis_weights_total")
cap_s5 <- "Hypothesis support among the 13 candidate models without vegetation structure: best model per hypothesis, $\\Delta$AICc, summed Akaike weight, marginal $R^2$ of the best model, and the evidence ratio for an effect of harvest intensity."
if (is.null(s5)) {
  pending_tab(cap_s5)
} else {
  kable(
    tidy_tab(s5), "latex", booktabs = TRUE, longtable = TRUE,
    escape = FALSE, row.names = FALSE, caption = cap_s5
  ) %>%
    kable_styling(latex_options = c("repeat_header"), font_size = 7,
                  repeat_header_method = "replace",
                  repeat_header_text = "\\textit{(continued)}")
}
```

```{r S6obj3}
s6 <- read_app("obj3_comparison")
cap_s6 <- "Comparison of R$\\Delta$NBR with the CAS-FRI disturbance extent class on harvest areas with a CAS-FRI class: the time-only model (H1), the additive model with R$\\Delta$NBR (H2), and the additive model with the CAS-FRI class in place of R$\\Delta$NBR. The 96--100\\% class made up approximately 90\\% of the classified harvested observations."
if (is.null(s6)) {
  pending_tab(cap_s6)
} else {
  kable(
    tidy_tab(s6), "latex", booktabs = TRUE, escape = FALSE,
    row.names = FALSE, caption = cap_s6
  ) %>%
    kable_styling(latex_options = c("scale_down", "hold_position"),
                  font_size = 7)
}
```

```{r S7conv}
s7 <- read_app("convergence_check")
cap_s7 <- "Convergence check of the full-data fits that returned convergence warnings: log-likelihood and maximum relative difference in fixed effects under each alternative optimizer, and the verdict applied."
if (is.null(s7)) {
  pending_tab(cap_s7)
} else {
  # Drop the optimizer message text, which overruns the page.
  s7 <- s7[, setdiff(names(s7), c("message", "Message"))]
  kable(
    tidy_tab(s7), "latex", booktabs = TRUE, longtable = TRUE,
    escape = FALSE, row.names = FALSE, caption = cap_s7
  ) %>%
    kable_styling(latex_options = c("repeat_header"), font_size = 7,
                  repeat_header_method = "replace",
                  repeat_header_text = "\\textit{(continued)}")
}
```

\renewcommand{\thetable}{\arabic{table}}

\renewcommand{\thefigure}{S\arabic{figure}}

\setcounter{figure}{0}

```{r S1figH3, results="asis", fig.cap="Recovery curves from the interaction model (H3) with all covariate groups, by R$\\Delta$NBR class, with vegetation structure held at its mean. Layout and symbols as in Figures \\ref{fig:recovTax} and \\ref{fig:recovFunc}.", out.width="100%", fig.pos="H"}
f <- find_fig("^recovery_curves_all_.*H3.*\\.png$")
if (is.null(f)) {
  cat("\\textit{Supplementary figure (interaction-model curves) pending the m3f pipeline run.}\n")
} else {
  knitr::include_graphics(f)
}
```

```{r S2figTotal, results="asis", fig.cap="Recovery curves from the additive model without vegetation structure, by R$\\Delta$NBR class. Layout and symbols as in Figures \\ref{fig:recovTax} and \\ref{fig:recovFunc}.", out.width="100%", fig.pos="H"}
f <- find_fig("^recovery_curves_all_.*total.*\\.png$")
if (is.null(f)) {
  cat("\\textit{Supplementary figure (curves without vegetation structure) pending the m3f pipeline run.}\n")
} else {
  knitr::include_graphics(f)
}
```

\renewcommand{\thefigure}{\arabic{figure}}

\pagebreak
