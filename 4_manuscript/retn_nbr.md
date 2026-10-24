---
title: retn_nbr
date: 2024-11-12
date_modified: 2026-10-19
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

Forest harvesting is a dominant pressure in the boreal and can contribute to forest degradation, yet its effects on bird communities are difficult to measure consistently across broad areas. Remote sensing offers one solution: continuous measures of harvest intensity and recovery can be derived from the Normalized Burn Ratio (NBR), a spectral index calculated from publicly available satellite imagery. We combined these satellite-derived measures with bird point count data from human observers and autonomous recording units, and mixed-effects regression models, to evaluate the impact of variable retention forestry on the taxonomic and functional diversity of birds, relative to unharvested mature forest reference areas. Our findings suggest that spectral measures of harvest intensity, post-harvest recovery time, and fractional land cover variables related to low-lying vegetation and water are key predictors of post-harvest bird communities, and that harvest residuals can alleviate the effects of forest harvesting on bird communities over time. Across harvest intensities, taxonomic richness, functional richness, functional dispersion, and functional evenness recovered to unharvested levels in less than 25 years post-harvest. We demonstrate that metrics derived from a time series of NBR are a promising alternative to conventional categorical harvest intensity metrics from classified land cover maps.

# Introduction

Canada's boreal region contains large intact forest spanning over 270 million hectares, providing critical breeding habitat and stopover sites for North American bird species that migrate to the tropics during winter months [@Blancher2005; @NaturalResourcesCanada2017]. Almost half of all bird species in North America rely on this region for food, shelter, and nesting sites [@wells2014boreal]. However, forestry and energy exploration have altered the composition, structure, and age distribution of boreal forests, altering bird communities and populations [@Brandt2013; @Venier2014]. Therefore, understanding the impact of forestry activities on bird communities is crucial for the conservation of migratory birds in boreal forests.

However, forestry practices change bird habitat by altering the structure, composition, spatial pattern, and age distribution of forests [@kuuluvainenYoungOldForest2018a; @Hobson1999; @Venier2014; @Schieck2006]. These changes affect the availability of food, shelter, and nesting resources for birds and, given species-specific habitat preferences, can alter the composition of bird communities. The magnitude and duration of these effects may also vary among forest cover types. Coniferous, deciduous, and mixedwood stands support partly distinct bird communities and follow different post-harvest successional trajectories [citation needed], so similar harvest intensities may produce different community responses depending on pre-harvest forest composition. Therefore, understanding the impact of forestry activities on bird communities is crucial for the conservation of migratory birds in boreal forests.

Where such human-driven changes reduce a forest's ecological function or capacity to provide ecosystem services, they constitute forest degradation, a global concern that has prompted international calls for improved measurement [@venierMeasuringRespondingForest2025]. However, whether a given harvest constitutes degradation is not straightforward; the concept is inherently subjective, and retention-based harvesting is intended to maintain ecological structure and functioning post-harvest [@Lindenmayer2012]. Consistent approaches for measuring and responding to forest degradation remain underdeveloped, particularly for managed forests where harvesting is a dominant pressure but is increasingly designed to limit its effects on forest function and biodiversity.

Retention harvesting is one such practice, adopted increasingly by forestry companies to reduce the negative effects of forestry on biodiversity and emulate natural disturbance regimes [@FedrowitzKoricheva2014; @galettoVariableRetentionHarvesting2019]. Variable retention forestry is used to promote multifunctional landscapes by maintaining pre-harvest legacy structures, such as patches of live standing trees, dead woody debris, and understory vegetation, throughout the harvest cycle [@Franklin2000; @Lindenmayer2012]. Retention accelerates the recovery of harvest areas by increasing structural complexity relative to clear cuts, emulates natural disturbances like fire and insect outbreaks, and optimizes habitat for "keystone" or protected species [@galettoVariableRetentionHarvesting2019; @Lindermayer2002]. By maintaining legacy structures, retention can improve the continuity of ecological processes and organisms across forest generations by maintaining habitat for species with low dispersal and/or small home ranges, enhancing ecological connectivity via residual stepping stones, accelerating stand recolonization by late-successional species, moderating changes to microclimate, and maximizing niche availability through the maintenance of structural complexity [@Franklin2000; @FedrowitzKoricheva2014; @ChanMcleod2007; @BakerJordan2016; @TewsBrose2004].

Research has shown that retention forestry can accelerate post-harvest ecological recovery [@FedrowitzKoricheva2014]. However, the nonlinear effects of the interaction between forest harvest intensity and recovery time on the functional attributes of bird communities remain unclear, and may differ among forest cover types, which follow different successional trajectories and support partly distinct bird communities [@Schieck2006]. Furthermore, the duration needed for post-harvest bird communities in different retention treatments to reach parity with those of undisturbed, mature forests is uncertain.

Studies assessing the impacts of retention on bird communities often compare a small number of discrete retention levels, defined by broad categorical harvest intensity metrics based on basal area or percent canopy coverage (e.g., 1-25%, 26-50%, 51-75%, 75-95%, 96-100% disturbance) to compare the short-term (<15 years) effects of harvesting on taxonomic diversity or the abundance of specific indicator species [@gustafssonTreeRetentionConservation2010]. While categorical harvest intensity metrics can predict post-harvest bird communities [@odsenBorealSongbirdsVariable2018; @priceLongtermResponseForest2020], they bring limitations and reflect a broader scarcity of convsistent, repeatable indicator data for measuring forest change. They are often obtained from intensive fieldwork or from digital land cover maps that can be slow to update, require specialized knowledge to produce, may not capture the full range of harvest intensities present in the landscape, and are produced with non-standardized methods that reduce comparability across studies. Furthermore, common harvest intensity variables do not differentiate between possible retention treatments, including understory protection, structural retention, dispersed single-tree retention, and aggregated retention.

Remote sensing can provide detailed, up-to-date information on the magnitude and recovery of harvests, offering a promising alternative to categorical harvest intensity metrics, without intensive field-based vegetation surveys. Continuous measures of disturbance magnitude from remote sensing may reveal subtler relationships between forestry practices and bird communities. The Landsat program has collected a continuous 50-year archive of global land surface imagery, making it well suited for monitoring long-term vegetation change over broad spatial extents [@cohenLandsatsRoleEcological2004; @kennedyRemoteSensingChange2009]. A growing body of image processing and change detection methods, along with the public availability of the full Landsat archive, are providing new ways to analyze optical time series data [@zhuChangeDetectionUsing2017a]. For example, algorithms such as Landsat-based detection of Trends in Disturbance and Recovery (LandTrendr) [@Kennedy2018], Breaks For Additive Seasonal and Trend (BFAST) [@verbesseltDetectingTrendSeasonal2010], and the Continuous Change Detection and Classification (CCDC) [@zhuContinuousChangeDetection2014] can produce spectral recovery and disturbance metrics using Google Earth Engine.

A time series of normalized burn ratio (NBR) can be used to assess changes in forest structure and vegetation following disturbances. NBR is a spectral index that is calculated using near-infrared (NIR) and shortwave-infrared (SWIR) reflectance bandwidths [@keyLandscapeAssessmentGround2006]. The index can be used to differentiate between undisturbed forests and harvested or burned stands by leveraging differences in the way healthy green vegetation and bare soil reflect light. NBR is calculated by subtracting SWIR from NIR and then dividing the result by the sum of SWIR and NIR: $$NBR=\frac{NIR-SWIR}{NIR+SWIR}$$

A decrease in NBR indicates a loss of green vegetation structure and moisture content. When harvest areas regenerate, NBR increases with the return of green vegetation and forest structure [@hislopUsingLandsatSpectral2018; @whiteConfirmationPostharvestSpectral2018].

For measuring harvest intensity, NBR offers several advantages over other indices calculated from Landsat imagery such as the Normalized Difference Vegetation Index (NDVI), Tasseled Cap Greenness (TCG), and the Normalized Difference Moisture Index (NDMI) [@schultzPerformanceVegetationIndices2016]. First, the Short-Wave Infrared (SWIR) reflectance band used in NBR is sensitive to forest structure and vegetation moisture, making it well-suited for assessing the characteristics of regenerating stands [@hislopUsingLandsatSpectral2018]. Second, NBR has a slower saturation rate than other indices, allowing for more accurate measurement of long-term forest changes, and may allow researchers to study forestry impacts at later stages of succession [@pickellForestRecoveryTrends2016]. Third, NBR has been shown to outperform other SWIR-based indices for forest disturbance monitoring [@cohenLandTrendrMultispectralEnsemble2018]. In addition, NBR measures of harvest intensity tend to be more predictive of post-harvest bird abundance than LiDAR-derived vegetation height and structure metrics [@caseyPredictingEffectsForestry2022].

Here, we used continuous NBR measures of harvest intensity to explore the impacts of retention forestry on bird communities and estimate the time for communities to reach parity with mature forest reference areas. Importantly, choice of community response variables can influence whether a harvest is considered "recovered". Taxonomic diversity metrics (e.g. richness and the Shannon diversity index) are common response variables in forestry. Alternatively, functional diversity (i.e. the diversity of species niches), quantifies the distribution of traits within a community and is more directly connected with underlying ecological phenomenon [@petchey2006functional; @gagicFunctionalIdentityDiversity2015]. By prioritizing the "types" of species over species richness and abundance, trait-based measures of diversity can offer a more generalizable understanding of the mechanisms shaping post-harvest communities [@lelliBiodiversityResponseForest2018] and enable researchers to compare forestry treatments across broader spatial scales [@aubin2013can]. Given these advantages, functional diversity response variables have been used to study forest structure and productivity [@Bae2018], ecosystem processes [@gagicFunctionalIdentityDiversity2015], land cover change [@bregmanUsingAvianFunctional2016; @mouillotFunctionalApproachReveals2013], and forest management [@aubin2013can; @CurzonKern2020; @leaver2019response].

In this study, we used bird point count data, acoustic monitoring tools, and a 25 year time series of Landsat NBR to examine effects of the interaction between forest harvest intensity and successional age on bird communities compared against mature forest reference areas. Our objectives were to (1) quantify the influence of variable retention on the functional and taxonomic diversity of birds along a successional gradient of 0-25 years, (2) evaluate the time required for bird communities to recover to mature forest reference conditions following different harvest treatments, and (3) assess the efficacy of NBR as a remotely sensed indicator of harvest intensity for predicting bird community responses relative to conventional categorical metrics.

# Methods

## Study area

Bird community data were collected within harvest areas across 413,161 km$^2$ of the Foothills and Boreal Forest Natural Regions of Alberta, Canada [@Downing2006] (Figure \@ref(fig:4studyArea)). The Foothills Natural Region is situated at the eastern edge of the Rocky Mountains and is dominated by mixedwood forests comprising lodgepole pine (*Pinus contorta* Douglas ex Loudon), white spruce (*Picea glauca* (Moench) Voss), trembling aspen (*Populus tremuloides* Michx.), and balsam poplar (*Populus balsamifera* L.) at lower elevations. Lodgepole pine forests are typical of higher elevations [@Downing2006]. The Boreal Forest Natural Region, which spans across most of northern Alberta, comprises coniferous forests dominated by black spruce (*Picea mariana* (Mill.) Britton, Sterns & Poggenb.), white spruce, and jack pine (*Pinus banksiana* Lamb.), mixedwood forests with trembling aspen and balsam poplar, and shrubby black spruce fens [@Downing2006]. Despite the differences in vegetation and topography, there is a significant overlap of bird species between the foothills and boreal. In both regions, oil and gas development (e.g., well sites, pipelines, and seismic lines) and the harvesting of aspen and conifer are common. Natural Region was not used to stratify sampling.

```{r 4studyArea, fig.cap="Locations of point counts in the Foothills and Boreal Forest Natural Regions of Alberta, Canada.", out.width="100%", fig.pos="H"}
```

## Forest harvest data

We used two sources of data to identify harvest areas (individual mapped harvest polygons): the Common Attribute Schema for Forest Resource Inventories (CAS-FRI) [@Cumming2011a] and the Wall-to-Wall Human Footprint Inventory (HFI) [@abmi2019HFI]. CAS-FRI provides standardized 2 ha forest attributes derived from 1:10,000 to 1:40,000 aerial photography flown between 1987 and 2010 [@Cumming2011a]. HFI contains human footprint attributes interpreted from aerial and SPOT satellite imagery acquired between 1950 and 2019 [@abmi2019HFI]. We selected harvests spanning a range of CAS-FRI disturbance extent classes (1–25, 25–50, 50–75, 75–95, and 95–100%), which estimate the proportion of each harvest polygon affected by harvesting [@Cumming2011a]; the remainder of each polygon was unharvested. No explicit minimum-area threshold was applied when selecting harvest areas; however, the pixel-availability filters applied to the NBR metrics (Section \@ref(model-covariates)) imposed an effective minimum size, and harvest areas included in the analysis ranged from 2.2 to 677.6 ha (median = 20.8 ha, interquartile range = 11.9–42.3 ha). Unharvested mature forest reference areas (stand age >60 years) were identified using CAS-FRI, HFI, and historical wildfire data [@Cumming2011a; @abmi2019HFI; @governmentofalbertaHistoricalWildfirePerimeter2022]. Reference areas were within 500 to 1000 m of sampled harvest areas.

## Bird data

Bird detection data came from databases managed by the Boreal Avian Modelling Project (BAM) [@BAM2018] and the University of Alberta's Bioacoustic Unit (<http://bioacoustic.abmi.ca/>). Because surveys were drawn from these existing databases, sampling effort reflects the distribution of available surveys rather than an allocation between Natural Regions (Table \@ref(tab:designTable)). We included point counts conducted from 1995 to 2021, during the breeding season (May 16 to July 7), between sunrise and 10:00 h. The final dataset comprised [9700] point counts at 1,604 survey locations associated with [627] harvest areas (Table \@ref(tab:designTable)). Point counts within harvest areas sampled bird communities 5 to 25 years after harvest; while those outside harvest areas were in unharvested mature forest reference areas 500–1000 m from harvest edges (Section \@ref(forest-harvest-data)). The distance between each point count and the nearest harvest edge was included as a model covariate (Section \@ref(model-covariates)).

Point counts were conducted by human observers (1,069 locations) and autonomous recording units (535 locations; Figure \@ref(fig:[studyAreaLabel])). Surveys were conducted within sampling radii ranging from 50-150 m and lasted 1-10 minutes. Each location was surveyed 3-10 times approximately three days apart. To account for differences in sampling effort, we included the log~10~ of effort (number of survey days × point count duration) as an offset in bird-habitat models.

For each point count location, we computed site-level bird species richness, Shannon diversity, and functional diversity indices based on the diet, foraging, and nesting traits of species [@EltonTraits2021] (Table \@ref(tab:4responseDes)). We calculated functional divergence (FDiv), functional evenness (FEve), functional richness (FRic), and functional dispersion (FDis) using the *dbFD* function in the *FD* package in R [@laliberteDistancebasedFrameworkMeasuring2010; @masonFunctionalRichnessFunctional2005; @villegerNewMultidimensionalFunctional2008; @R-FD]. Shannon diversity was calculated using the *diversity* function in the *vegan* package in R [@R-vegan]. The functional indices could not be estimated at a small number of species-poor sites, which were excluded prior to modelling. Our analysis was limited to bird species with known breeding ranges in the Foothills and Boreal Forest Natural Regions of Alberta, Canada and that were observed at > 3 point count locations.

\renewcommand{\arraystretch}{2}

(ref:laliberteDistancebasedFrameworkMeasuring2010) [@laliberteDistancebasedFrameworkMeasuring2010]

(ref:masonFunctionalRichnessFunctional2005) [@masonFunctionalRichnessFunctional2005]

(ref:villegerNewMultidimensionalFunctional2008) [@villegerNewMultidimensionalFunctional2008]

(ref:R-vegan) [@R-vegan]

```{r 4responseDes}
```

## Model covariates

Model covariates fell into five groups (Table 2): harvest intensity, time since harvest, land cover, vegetation structure, and survey context. Harvest intensity, measured as R$\Delta$NBR, an inverse proxy for the level of retention (see below), and time since harvest were the focal predictors, used to quantify the effects of variable retention along the successional gradient (Objective 1), estimate the time required for recovery to reference conditions (Objective 2), and evaluate NBR as an indicator of harvest intensity (Objective 3). Land cover and vegetation structure covariates were included to account for variation in habitat among harvest areas that could otherwise confound harvest effects. Given the shared avifauna of the two regions, we assumed that bird responses to harvesting were broadly similar between the Boreal and Foothills; Natural Region was therefore not used as a sampling stratum or model term, and regional differences in forest composition were represented through fractional land cover and vegetation structure covariates. Survey context covariates included the distance between each point count and the nearest harvest edge, to account for edge effects and the position of surveys relative to harvest boundaries, and latitude, to account for broad geographic variation across the study area.

We represented harvest intensity using relative spectral change in NBR (R$\Delta$NBR), calculated using methods developed by Hird et al. [-@hirdSatelliteTimeSeries2021] (Figure \@ref(fig:4NBRworkflow)). First, we pre-processed polygons of selected harvest areas using the *sf* package in R [@R-sf]. We repaired errors in polygon geometries, dissolved "doughnut shaped" polygons, buffered polygons by -30 m to minimize the influence of harvest edges on NBR estimates, and simplified polygons using a tolerance of 5 m. Once processed, we uploaded the harvest polygons as a shapefile to Google Earth Engine [@gorelickGoogleEarthEngine2017]. Next, we generated 30 m summer (June-September) composite NBR rasters from 1984 to 2021 using images from the Landsat 5 Thematic Mapper (bands 4 and 7), Landsat 7 Enhanced Thematic Mapper (bands 4 and 7), and Landsat 8 Operational Land Imager (bands 5 and 7) via Google Earth Engine's JavaScript API [@geologicalsurveyLandsat47Surface2018]. Snow, cloud, and cloud shadow pixels were masked and removed using the CFMask algorithm [@fogaCloudDetectionAlgorithm2017]. Finally, we applied the LandTrendr algorithm to NBR composites to derive, for each harvest area, the mean NBR value for the five years pre-harvest (NBR~pre-disturbance~), the lowest post-harvest NBR value (NBR~post-disturbance~), NBR spectral change ($\Delta$NBR = NBR~pre-disturbance~ − NBR~post-disturbance~), and the year of harvest. From these, we calculated relative spectral change [@MillerThode2007]:

$$R\Delta {NBR}=\frac{NBR_{pre-disturbance} - NBR_{post-disturbance}} {\sqrt{|NBR_{pre-disturbance}/1000|}}$$

Unlike absolute spectral change ($\Delta$NBR), R$\Delta$NBR scales the magnitude of change by pre-disturbance NBR, allowing harvests in stands with different pre-harvest vegetation to be compared on a common scale [@MillerThode2007]. Harvests with greater retention remove less canopy vegetation and therefore produce smaller post-harvest declines in NBR. The magnitude of NBR change follows the gradient of canopy cover removed, being largest in clearcuts and smallest in partial cuts, with residual trees reducing the magnitude of change [@jarronDifferentiationAlternateHarvesting2016]. We therefore treated R$\Delta$NBR as a continuous, inverse proxy for the level of retention, with lower values indicating more retained structure. R$\Delta$NBR reflects the amount of vegetation removed but not the type or spatial arrangement of retention (e.g., dispersed versus aggregated retention; see Section 4.3).

We filtered harvest areas to ensure that NBR metrics were based on enough reliable pixels. Harvest areas were retained only if at least 20% of pixels within the buffered polygon were unmasked and the largest patch of contiguous unmasked pixels contained at least five 30 m pixels (≈0.45 ha). We also excluded harvest areas with an uncertain year of harvest, defined as a standard deviation of the pixel-level LandTrendr year of disturbance $\geq$ 1.5 years, and harvest areas with R$\Delta$NBR > 100%. Because the −30 m buffer removed polygons narrower than approximately 60 m, these filters also set an effective minimum harvest size.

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

We employed mixed-effects regression models to investigate the impact of NBR harvest intensity indices on bird community metrics over time using the *glmer* function in the *lme4* package [@batesFittingLinearMixedeffects2015]. We used a Poisson generalized linear mixed model with a log link to predict species richness. To predict Shannon diversity, functional divergence, functional evenness, functional richness, and functional dispersion, we employed Gamma generalized linear mixed models with a log link. As mentioned, $\log$(survey days * point count durations) was used as an offset to correct for differential sampling effort.

We followed the same modelling process for each response variable. First, we fit a global model that included all potential predictor variables as fixed effects, and nested random effects for harvest ID and survey year. Second, we assessed the linearity of predictor-response relationships by fitting separate models using linear, quadratic, and cubic terms. Third, we addressed multicollinearity by calculating pairwise Pearson correlation coefficients and VIF scores for all predictors, and iteratively removed highly correlated predictors from the global model. We kept only predictors with low correlation (*r* < 0.5 and VIF < 3). Fourth, we used the *dredge* function from the R package *MuMIn* to assess the performance of models containing combinations of the remaining predictors [@bartonMuMInMultimodelInference2020]; the five best-supported models for each response are reported in Table \@ref(tab:S1aic). For each model we calculated pseudo-R2 as an indicator of model fit [@nakagawaGeneralSimpleMethod2013]. The model with the lowest Akaike's Information Criterion (AIC) was selected as the top model [@burnhamModelSelectionMultimodel2002]. Where models had similar AIC values (differing by less than two) we chose the one with the highest pseudo-$R^2$. Finally, we calculated semi-partial $R^2$ values for predictor variables using the *r2beta* function from the *r2glmm* R package with standardized general variances. Full fixed-effect coefficients for each top model are reported in Table \@ref(tab:S2coef).

## Model evaluation and validation

We cross-validated and bootstrapped each top model to estimate out-of-sample predictive skill and prediction uncertainty, resampling at the level of the harvest area throughout.

We cross-validated each model over 10 folds of whole harvest areas, so that no harvest area appeared in both the training and test sets. Models were refit on the training folds and used to predict held-out harvest areas from the fixed effects only, since an unsampled harvest area has no estimable random effect. We summarized skill as the Spearman correlation between observed and predicted values, the root-mean-square error, and an out-of-sample $R^2$.

We quantified uncertainty in the recovery trajectories with a cluster bootstrap (500 replicates), refitting each replicate and predicting across a grid of time since harvest (0–25 yr) and five harvest-intensity classes, holding other covariates and sampling effort at their means. The reference level was the mean modelled prediction at unharvested reference areas; convergence was the first year a trajectory reached it.

# Results

Several fixed effects were common across the top models (Table \@ref(tab:4topModels)). Time since harvest and R$\Delta$NBR were applied to all the top models, and the interaction between these two variables were included in the top models for richness, functional richness, functional divergence, functional dispersion, and functional evenness. Standard deviation of canopy height and fractional water and shrub cover were common fixed effects that were top contributors to model performance across response variables. In contrast, tree species composition was not predictive of bird communities.

\renewcommand{\arraystretch}{2}

```{r 4topModels}
```

## Recovery to the pre-harvest baseline

Cluster-bootstrap curves estimated the time since harvest at which each diversity metric reached its modelled pre-harvest baseline (Figures \@ref(fig:recovTax) and \@ref(fig:recovFunc)). We report the first crossing of the baseline, irrespective of whether the metric approaches it from above or below (Table \@ref(tab:firstCross)). Most metrics did not remain at baseline thereafter, instead departing to the opposite side before returning late in the 25-year window; where this occurred we also report the second crossing (Table \@ref(tab:secondCross)), and the interval between the two gives the duration of the departure.

| Response                     | 0-20             | 20-40            | 40-60            | 60-80            | 80-100           |
| ---------------------------- | ---------------- | ---------------- | ---------------- | ---------------- | ---------------- |
| Richness                     | 8.5 (6.5–12.0)   | 11.5 (8.5–16.0)  | —                | —                | —                |
| Shannon diversity            | 10.0 (6.5–12.0)  | 11.0 (4.8–15.5)  | 11.5 (3.0–16.5)  | 10.0 (3.0–15.5)  | 7.5 (1.9–14.1)   |
| Functional richness (FRic)   | 15.0 (11.0–17.0) | 15.0 (11.0–18.0) | 14.5 (9.2–21.3)  | 14.0 (7.5–19.5)  | 13.5 (5.8–17.0)  |
| Functional evenness (FEve)   | 8.0 (3.0–13.0)   | 9.0 (0.5–25.0)   | 6.5 (0.5–12.0)   | 7.0 (3.5–11.0)   | 7.0 (5.0–10.5)   |
| Functional divergence (FDiv) | 18.0 (6.4–23.5)  | 21.0 (16.5–24.5) | 22.5 (15.5–25.0) | 23.0 (14.5–25.0) | 23.5 (14.0–25.0) |
| Functional dispersion (FDis) | 7.0 (5.0–8.5)    | 7.0 (4.0–9.5)    | 7.0 (3.0–11.5)   | 7.0 (2.0–12.5)   | 7.0 (1.5–12.0)   |

Table: (\#tab:firstCross) Years since harvest at which each diversity metric first crosses its modelled pre-harvest baseline, by R$\Delta$NBR bin (%), with 95% bootstrap percentile intervals. — = no crossing within the 25-year window.

| Response                     | 0-20             | 20-40            | 40-60            | 60-80            | 80-100           |
| ---------------------------- | ---------------- | ---------------- | ---------------- | ---------------- | ---------------- |
| Richness                     | 21.5 (19.5–24.5) | 20.5 (17.0–24.5) | —                | —                | —                |
| Shannon diversity            | 24.5 (21.0–25.0) | 23.0 (18.0–25.0) | 23.0 (18.0–25.0) | 24.0 (18.0–25.0) | —                |
| Functional richness (FRic)   | —                | —                | —                | 25.0 (18.6–25.0) | 20.5 (17.0–25.0) |
| Functional evenness (FEve)   | 24.0 (19.5–25.0) | 22.5 (19.4–25.0) | —                | 24.5 (14.5–25.0) | 24.5 (14.0–25.0) |
| Functional dispersion (FDis) | 21.5 (20.0–23.8) | 21.5 (19.5–24.0) | 21.5 (18.5–24.5) | 21.5 (17.8–25.0) | 21.5 (17.0–25.0) |

Table: (\#tab:secondCross) Second baseline crossing (years since harvest) by response and R$\Delta$NBR bin; — = no second crossing within the 25-yr window.

```{r recovTax, fig.cap="Modelled taxonomic diversity over time since harvest by R$\\Delta$NBR bin: (a) species richness, (b) Shannon diversity. Coloured lines are median predictions with 95\\% bootstrap intervals (shading). The dashed horizontal line and grey band give the modelled pre-harvest baseline and its 95\\% interval. Dotted verticals mark the year each curve first crosses the baseline; bins without a vertical did not cross within the 25-year window.", out.width="100%", fig.pos="H"}
knitr::include_graphics("../3_output/figures/validation/recovery_taxonomic_multipanel_m2_2026-07-05.png")
```

```{r recovFunc, fig.cap="Modelled functional diversity over time since harvest by R$\\Delta$NBR bin: (a) functional richness (FRic), (b) functional evenness (FEve), (c) functional divergence (FDiv), (d) functional dispersion (FDis). Coloured lines are median predictions with 95\\% bootstrap intervals (shading). The dashed horizontal line and grey band give the modelled pre-harvest baseline and its 95\\% interval. Dotted verticals mark the year each curve first crosses the baseline; bins without a vertical did not cross within the 25-year window. In (d) the five bin curves are nearly coincident.", out.width="100%", fig.pos="H"}
knitr::include_graphics("../3_output/figures/validation/recovery_functional_multipanel_m2_2026-07-05.png")
```

## Species diversity

Species richness was negatively associated with the percentage of shrub cover, and positively associated with fractional water and herb cover, and the standard deviation of canopy height. The top model for species richness included the interaction between R$\Delta$NBR and time since harvest as a fixed effect. Species richness peaked progressively later with increasing harvest intensity, from $\approx$ 14 years post-harvest at the lowest intensities (0–20% R$\Delta$NBR) to beyond 20 years at the highest (80–100%), giving a hump-shaped response whose peak was displaced later and lower as intensity increased. Species richness reached its modelled pre-harvest baseline at a median of 8.5 years (0–20% R$\Delta$NBR) and 11.5 years (20–40%), exceeded baseline levels for 13.0 and 9.0 years respectively, and returned to baseline at 21.5 and 20.5 years. Above 40% R$\Delta$NBR the median curve did not reach the baseline within the 25-year window, and the baseline was not reached in most bootstrap replicates (64–75%, depending on bin).

The linear term for time since harvest was the strongest predictor of species richness (*b* = 0.197, SE = 0.023, *p* < 0.001, semi-partial $R^2$ = 0.037), followed by fractional cover of water (*b* = 0.093, SE = 0.008, *p* < 0.001, semi-partial $R^2$ = 0.034), and the quadratic term for time since harvest (*b* = -0.083, SE = 0.016, *p* < 0.001, semi-partial $R^2$ = 0.014).

Shannon diversity index decreased with the percentage of exposed barren land and shrubs, and increased with the standard deviation of canopy height and the fractional cover of water. The top model for Shannon diversity included quadratic terms for both time since harvest and R$\Delta$NBR: Shannon diversity peaked $\approx$ 16 to 17 years post-harvest at all harvest intensities, and was lowest at $\approx$ 45% harvest intensity. We found no significant interaction between time since harvest and R$\Delta$NBR. Shannon diversity reached its modelled pre-harvest baseline at medians of 7.5 to 11.5 years at all harvest intensities. Stands at 0–80% intensity then exceeded baseline levels for 11.5 to 14.5 years before returning at 23.0 to 24.5 years; at 80–100% intensity Shannon diversity reached baseline earliest (7.5 years) and remained above it for the remainder of the window.

The quadratic term for time since harvest was the strongest predictor of Shannon diversity (*b* = -0.046, SE = 0.015, *p* < 0.01, semi-partial $R^2$ = 0.099), followed by the proportion of water (*b* = 0.038, SE = 0.004, *p* < 0.001, semi-partial $R^2$ = 0.016), the linear term for time since harvest (*b* = 0.118, SE = 0.026, *p* < 0.001, semi-partial $R^2$ = 0.013), and the proportion of exposed barren land (*b* = -0.040, SE = 0.008, *p* < 0.001, semi-partial $R^2$ = 0.002).

## Functional diversity

Functional richness had a negative response to shrub cover and a positive response to fractional cover of water and herbs. Functional richness increased monotonically with time since harvest at low harvest intensities, but a mild interaction with R$\Delta$NBR produced a hump-shaped response above $\approx$ 60% intensity, peaking 15 to 16 years post-harvest. Functional richness reached the modelled pre-harvest baseline at medians of 13.5 to 15.0 years at all harvest intensities. Below 60% intensity it did not return to baseline within the window; above 60% it exceeded baseline levels for 11.0 years (60–80%) and 7.0 years (80–100%) before returning at 25.0 and 20.5 years, ending the window below reference levels.

Among the predictors, fractional cover of water was the strongest predictor of functional richness (*b* = 0.123, SE = 0.016, *p* < 0.001, semi-partial $R^2$ = 0.024), followed by the linear term of time since harvest (*b* = 0.295, SE = 0.065, *p* < 0.001, semi-partial $R^2$ = 0.020), and fractional shrub cover (*b* = -0.125, SE = 0.028, *p* < 0.001, semi-partial $R^2$ = 0.014).

Functional divergence decreased with time since harvest, shrub cover, and the distance to the nearest forested edge, and increased with R$\Delta$NBR. The top model for functional divergence included the interaction between time since harvest and R$\Delta$NBR. Functional divergence began above the baseline at all harvest intensities and declined toward it, reaching baseline at a median of 18.0 years at the lowest harvest intensities and 23.5 years at the highest. It was the only metric that did not subsequently depart from the baseline.

Time since harvest was the strongest predictor of functional divergence (*b* = -0.021, SE = 0.007, *p* < 0.001, semi-partial $R^2$ = 0.038), followed by R$\Delta$NBR (*b* = 0.028, SE = 0.006, *p* < 0.001, semi-partial $R^2$ = 0.038), and the distance to the nearest forested edge (*b* = -0.022, SE = 0.002, *p* < 0.001, semi-partial $R^2$ = 0.028).

Functional dispersion was negatively associated with the percentage of exposed barren land and the distance to the nearest forested edge, and positively associated with R$\Delta$NBR. Functional dispersion peaked 10 to 15 years post-harvest, declining thereafter; the top model included a quadratic term for time since harvest, giving a hump-shaped response. Functional dispersion reached the modelled pre-harvest baseline at a median of 7.0 years, uniformly across harvest intensities, exceeded baseline levels for 14.5 years, and returned at 21.5 years, ending the window below reference levels.

The linear term of time since harvest was the strongest predictor of functional dispersion (*b* = 0.070, SE = 0.017, *p* < 0.001, semi-partial $R^2$ = 0.017), followed by the quadratic term of time since harvest (*b* = -0.039, SE = 0.010, *p* < 0.001, semi-partial $R^2$ = 0.017), and the distance to the nearest forested edge (*b* = -0.021, SE = 0.003, *p* < 0.001, semi-partial $R^2$ = 0.008).

Functional evenness responded negatively to water, shrubs, and the standard deviation of canopy height. Functional evenness declined toward the baseline at low harvest intensities, where stands began above the modelled pre-harvest level. Above $\approx$ 50% intensity the response was hump-shaped, peaking 15 to 16 years post-harvest. Functional evenness reached the modelled pre-harvest baseline at medians of 6.5 to 9.0 years across all harvest intensities. Stands then departed to the opposite side of the baseline for 13.5 to 17.5 years, returning at 22.5 to 24.5 years, except at 40–60% intensity where no second crossing occurred within the window.

The interaction between the linear term of time since harvest and R$\Delta$NBR was the strongest predictor of functional evenness (*b* = 0.017, SE = 0.007, *p* < 0.01, semi-partial $R^2$ = 0.010), followed by the interaction between the quadratic term of time since harvest and R$\Delta$NBR (*b* = -0.008, SE = 0.003, *p* < 0.05, semi-partial $R^2$ = 0.005), and the standard deviation of canopy height (*b* = -0.007, SE = 0.004, *p* < 0.075, semi-partial $R^2$ = 0.001).

## Validation

Out-of-sample skill was assessed by grouped 10-fold cross-validation, with whole harvest areas assigned to folds so that no harvest area was split between training and test sets. Out-of-sample $R^2$ ranged from 0.041 (functional dispersion, FDis) to 0.317 (richness), and Spearman rank correlations between observed and predicted values from 0.23 to 0.60 (Table \@ref(tab:cvPerf)).

| Response                     | Spearman | RMSE  | $R^2$ |
| ---------------------------- | -------- | ----- | ------ |
| Richness                     | 0.602    | 2.996 | 0.317  |
| Shannon diversity            | 0.509    | 0.398 | 0.200  |
| Functional richness (FRic)   | 0.435    | 0.016 | 0.047  |
| Functional evenness (FEve)   | 0.326    | 0.094 | 0.075  |
| Functional divergence (FDiv) | 0.335    | 0.090 | 0.082  |
| Functional dispersion (FDis) | 0.226    | 0.015 | 0.041  |

Table: (\#tab:cvPerf) Grouped cross-validation performance by response. $R^2$ is the out-of-sample coefficient of determination.

# Discussion

Spectral harvest intensity (R$\Delta$NBR) and time since harvest appeared in every top model, and fractional cover of water and low-lying vegetation were common top contributors; individually, however, each explained only a modest share of the variation. Harvests producing less spectral change (lower R$\Delta$NBR) departed more modestly from reference conditions, consistent with retained structure buffering community change over time. Departures were greatest early post-harvest and increased with harvest intensity. However, the rates of community recovery varied depending on the intensity of harvesting. Recovery to reference conditions tended to be faster where spectral-change intensity was lower, most clearly for species richness — the response with the highest out-of-sample skill; functional metrics showed weaker or less consistent recovery signals. Additionally, functional richness, functional dispersion, and functional evenness first reached reference levels within the 25-year window across all harvest intensities, as did taxonomic richness at intensities below 40%; above 40%, richness did not reach reference within the time window.

## The influence of harvest intensity on diversity

Our study provides evidence that reducing harvest intensity (i.e., magnitude of spectral change) can hasten the recovery of species diversity in post-harvest stands. We found that both richness and Shannon diversity followed a hump-shaped response to time since harvest. Shannon diversity peaked at approximately 16 to 17 years across all harvest intensities, whereas for richness, higher harvest intensity produced a lower peak and later recovery. The richness peak shifted from approximately 14 years at the lowest intensities to beyond 20 years at the highest, and at the highest intensities richness did not reach its reference level within the 25-year window. Shannon diversity responded in the opposite direction: its recovery was not delayed by intensity and was earliest at the highest intensities, at approximately 7.5 years. Increasing harvest intensity therefore delayed the recovery of richness but not of Shannon diversity, which may indicate increased evenness in the distribution of species abundances post-harvest [@hill1973diversity].

Retention promoted the recovery of species richness. Mean richness returned to reference levels within about 12 years at harvest intensities < 40%, but at intensities > 40% it did not recover within the 25-year window. Shannon diversity returned to reference at all harvest intensities within roughly 12 years; at intensities > 75% it did so earliest, at approximately 7.5 years, and remained above reference for the rest of the 25-year time window.

Our findings are consistent with studies that have reported a decrease in species richness following harvests and higher levels of richness in areas with high retention compared to clear-cuts [@priceLongtermResponseForest2020; @odsenBorealSongbirdsVariable2018; @FedrowitzKoricheva2014]. This is likely due to harvest residuals increasing the horizontal and vertical vegetation heterogeneity of regenerating stands. Increases in vegetation heterogeneity can expand the niche space, leading to higher bird species richness [@TewsBrose2004; @Culbert2013].

Our study revealed complex and contrasting trends between functional diversity indices and harvest intensity over time. Functional richness increased steadily with time since harvest, reaching the functional trait space of unharvested reference areas at approximately 13.5 to 15 years across all harvest intensities. Beyond this point the trajectories diverged rather than settling: at low harvest intensities functional richness continued to increase and ended the window above reference levels, whereas above approximately 60% intensity it peaked near 15 to 16 years and declined below reference by 25 years. Harvest intensity therefore had little influence on the size of the functional trait space during the first 15 years of recovery, but an increasing influence thereafter. Given the low out-of-sample skill of the functional richness model, we interpret this divergence as indicative rather than definitive.

Functional evenness, the regularity of the abundance distribution of species with different traits [@villegerNewMultidimensionalFunctional2008], responded in opposite directions at the two ends of the harvest intensity gradient. At intensities above approximately 50%, functional evenness sat below reference levels early in the window and rose to reach them at approximately 7 years, exceeding reference at 15 to 16 years before returning late in the window. This early depression is consistent with increased dominance of cavity-nesting birds and birds that nest and forage in shrubs, as new recruits establish in open stands [@Schieck2006], and with the reductions in functional evenness reported by Leaver et al. [-@leaver2019response] and Edwards et al. [-@edwards2013impacts] following timber harvests. At the lowest intensities, by contrast, functional evenness began above reference and declined toward it, crossing at approximately 8 to 9 years. Retention therefore appears to prevent the early depression of trait evenness observed at higher intensities, rather than leaving evenness unchanged.

Functional divergence was elevated relative to reference levels early in the observed window. Functional divergence refers to the extent to which the distribution of individual species abundances maximizes differences between functional traits [@masonFunctionalRichnessFunctional2005]. We found that harvest intensity had a positive linear relationship with functional divergence, providing further evidence of the increased dominance of a few functionally distinct species at higher harvest intensities. Functional divergence then declined steadily across all harvest intensities, reaching reference levels late in the window — at approximately 18 years at the lowest intensities and 22.5 to 23.5 years above 40%. Bootstrap intervals for the higher intensity classes extended to the end of the 25-year window, however, indicating that recovery was not achieved within the window in a substantial proportion of replicates.

Functional dispersion, a measure of community heterogeneity that estimates the mean distance of species to the centroid of all species in the functional trait space [@laliberteDistancebasedFrameworkMeasuring2010], followed a hump-shaped response to time since harvest that was essentially independent of harvest intensity. It reached reference levels at approximately 7 years at all intensities, peaked between 10 and 15 years, and declined back below reference by approximately 21 years. The elevation of functional heterogeneity between 5 and 15 years post-harvest could be associated with the establishment of early-seral specialists, as also noted by Swanson et al. [-@swanson2011forgotten]. Functional dispersion had the lowest out-of-sample skill of any response, and we therefore interpret its trajectory as indicative rather than definitive.

## Convergence with reference areas

The differential response of community metrics to harvest intensity suggests that minimum retention recommendations, which represent a direct and actionable response to degradation risk, may depend on which metrics are used to define recovery and on the timeline over which it is assessed. We found that harvest intensity influenced recovery most clearly for species richness: at intensities below 40%, richness returned to reference levels within approximately 12 years, whereas at higher intensities it did not do so within the 25-year window. Shannon diversity reached reference levels at all harvest intensities within roughly 12 years. The functional metrics were less sensitive to intensity. Functional dispersion reached reference at approximately 7 years irrespective of harvest intensity, and functional richness did so at 13.5 to 15 years across the gradient, while functional evenness showed no consistent ordering with intensity. Among the metrics assessed, functional divergence was the slowest to recover, reaching reference levels only late in the 25-year window at all harvest intensities and, above 40% intensity, not until approximately 22.5 to 23.5 years. Our findings are broadly consistent with forestry research showing that retention can reduce community change and accelerate post-harvest recovery [@gustafssonTreeRetentionConservation2010; @odsenBorealSongbirdsVariable2018].

## Moving forward

Our research shows that spectral measures of disturbance derived from Landsat Time Series (LTS) data, particularly the differences in NBR between pre- and post-disturbance forests, can help predict harvest-related change in bird communities and can serve as a useful substitute for common harvest intensity metrics from ground-based stem volume and canopy cover measurements or photo-interpretation of canopy cover; metrics that are often temporally and spatially limited [@bartelsTrendsPostdisturbanceRecovery2016; @whiteConfirmationPostharvestSpectral2018].

However, while $\Delta$NBR is a useful measure of harvest intensity, it does not distinguish between the various silvicultural treatments present in the landscape, nor does it on its own separate the harvest signal from other co-occurring drivers of forest change. On its own, therefore, $\Delta$NBR is best interpreted as a measure of harvest disturbance rather than of degradation; it is the pairing of this spectral signal with biodiversity indicators, such as the taxonomic and functional diversity metrics used here, that begins to capture the biodiversity-relevant change central to assessing degradation. Furthermore, spectral saturation may limit the ability of $\Delta$NBR to detect subtle differences between high-intensity disturbances [@allen2008assessing]. Our study included a variety of treatments, such as understory protection, structural retention, dispersed single-tree retention, and aggregated retention, but we could not differentiate between these treatments when estimating harvest intensity. This is a common limitation in retention studies [@gustafssonTreeRetentionConservation2010]. Because of its 30m resolution, Landsat alone is insufficient to overcome this challenge. At this resolution, it is hard to identify dispersed residual trees and make precise measurements related to the shape and spatial arrangement of residual patches. However, canopy closure and the availability of large trees are closely linked to percent retention and may compensate for the lack of differentiation between treatments [@VANDERWEL2007].

Nevertheless, distinguishing between treatments in future research could inform managers about the optimum density and spatial configuration of retained vegetation. For example, aggregated retention may create different habitat conditions than dispersed single tree retention, influencing tree mortality, edge habitat, vegetation heterogeneity, microclimate, which may in turn affect the persistence of mature forest and early-successional bird species [@CurzonKern2020; @VANDERWEL2007; @priceLongtermResponseForest2020; @FedrowitzKoricheva2014; @venierBenefitsAggregateGreen2015]. Responses to harvest intensity may also vary between Natural Regions, which differ in forest composition and, therefore, in post-harvest successional trajectories. Because region was not included as a model term and most harvest areas were in the Boreal (Table \@ref(tab:designTable)), we could not test this, and responses in the Foothills may be less well represented.

Retention forestry should aim to provide suitable conditions for a range of species representing different functional guilds [@gustafssonRetentionForestryMaintain2012]. Taxonomic and functional diversity models can be useful for detecting broad patterns and informing forestry management strategies that benefit multiple species simultaneously [@lindenmayerComplementaritySinglespeciesEcosystemoriented2007]. However, for managing specific taxa, single-species models are often needed to understand the mechanisms driving changes in abundance. Even species with similar functional traits may have unique response patterns to stand age and harvest intensity [@akreshMetaanalysisEffectsTree2021]. To gain a more comprehensive understanding of the impact of forestry on birds, future research could take a combined approach that incorporates both single-species and functional diversity response variables.

To better address the needs of forestry managers, future research should also target specific federally listed species at risk or those representative of important functional guilds. Furthermore, comparing natural disturbance regimes like fire with retention forestry is crucial to understanding whether the variability of post-harvest bird communities falls within natural bounds.

# Conclusion

Conserving boreal birds requires understanding how forestry affects their populations. Our study used an annual time series of Landsat normalized burn ratio to measure forest harvest intensity and assess its impact on the functional and taxonomic diversity of birds in recovering harvest areas. While previous studies have used categorical harvest intensity metrics to assess retention effects on bird communities, ours is the first to use continuous spectral measures. Our findings indicate that retention forestry can mitigate the impacts of harvesting on bird communities, and that including functional indices as response variables provides a more comprehensive understanding of community response than taxonomic diversity alone [@mouillotFunctionalApproachReveals2013]. We also demonstrated the value of LandTrendr, a cloud-based change detection algorithm, for assessing harvest intensity and recovery in boreal forests: the resulting Landsat change metrics are a scalable, repeatable indicator that, paired with community functional indices, can track the decline and recovery of bird taxonomic and functional diversity following harvest. These tools can guide retention targets that help limit forest degradation and support the post-harvest recovery of bird communities.

\pagebreak

# References {-}

<div id="refs"></div>

\pagebreak

# Appendix: Supplementary tables {-}

\renewcommand{\thetable}{S\arabic{table}}

\setcounter{table}{0}

\renewcommand{\arraystretch}{1}

```{r appendixSetup, include=FALSE}
app_dir <- "../3_output/tables/appendix"
read_app <- function(f) {
  read.csv(
    file.path(app_dir, f),
    check.names = FALSE,
    stringsAsFactors = FALSE,
    fileEncoding = "UTF-8"
  )
}
```

```{r S1aic}
s1 <- read_app("S1_candidate_models_AIC.csv")
# Keep only the five best-supported models (lowest AIC) per response; the
# `model` column is the within-response rank (1 = best).
s1 <- s1[s1$model <= 5, ]
# Renumber the Model column sequentially within each response. Rows are ordered
# by dAIC, but the stored model index is the original dredge rank, so it can
# read out of sequence (e.g. 1, 2, 3, 5, 4); reset it to 1..n per response.
s1$model <- ave(s1$model, s1$response, FUN = seq_along)
# The table builder listed two fit-statistic columns (dAIC, w_AIC) among the
# model terms; drop them, the implicit intercept, and the constant offset.
s1$terms <- gsub("\\s*\\+\\s*(dAIC|w_AIC)\\b", "", s1$terms)
s1$terms <- gsub("\\(Intercept\\) \\+ ", "", s1$terms)
s1$terms <- gsub(" \\+ offset\\(log\\(sampling_intensity\\)\\)", "", s1$terms)

# Render each model's term list as an equation using the predictor names from
# the code: degree-2 poly -> linear + quadratic, ':' interaction -> product.
esc <- function(x) gsub("_", "\\\\_", x) # escape underscores for LaTeX text
disp <- function(x) if (x == "dNBR_perc") "R$\\Delta$NBR" else x # display name
render_var <- function(v) {
  v <- trimws(v)
  pm <- regmatches(v, regexec("^poly\\(\\s*([A-Za-z_]+)\\s*,", v))[[1]]
  if (length(pm) == 2) {
    nm <- esc(disp(pm[2]))
    return(paste0(nm, " + ", nm, "\\textsuperscript{2}"))
  }
  esc(disp(v))
}
render_factor <- function(f) {
  parts <- vapply(strsplit(f, ":", fixed = TRUE)[[1]], render_var, character(1))
  parts <- ifelse(grepl("\\+", parts), paste0("(", parts, ")"), parts)
  paste(parts, collapse = " $\\times$ ")
}
render_terms <- function(s) {
  fac <- strsplit(s, " + ", fixed = TRUE)[[1]]
  paste(vapply(fac, render_factor, character(1)), collapse = " + ")
}
s1$terms <- vapply(s1$terms, render_terms, character(1))

# Short response codes so the repeated label column does not overrun the page.
rlab <- c(
  "Taxonomic richness" = "Richness", "Shannon diversity" = "Shannon",
  "Functional richness (FRic)" = "FRic", "Functional evenness (FEve)" = "FEve",
  "Functional divergence (FDiv)" = "FDiv", "Functional dispersion (FDis)" = "FDis"
)
s1$response <- ifelse(s1$response %in% names(rlab), rlab[s1$response], s1$response)

kable(
  s1, "latex", booktabs = TRUE, longtable = TRUE, escape = FALSE,
  row.names = FALSE,
  col.names = c("Response", "Model", "Terms", "df", "AIC", "$\\Delta$AIC",
                "weight", "R2m", "R2c"),
  caption = "The five best-supported candidate models (lowest AIC) for each response, with degrees of freedom (df), AIC, $\\Delta$AIC, Akaike weight, and marginal ($R^2_m$) and conditional ($R^2_c$) pseudo-$R^2$."
) %>%
  kable_styling(latex_options = c("repeat_header"), font_size = 6,
                repeat_header_method = "replace",
                repeat_header_text = "\\textit{(continued)}") %>%
  column_spec(1, width = "1.5cm") %>%
  column_spec(3, width = "6.4cm")
```

```{r S2coef}
s2 <- read_app("S2_top_model_coefficients.csv")
# semipartial_R2 is all NA here (partR2 does not support the Gamma models);
# the reported semi-partial R2 in the main text comes from r2glmm::r2beta.
s2 <- s2[, c("response", "term", "estimate", "std_error",
             "conf_low", "conf_high")]
s2 <- s2[s2$term != "scale(sampling_intensity)", ]

# Format coefficient names to match Table S1: dNBR_perc -> RdNBR (delta),
# poly(x, 2)1/2 -> x / x^2, scale(x) -> x, ':' interaction -> product.
esc <- function(x) gsub("_", "\\\\_", x)
disp <- function(x) if (x == "dNBR_perc") "R$\\Delta$NBR" else esc(x)
render_part <- function(p) {
  p <- trimws(p)
  m <- regmatches(p, regexec("^poly\\(\\s*([A-Za-z_]+)\\s*,.*\\)([12])$", p))[[1]]
  if (length(m) == 3) {
    base <- disp(m[2])
    return(if (m[3] == "2") paste0(base, "\\textsuperscript{2}") else base)
  }
  m2 <- regmatches(p, regexec("^scale\\(\\s*([A-Za-z_]+)\\s*\\)$", p))[[1]]
  if (length(m2) == 2) return(disp(m2[2]))
  if (p == "(Intercept)") return("(Intercept)")
  disp(p)
}
render_term <- function(t) {
  parts <- vapply(strsplit(t, ":", fixed = TRUE)[[1]], render_part, character(1))
  paste(parts, collapse = " $\\times$ ")
}
s2$term <- vapply(s2$term, render_term, character(1))

kable(
  s2, "latex", booktabs = TRUE, longtable = TRUE, escape = FALSE,
  row.names = FALSE,
  col.names = c("Response", "Term", "Estimate", "SE",
                "95\\% CI lower", "95\\% CI upper"),
  caption = "Fixed-effect coefficients of the reported top model for each response, with standard errors (SE) and Wald 95\\% confidence intervals."
) %>%
  kable_styling(latex_options = c("repeat_header"), font_size = 7,
                repeat_header_method = "replace",
                repeat_header_text = "\\textit{(continued)}") %>%
  column_spec(2, width = "6cm")
```

\renewcommand{\thetable}{\arabic{table}}

\pagebreak
