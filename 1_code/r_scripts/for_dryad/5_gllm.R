# ---
# title: Generalized linear mixed models of songbird diversity
# author: Brendan Casey
# created: 2023-08-01
# inputs:
#   0_data/manual/for_models/
#     bd_cov_processed_scaled_filtered_2023-04-19.rData
# outputs:
#   2_pipeline/store/models/*.rData  (null model sets, dredge tables,
#     variable importance weights)
#   3_output/models/*.rData          (top models, *_m1 and *_m2)
#   3_output/model_predictions/*.rData
#   3_output/figures/time_nbrDist_*.png
# notes:
#   Script for running GLMMs. Sections 3-8 fit each diversity response
#   (richness, Shannon, FRic, FEve, FDiv, FDis) with the same
#   workflow: prepare data, check the response distribution, test
#   polynomial forms of the two focal predictors, dredge a global
#   model, refit the top model, then plot the time-since-harvest by
#   disturbance-severity interaction. Objects are reused across
#   responses, so run sections in order. Paths are relative to the
#   project root.
# ---

# 1. Setup ----

## 1.1 Load packages ----
library(dplyr)
library(lme4)
library(MuMIn)
library(performance)
library(effects)
library(fitdistrplus)
library(purrr)
library(DHARMa)
library(htmltools)
library(jtools)
library(car)
library(ggeffects)

## 1.2 Import data ----
load(paste0(
  "0_data/manual/for_models/",
  "bd_cov_processed_scaled_filtered_2023-04-19.rData"
))
data <- bd_cov_processed_scaled_filtered %>% filter(n_count <= 5)


# 2. Evaluate different random effects ----
# Candidate random effects: station, survey year, edge distance.

# prepare data
d <- data %>%
  dplyr::select(-c(Snow_Ice, Unclassified, Bryoids)) %>%
  dplyr::select(-c(menhIndx:RaoQ))

Richness_m1 <- lme4::glmer(
  richness ~ 1 + (1 | SS) + offset(log(sampling_intensity)),
  data = d,
  family = poisson,
  na.action = na.exclude
)

Richness_m2 <- lme4::glmer(
  richness ~ 1 + (1 | dist_to_edge) + offset(log(sampling_intensity)),
  data = d,
  family = poisson,
  na.action = na.exclude
)

Richness_m3 <- lme4::glmer(
  richness ~ 1 + (1 | survey_year) + offset(log(sampling_intensity)),
  data = d,
  family = poisson,
  na.action = na.exclude
)

Richness_m4 <- lme4::glmer(
  richness ~ 1 +
    (1 | SS) +
    (1 | dist_to_edge) +
    offset(log(sampling_intensity)),
  data = d,
  family = poisson,
  na.action = na.exclude
)

Richness_m5 <- lme4::glmer(
  richness ~ 1 + (1 | SS) + (1 | survey_year) + offset(log(sampling_intensity)),
  data = d,
  family = poisson,
  na.action = na.exclude
)

Richness_m6 <- lme4::glmer(
  richness ~ 1 + (1 | SS / survey_year) + offset(log(sampling_intensity)),
  data = d,
  family = poisson,
  na.action = na.exclude
)

Richness_m7 <- lme4::glmer(
  richness ~ 1 + (1 | HFI_ID) + offset(log(sampling_intensity)),
  data = d,
  family = poisson,
  na.action = na.exclude
)

Richness_m8 <- lme4::glmer(
  richness ~ 1 + (1 | survey_year / HFI_ID) + offset(log(sampling_intensity)),
  data = d,
  family = poisson,
  na.action = na.exclude
)

Richness_m9 <- lme4::glmer(
  richness ~ 1 + (1 | SS) + (1 | HFI_ID) + offset(log(sampling_intensity)),
  data = d,
  family = poisson,
  na.action = na.exclude
)

Richness_m10 <- lme4::glmer(
  richness ~ 1 + (1 | survey_year / HFI_ID) + offset(log(sampling_intensity)),
  data = d,
  family = poisson,
  na.action = na.exclude
)

Richness_m11 <- lme4::glmer(
  richness ~ 1 + (1 | HFI_ID / survey_year) + offset(log(sampling_intensity)),
  data = d,
  family = poisson,
  na.action = na.exclude
)

Richness_m12 <- lme4::glmer(
  richness ~ 1 +
    (1 | SS / survey_year) +
    (1 | HFI_ID) +
    offset(log(sampling_intensity)),
  data = d,
  family = poisson,
  na.action = na.exclude
)

# Compare models
## make a list of models
rich_nullMods_r <- list(
  Richness_m1,
  Richness_m2,
  Richness_m3,
  Richness_m4,
  Richness_m5,
  Richness_m6,
  Richness_m7,
  Richness_m8,
  Richness_m9,
  Richness_m10,
  Richness_m11,
  Richness_m12
)
names(rich_nullMods_r) <- c(
  "Richness_m1",
  "Richness_m2",
  "Richness_m3",
  "Richness_m4",
  "Richness_m5",
  "Richness_m6",
  "Richness_m7",
  "Richness_m8",
  "Richness_m9",
  "Richness_m10",
  "Richness_m11",
  "Richness_m12"
)
save(rich_nullMods_r, file = "2_pipeline/store/models/rich_nullMods_r.rData")

ms <- model.sel(
  rich_nullMods_r,
  rank = "AIC",
  extra = c(r2 = function(x) round(r.squaredGLMM(x)[1, c(1, 2)], 3))
)

sel.table <- ms

sel.table <- cbind(
  Model = attr(sel.table, "row.names"),
  formula = sapply(
    get.models(ms, TRUE),
    function(mo) {
      paste0(deparse(formula(mo)[[3]], width.cutoff = 500), collapse = "")
    }
  ),
  sel.table
)

rich_nullMods_r_sum <- sel.table

save(
  rich_nullMods_r_sum,
  file = "2_pipeline/store/models/rich_nullMods_sum_r.rData"
)

anova(Richness_m10, Richness_m12)


Richness_null_ms <- model.sel(
  Richness_m12,
  rank = "AIC",
  extra = c(r2 = function(x) round(r.squaredGLMM(x)[1, c(1, 2)], 3))
)

save(Richness_null_ms, file = "2_pipeline/store/models/richness_null_ms.rData")

Richness_null <- Richness_m12


# 3. Richness ----

## 3.1 Prepare data ----
d <- data %>%
  dplyr::select(-c(Snow_Ice, Unclassified, Bryoids)) %>%
  dplyr::select(
    -c(
      menhIndx:RaoQ,
      "yodConf",
      "sumConf",
      "flag_pixels"
    )
  ) %>%
  dplyr::filter(!is.na(area))

## 3.2 Distribution of response ----
plotdist(d$richness, discrete = TRUE, histo = TRUE, demp = TRUE)
descdist(d$richness, discrete = TRUE, boot = 1000)

fit_p <- fitdist(d$richness, "pois")

fit_nb <- fitdist(d$richness, "nbinom")

fit_norm <- fitdist(d$richness, "norm")

par(mfrow = c(3, 1))
plot.legend <- c("Poisson", "Negative binomial", "normal")
denscomp(list(fit_p, fit_nb, fit_norm), legendtext = plot.legend)
cdfcomp(list(fit_p, fit_nb, fit_norm), legendtext = plot.legend)
qqcomp(list(fit_p, fit_nb, fit_norm), legendtext = plot.legend)

gofstat(fit_norm)
# 12733.75
gofstat(fit_p)
# 13096

gofstat(fit_nb)
# 12645.95

## 3.3 Nonlinear effects ----

# RdNBR
nmp1 <- lme4::glmer(
  richness ~ dNBR_perc +
    (1 | HFI_ID / survey_year) +
    offset(log(sampling_intensity)),
  data = d,
  family = poisson,
  na.action = na.exclude
)

nmp2 <- lme4::glmer(
  richness ~ poly(dNBR_perc, 2) + (1 | HFI_ID / survey_year),
  data = d,
  family = poisson,
  na.action = na.exclude,
  control = glmerControl(optCtrl = list(maxfun = 1e9))
)

nmp3 <- lme4::glmer(
  richness ~ poly(dNBR_perc, 3) +
    (1 | HFI_ID / survey_year) +
    offset(log(sampling_intensity)),
  data = d,
  family = poisson,
  na.action = na.exclude,
  control = glmerControl(optCtrl = list(maxfun = 1e9))
)

nmp4 <- lme4::glmer(
  richness ~ poly(dNBR_perc, 4) +
    (1 | HFI_ID / survey_year) +
    offset(log(sampling_intensity)),
  data = d,
  family = poisson,
  na.action = na.exclude,
  control = glmerControl(optCtrl = list(maxfun = 1e9))
)

print(AIC(nmp1, nmp2, nmp3, nmp4))

# Extract scales
d1 <- d
d1$dNBR_perc <- as.numeric(d1$dNBR_perc)

pred <- effect_plot(nmp1, pred = dNBR_perc, interval = TRUE)
plot(pred)

plot(predictorEffects(nmp1))
pred <- effect(term = d$dNBR_perc, mod = nmp2)

plot(allEffects(nmp1))
# nmp2

## ss_dst_timelag

nmp9 <- lme4::glmer(
  richness ~ ss_dst_timelag_nbr +
    (1 | HFI_ID / survey_year) +
    offset(log(sampling_intensity)),
  data = d,
  family = poisson,
  na.action = na.exclude,
  control = glmerControl(optCtrl = list(maxfun = 1e9))
)

nmp10 <- lme4::glmer(
  richness ~ poly(ss_dst_timelag_nbr, 2) +
    (1 | HFI_ID / survey_year) +
    offset(log(sampling_intensity)),
  data = d,
  family = poisson,
  na.action = na.exclude,
  control = glmerControl(optCtrl = list(maxfun = 1e9))
)

nmp11 <- lme4::glmer(
  richness ~ poly(ss_dst_timelag_nbr, 3) +
    (1 | HFI_ID / survey_year) +
    offset(log(sampling_intensity)),
  data = d,
  family = poisson,
  na.action = na.exclude,
  control = glmerControl(optCtrl = list(maxfun = 1e9))
)

nmp12 <- lme4::glmer(
  richness ~ poly(ss_dst_timelag_nbr, 4) +
    (1 | HFI_ID / survey_year) +
    offset(log(sampling_intensity)),
  data = d,
  family = poisson,
  na.action = na.exclude,
  control = glmerControl(optCtrl = list(maxfun = 1e9))
)

print(AIC(nmp9, nmp10, nmp11, nmp12))

d1 <- d
d1$ss_dst_timelag_nbr <- as.numeric(d1$ss_dst_timelag_nbr)

pred <- effect_plot(
  nmp11,
  pred = ss_dst_timelag_nbr,
  data = d1,
  plot.points = TRUE,
  interval = TRUE
)
plot(pred)


effect_plot(nmp10)
# nmp10

## 3.4 Compare NBR metrics ----
nbr_1 <- lme4::glmer(
  richness ~ RdNBR +
    dNBR +
    dNBR_perc +
    (1 | HFI_ID / survey_year) +
    offset(log(sampling_intensity)),
  data = d,
  family = poisson,
  na.action = na.fail
)
d_nbr_1 <- MuMIn::dredge(
  nbr_1,
  extra = c(r2 = function(x) round(r.squaredGLMM(x)[1, c(1, 2)], 3))
)

## 3.5 Interaction effects ----
in_1 <- lme4::glmer(
  richness ~ poly(ss_dst_timelag_nbr, 2, raw = TRUE) *
    dNBR_perc +
    (1 | HFI_ID / survey_year),
  data = d,
  family = poisson,
  na.action = na.fail
)
d_in_1 <- MuMIn::dredge(
  in_1,
  extra = c(r2 = function(x) round(r.squaredGLMM(x)[1, c(1, 2)], 3))
)

## 3.6 Global model ----
gm1 <- lme4::glmer(
  richness ~ poly(ss_dst_timelag_nbr, 2, raw = TRUE) *
    poly(dNBR_perc, 2, raw = TRUE) +
    dist_to_edge +
    Coniferous +
    Exposed_Barren_land +
    Herbs +
    Mixedwood +
    Shrubs +
    Water +
    canopy_standard_deviation +
    lat +
    (1 | HFI_ID / survey_year) +
    offset(log(sampling_intensity)),
  data = d,
  family = poisson,
  na.action = na.fail,
  control = glmerControl(
    optimizer = "bobyqa",
    optCtrl = list(maxfun = 1e9)
  )
)

richness_dredge <- MuMIn::dredge(
  gm1,
  fixed = c(
    paste(
      "poly(ss_dst_timelag_nbr,2, raw=TRUE) *",
      "poly(dNBR_perc,2, raw=TRUE)"
    ),
    "offset(log(sampling_intensity))"
  ),
  extra = c(r2 = function(x) round(r.squaredGLMM(x)[1, c(1, 2)], 3))
)

save(
  richness_dredge,
  file = paste0(
    "2_pipeline/store/models/richness_dredge_",
    Sys.Date(),
    ".rData"
  )
)

# get a subset of top models
richness_dredge_sub <- subset(richness_dredge, delta < 5)
save(
  richness_dredge_sub,
  file = paste0(
    "2_pipeline/store/models/richness_can_dredge_sub_",
    Sys.Date(),
    ".rDATA"
  )
)

# calculate variable importance weights
richness_dredge_imp <- as.data.frame(sw(richness_dredge))
save(
  richness_dredge_imp,
  file = paste0(
    "2_pipeline/store/models/richness_dredge_imp_",
    Sys.Date(),
    ".rDATA"
  )
)

# top model; list variables retained in top models
var <- richness_dredge_sub[1, ] %>%
  as.data.frame() %>%
  dplyr::select(
    -c(
      r2.R2m,
      r2.R2c,
      df,
      logLik,
      AICc,
      delta,
      weight,
      "(Intercept)",
      "offset(log(sampling_intensity))"
    )
  ) %>%
  dplyr::select_if(~ !any(is.na(.))) %>%
  dplyr::select(-contains("dNBR_perc")) %>%
  dplyr::select(-contains("ss_dst_timelag_nbr")) %>%
  colnames()

richness_m1 <- lme4::glmer(
  richness ~ poly(ss_dst_timelag_nbr, 2, raw = TRUE) *
    poly(dNBR_perc, 2, raw = TRUE) +
    Exposed_Barren_land +
    Herbs +
    Shrubs +
    Water +
    canopy_standard_deviation +
    (1 | HFI_ID / survey_year) +
    offset(log(sampling_intensity)),
  data = d,
  family = poisson,
  na.action = na.fail,
  control = glmerControl(
    optimizer = "bobyqa",
    optCtrl = list(maxfun = 1e9)
  )
)

save(
  richness_m1,
  file = paste0(
    "3_output/models/richness_m1_",
    Sys.Date(),
    ".rData"
  )
)

richness_m2 <- lme4::glmer(
  richness ~ poly(ss_dst_timelag_nbr, 2, raw = TRUE) *
    dNBR_perc +
    Exposed_Barren_land +
    Herbs +
    Shrubs +
    Water +
    canopy_standard_deviation +
    scale(sampling_intensity) +
    (1 | HFI_ID / survey_year),
  data = d,
  family = poisson,
  na.action = na.fail,
  control = glmerControl(
    optimizer = "bobyqa",
    optCtrl = list(maxfun = 1e9)
  )
)

save(
  richness_m2,
  file = paste0(
    "3_output/models/richness_m2_",
    Sys.Date(),
    ".rData"
  )
)

## 3.7 Diagnostic plots ----
model_performance(richness_m2)
plot(allEffects(richness_m1))
performance::check_model(richness_m1)

## 3.8 Plot interactions ----
# unscale predictors from stored scale/center attributes
sc_1 <- attr(d$ss_dst_timelag_nbr, "scaled:scale")
ce_1 <- attr(d$ss_dst_timelag_nbr, "scaled:center")

sc_2 <- attr(d$dNBR_perc, "scaled:scale")
ce_2 <- attr(d$dNBR_perc, "scaled:center")


pred_rich_m2 <- ggpredict(
  richness_m2,
  terms = c("ss_dst_timelag_nbr [all]", "dNBR_perc [all]")
) %>%
  as_tibble() %>%
  mutate(aa = as.numeric(as.character(group)) * sc_2 + ce_2) %>%
  filter(aa <= 1) %>%
  mutate(timelag = x * sc_1 + ce_1) %>%
  mutate(
    g = ifelse(
      (aa < 1 & aa > .95),
      100,
      ifelse(
        (aa < .95 & aa > .85),
        95,
        ifelse(
          (aa < .85 & aa > .75),
          85,
          ifelse(
            (aa < .75 & aa > .65),
            75,
            ifelse(
              (aa < .65 & aa > .55),
              65,
              ifelse(
                (aa < .55 & aa > .45),
                55,
                ifelse(
                  (aa < .45 & aa > .35),
                  45,
                  ifelse(
                    (aa < .35 & aa > .25),
                    35,
                    ifelse((aa < .25 & aa > .05), 25, 0)
                  )
                )
              )
            )
          )
        )
      )
    )
  ) %>%
  mutate(response = "Richness")

save(
  pred_rich_m2,
  file = paste0(
    "3_output/model_predictions/rich_m2_",
    Sys.Date(),
    ".rData"
  )
)

pred_rich <- ggpredict(
  richness_m1,
  terms = c("ss_dst_timelag_nbr [all]", "dNBR_perc [all]")
) %>%
  as_tibble() %>%
  mutate(aa = as.numeric(as.character(group)) * sc_2 + ce_2) %>%
  mutate(timelag = x * sc_1 + ce_1) %>%
  mutate(
    g = ifelse(
      (aa < 1 & aa > .95),
      100,
      ifelse(
        (aa < .95 & aa > .85),
        95,
        ifelse(
          (aa < .85 & aa > .75),
          85,
          ifelse(
            (aa < .75 & aa > .65),
            75,
            ifelse(
              (aa < .65 & aa > .55),
              65,
              ifelse(
                (aa < .55 & aa > .45),
                55,
                ifelse(
                  (aa < .45 & aa > .35),
                  45,
                  ifelse(
                    (aa < .35 & aa > .25),
                    35,
                    ifelse((aa < .25 & aa > .05), 25, 0)
                  )
                )
              )
            )
          )
        )
      )
    )
  ) %>%
  mutate(response = "Richness")

save(
  pred_rich,
  file = paste0(
    "3_output/model_predictions/rich_",
    Sys.Date(),
    ".rData"
  )
)

gg1 <- (ggplot(pred_rich_m2) +
  aes(
    timelag,
    predicted,
    ymin = conf.low,
    ymax = conf.high,
    colour = factor(g)
  ) +
  xlim(0, 25) +
  scale_color_manual(
    values = c(
      "#c6dbef",
      "#9ecae1",
      "#6baed6",
      "#4292c6",
      "#2171b5",
      "#08519c",
      "#08306b",
      "#08256b",
      "#08256f"
    )
  ) +
  stat_smooth(method = "lm", formula = y ~ poly(x, 2), se = TRUE) +
  labs(
    y = "Songbird richness",
    x = "Time since harvest (yr)",
    color = "NBR disturbance (%)"
  ) +
  # white legend background under the geom_smooth CI ribbon
  guides(color = guide_legend(override.aes = list(fill = NA))) +
  theme(
    panel.background = element_blank(),
    legend.key = element_rect(colour = "transparent", fill = "white"),
    axis.ticks = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, size = .2),
    axis.title.y = element_text(
      margin = margin(t = 0, r = 10, b = 0, l = 0)
    ),
    axis.title.x = element_text(
      margin = margin(t = 10, r = 0, b = 0, l = 0)
    ),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "right",
    strip.background = element_rect(fill = "white")
  ))

gg1
ggsave(
  gg1,
  filename = paste0("3_output/figures/time_nbrDist_richness.png"),
  width = 7,
  height = 4
)


# 4. Shannon diversity ----

## 4.1 Prepare data ----
d <- data %>%
  dplyr::select(-c(Snow_Ice, Unclassified, Bryoids)) %>%
  dplyr::select(-c(menhIndx:margIndx, brill:RaoQ)) %>%
  filter(shan > 0) %>%
  filter(!is.na(shan)) %>%
  dplyr::filter(!is.na(area))

## 4.2 Distribution of response ----
# evaluate the response distribution
fit_g <- fitdist(d$shan, "gamma")
fit_ln <- fitdist(d$shan, "lnorm")
fit_b <- fitdist(d$shan, "beta")
fit_w <- fitdist(d$shan, "weibull")
fit_norm <- fitdist(d$shan, "norm")

par(mfrow = c(2, 2))
plot.legend <- c("Weibull", "gamma", "lognormal", "normal")
denscomp(list(fit_w, fit_g, fit_ln, fit_norm), legendtext = plot.legend)
cdfcomp(list(fit_w, fit_g, fit_ln, fit_norm), legendtext = plot.legend)
qqcomp(list(fit_w, fit_g, fit_ln, fit_norm), legendtext = plot.legend)
ppcomp(list(fit_w, fit_g, fit_ln, fit_norm), legendtext = plot.legend)

gofstat(fit_norm)
gofstat(fit_g)
gofstat(fit_ln)
gofstat(fit_w)
# Gamma

## 4.3 Nonlinear effects ----
# RdNBR
nmp1 <- lme4::glmer(
  shan ~ dNBR_perc + (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.exclude
)

nmp2 <- lme4::glmer(
  shan ~ poly(dNBR_perc, 2) + (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.exclude,
  control = glmerControl(optCtrl = list(maxfun = 1e9))
)
nmp3 <- lme4::glmer(
  shan ~ poly(dNBR_perc, 3) + (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.exclude
)

nmp4 <- lme4::glmer(
  shan ~ poly(dNBR_perc, 4) + (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.exclude
)

print(AIC(nmp1, nmp2, nmp3, nmp4))

sc_1 <- attr(d$dNBR_perc, "scaled:scale")
ce_1 <- attr(d$dNBR_perc, "scaled:center")

# make predictions from model using ggpredict
dd2 <- ggpredict(nmp2, terms = c("dNBR_perc [all]")) %>%
  as_tibble() %>%
  mutate(x = x * sc_1 + ce_1)

ggplot(dd2) +
  aes(x, predicted, ymin = conf.low, ymax = conf.high) +
  stat_smooth(method = "lm", formula = y ~ poly(x, 3), se = TRUE)
# nmp2

## ss_dst_timelag

nmp9 <- lme4::glmer(
  shan ~ ss_dst_timelag_nbr + (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.exclude,
  control = glmerControl(optCtrl = list(maxfun = 1e9))
)

nmp10 <- lme4::glmer(
  shan ~ poly(ss_dst_timelag_nbr, 2) + (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.exclude,
  control = glmerControl(optCtrl = list(maxfun = 1e9))
)

nmp11 <- lme4::glmer(
  shan ~ poly(ss_dst_timelag_nbr, 3) + (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.exclude
)

nmp12 <- lme4::glmer(
  shan ~ poly(ss_dst_timelag_nbr, 4) + (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.exclude,
  control = glmerControl(optCtrl = list(maxfun = 1e9))
)

print(AIC(nmp9, nmp10, nmp11, nmp12))

sc_1 <- attr(d$ss_dst_timelag_nbr, "scaled:scale")
ce_1 <- attr(d$ss_dst_timelag_nbr, "scaled:center")

# make predictions from model using ggpredict
dd2 <- ggpredict(nmp11, terms = c("ss_dst_timelag_nbr [all]")) %>%
  as_tibble() %>%
  mutate(x = x * sc_1 + ce_1)

ggplot(dd2) +
  aes(x, predicted, ymin = conf.low, ymax = conf.high) +
  stat_smooth(method = "lm", formula = y ~ poly(x, 3), se = TRUE)

# nmp11

## 4.4 Interaction effects ----
in_1 <- lme4::glmer(
  shan ~ poly(ss_dst_timelag_nbr, 3, raw = TRUE) *
    poly(dNBR_perc, 2) +
    (1 | HFI_ID / survey_year),
  data = d,
  family = gaussian(link = log),
  na.action = na.fail
)
d_in_1 <- MuMIn::dredge(
  in_1,
  extra = c(r2 = function(x) round(r.squaredGLMM(x)[1, c(1, 2)], 3))
)

model_performance(in_1)
r2(in_1)

## 4.5 Global model ----
gm1 <- lme4::glmer(
  shan ~ poly(ss_dst_timelag_nbr, 2, raw = TRUE) *
    poly(dNBR_perc, 2, raw = TRUE) +
    dist_to_edge +
    Coniferous +
    Exposed_Barren_land +
    Herbs +
    Mixedwood +
    Shrubs +
    Water +
    canopy_standard_deviation +
    lat +
    (1 | HFI_ID / survey_year) +
    offset(log(sampling_intensity)),
  data = d,
  family = Gamma(link = log),
  na.action = na.fail,
  control = glmerControl(
    optimizer = "bobyqa",
    optCtrl = list(maxfun = 1e9)
  )
)

shan_dredge <- MuMIn::dredge(
  gm1,
  fixed = c(
    paste0(
      "poly(dNBR_perc, 2, raw = TRUE):",
      "poly(ss_dst_timelag_nbr, 2, raw = TRUE)"
    ),
    "offset(log(sampling_intensity))"
  ),
  extra = c(r2 = function(x) round(r.squaredGLMM(x)[1, c(1, 2)], 3))
)

save(
  shan_dredge,
  file = paste0(
    "2_pipeline/store/models/shan_dredge_",
    Sys.Date(),
    ".rData"
  )
)

# get a subset of top models
shan_dredge_sub <- subset(shan_dredge, delta < 5)
save(
  shan_dredge_sub,
  file = paste0(
    "2_pipeline/store/models/shan_can_dredge_sub_",
    Sys.Date(),
    ".rDATA"
  )
)

# calculate variable importance weights

shan_dredge_imp <- as.data.frame(sw(shan_dredge))
save(
  shan_dredge_imp,
  file = paste0(
    "2_pipeline/store/models/shan_dredge_imp_",
    Sys.Date(),
    ".rDATA"
  )
)

# top model; list variables retained in top models
var <- shan_dredge_sub[1, ] %>%
  as.data.frame() %>%
  dplyr::select(
    -c(
      r2.R2m,
      r2.R2c,
      df,
      logLik,
      AICc,
      delta,
      weight,
      "(Intercept)",
      "offset(log(sampling_intensity))"
    )
  ) %>%
  dplyr::select_if(~ !any(is.na(.))) %>%
  dplyr::select(-contains("dNBR_perc")) %>%
  dplyr::select(-contains("ss_dst_timelag_nbr")) %>%
  colnames()


shan_m1 <- lme4::glmer(
  shan ~ poly(ss_dst_timelag_nbr, 2, raw = TRUE) *
    dNBR_perc +
    Shrubs +
    Exposed_Barren_land +
    Water +
    canopy_standard_deviation +
    (1 | HFI_ID / survey_year) +
    offset(log(sampling_intensity)),
  data = d,
  family = Gamma(link = log),
  na.action = na.fail,
  control = glmerControl(
    optimizer = "bobyqa",
    optCtrl = list(maxfun = 1e9)
  )
)

save(
  shan_m1,
  file = paste0(
    "3_output/models/shan_m1_",
    Sys.Date(),
    ".rData"
  )
)

shan_m2 <- lme4::glmer(
  shan ~ poly(ss_dst_timelag_nbr, 2, raw = TRUE) +
    poly(dNBR_perc, 2) +
    Shrubs +
    Exposed_Barren_land +
    Water +
    canopy_standard_deviation +
    scale(sampling_intensity) +
    (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.fail,
  control = glmerControl(
    optimizer = "bobyqa",
    optCtrl = list(maxfun = 1e9)
  )
)

save(
  shan_m2,
  file = paste0(
    "3_output/models/shan_m2_",
    Sys.Date(),
    ".rData"
  )
)

## 4.6 Diagnostic plots ----
model_performance(shan_m2)
plot(allEffects(shan_m1))
performance::check_model(shan_m1)

## 4.7 Plot interactions ----
# unscale predictors from stored scale/center attributes
sc_1 <- attr(d$ss_dst_timelag_nbr, "scaled:scale")
ce_1 <- attr(d$ss_dst_timelag_nbr, "scaled:center")

sc_2 <- attr(d$dNBR_perc, "scaled:scale")
ce_2 <- attr(d$dNBR_perc, "scaled:center")

# make predictions from model using ggpredict
pred_shan_m2 <- ggpredict(
  shan_m2,
  terms = c("ss_dst_timelag_nbr [all]", "dNBR_perc [all]"),
  ci.lvl = 0.95
) %>%
  as_tibble() %>%
  mutate(aa = as.numeric(as.character(group)) * sc_2 + ce_2) %>%
  mutate(timelag = x * sc_1 + ce_1) %>%
  mutate(
    g = ifelse(
      (aa < 1 & aa > .95),
      100,
      ifelse(
        (aa < .95 & aa > .85),
        95,
        ifelse(
          (aa < .85 & aa > .75),
          85,
          ifelse(
            (aa < .75 & aa > .65),
            75,
            ifelse(
              (aa < .65 & aa > .55),
              65,
              ifelse(
                (aa < .55 & aa > .45),
                55,
                ifelse(
                  (aa < .45 & aa > .35),
                  45,
                  ifelse(
                    (aa < .35 & aa > .25),
                    35,
                    ifelse((aa < .25 & aa > .05), 25, 0)
                  )
                )
              )
            )
          )
        )
      )
    )
  ) %>%
  mutate(response = "Shannon diversity")

save(
  pred_shan_m2,
  file = paste0(
    "3_output/model_predictions/pred_shan_m2_",
    Sys.Date(),
    ".rData"
  )
)

pred_shan <- ggpredict(
  shan_m1,
  terms = c("ss_dst_timelag_nbr [all]", "dNBR_perc [all]"),
  ci.lvl = 0.95
) %>%
  as_tibble() %>%
  mutate(aa = as.numeric(as.character(group)) * sc_2 + ce_2) %>%
  mutate(timelag = x * sc_1 + ce_1) %>%
  mutate(
    g = ifelse(
      (aa < 1 & aa > .95),
      100,
      ifelse(
        (aa < .95 & aa > .85),
        95,
        ifelse(
          (aa < .85 & aa > .75),
          85,
          ifelse(
            (aa < .75 & aa > .65),
            75,
            ifelse(
              (aa < .65 & aa > .55),
              65,
              ifelse(
                (aa < .55 & aa > .45),
                55,
                ifelse(
                  (aa < .45 & aa > .35),
                  45,
                  ifelse(
                    (aa < .35 & aa > .25),
                    35,
                    ifelse((aa < .25 & aa > .05), 25, 0)
                  )
                )
              )
            )
          )
        )
      )
    )
  ) %>%
  mutate(response = "Shannon diversity")


save(
  pred_shan,
  file = paste0(
    "3_output/model_predictions/pred_shan_",
    Sys.Date(),
    ".rData"
  )
)

gg1 <- (ggplot(pred_shan_m2) +
  aes(
    timelag,
    predicted,
    ymin = conf.low,
    ymax = conf.high,
    colour = factor(g)
  ) +
  xlim(0, 25) +
  scale_color_manual(
    values = c(
      "#c6dbef",
      "#9ecae1",
      "#6baed6",
      "#4292c6",
      "#2171b5",
      "#08519c",
      "#08306b",
      "#08256b",
      "#08256f"
    )
  ) +
  stat_smooth(method = "lm", formula = y ~ poly(x, 3), se = TRUE) +
  labs(
    y = "Songbird shan",
    x = "Time since harvest (yr)",
    color = "NBR disturbance (%)"
  ) +
  # white legend background under the geom_smooth CI ribbon
  guides(color = guide_legend(override.aes = list(fill = NA))) +
  theme(
    panel.background = element_blank(),
    legend.key = element_rect(colour = "transparent", fill = "white"),
    axis.ticks = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, size = .2),
    axis.title.y = element_text(
      margin = margin(t = 0, r = 10, b = 0, l = 0)
    ),
    axis.title.x = element_text(
      margin = margin(t = 10, r = 0, b = 0, l = 0)
    ),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "right",
    strip.background = element_rect(fill = "white")
  ))
gg1
ggsave(
  gg1,
  filename = paste0("3_output/figures/time_nbrDist_shan.png"),
  width = 7,
  height = 4
)


# 5. FRic ----

## 5.1 Prepare data ----
d <- data %>%
  dplyr::select(-c(Snow_Ice, Unclassified, Bryoids)) %>%
  dplyr::select(-c(richness:sing.sp, qual.FRic:RaoQ)) %>%
  dplyr::filter(!is.na(FRic)) %>%
  dplyr::filter(!is.na(area))

## 5.2 Distribution of response ----
# evaluate the response distribution
fit_g <- fitdist(d$FRic, "gamma")
fit_ln <- fitdist(d$FRic, "lnorm")
fit_b <- fitdist(d$FRic, "beta")
fit_w <- fitdist(d$FRic, "weibull")
fit_norm <- fitdist(d$FRic, "norm")

par(mfrow = c(2, 2))
plot.legend <- c("Weibull", "gamma", "lognormal", "normal")
denscomp(list(fit_w, fit_g, fit_ln, fit_norm), legendtext = plot.legend)
cdfcomp(list(fit_w, fit_g, fit_ln, fit_norm), legendtext = plot.legend)
qqcomp(list(fit_w, fit_g, fit_ln, fit_norm), legendtext = plot.legend)
ppcomp(list(fit_w, fit_g, fit_ln, fit_norm), legendtext = plot.legend)

gofstat(fit_norm)
gofstat(fit_g)
gofstat(fit_ln)
gofstat(fit_w)
# Gamma

## 5.3 Nonlinear effects ----
# RdNBR
nmp1 <- lme4::glmer(
  FRic ~ dNBR_perc + (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.exclude
)

nmp2 <- lme4::glmer(
  FRic ~ poly(dNBR_perc, 2) + (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.exclude,
  control = glmerControl(optCtrl = list(maxfun = 1e9))
)

nmp3 <- lme4::glmer(
  FRic ~ poly(dNBR_perc, 3) + (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.exclude
)

nmp4 <- lme4::glmer(
  FRic ~ poly(dNBR_perc, 4) + (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.exclude
)

print(AIC(nmp1, nmp2, nmp3, nmp4))

sc_1 <- attr(d$dNBR_perc, "scaled:scale")
ce_1 <- attr(d$dNBR_perc, "scaled:center")

# make predictions from model using ggpredict
dd2 <- ggpredict(nmp2, terms = c("dNBR_perc [all]")) %>%
  as_tibble() %>%
  mutate(x = x * sc_1 + ce_1)

ggplot(dd2) +
  aes(x, predicted, ymin = conf.low, ymax = conf.high) +
  stat_smooth(method = "lm", formula = y ~ poly(x, 3), se = TRUE)
# nmp3

## ss_dst_timelag

nmp9 <- lme4::glmer(
  FRic ~ ss_dst_timelag_nbr + (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.exclude,
  control = glmerControl(optCtrl = list(maxfun = 1e9))
)

nmp10 <- lme4::glmer(
  FRic ~ poly(ss_dst_timelag_nbr, 2) + (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.exclude,
  control = glmerControl(optCtrl = list(maxfun = 1e9))
)

nmp11 <- lme4::glmer(
  FRic ~ poly(ss_dst_timelag_nbr, 3) + (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.exclude
)

nmp12 <- lme4::glmer(
  FRic ~ poly(ss_dst_timelag_nbr, 4) + (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.exclude,
  control = glmerControl(optCtrl = list(maxfun = 1e9))
)

print(AIC(nmp9, nmp10, nmp11, nmp12))

sc_1 <- attr(d$ss_dst_timelag_nbr, "scaled:scale")
ce_1 <- attr(d$ss_dst_timelag_nbr, "scaled:center")

# make predictions from model using ggpredict
dd2 <- ggpredict(nmp10, terms = c("ss_dst_timelag_nbr [all]")) %>%
  as_tibble() %>%
  mutate(x = x * sc_1 + ce_1)

ggplot(dd2) +
  aes(x, predicted, ymin = conf.low, ymax = conf.high) +
  stat_smooth(method = "lm", formula = y ~ poly(x, 3), se = TRUE)

# nmp11

## 5.4 Interaction effects ----
in_1 <- lme4::glmer(
  FRic ~ poly(ss_dst_timelag_nbr, 3, raw = TRUE) *
    poly(dNBR_perc, 3) +
    (1 | HFI_ID / survey_year),
  data = d,
  family = gaussian(link = log),
  na.action = na.fail
)
d_in_1 <- MuMIn::dredge(
  in_1,
  extra = c(r2 = function(x) round(r.squaredGLMM(x)[1, c(1, 2)], 3))
)

model_performance(in_1)
r2(in_1)

## 5.5 Global model ----
gm1 <- lme4::glmer(
  FRic ~ poly(ss_dst_timelag_nbr, 2, raw = TRUE) *
    poly(dNBR_perc, 2, raw = TRUE) +
    dist_to_edge +
    Coniferous +
    Exposed_Barren_land +
    Herbs +
    Mixedwood +
    Shrubs +
    Water +
    canopy_standard_deviation +
    lat +
    (1 | HFI_ID / survey_year) +
    offset(log(sampling_intensity)),
  data = d,
  family = Gamma(link = log),
  na.action = na.fail,
  control = glmerControl(
    optimizer = "bobyqa",
    optCtrl = list(maxfun = 1e9)
  )
)

summary(gm1)

FRic_dredge <- MuMIn::dredge(
  gm1,
  fixed = c(
    paste0(
      "poly(dNBR_perc, 2, raw = TRUE):",
      "poly(ss_dst_timelag_nbr, 2, raw = TRUE)"
    ),
    "offset(log(sampling_intensity))"
  ),
  extra = c(r2 = function(x) round(r.squaredGLMM(x)[1, c(1, 2)], 3))
)

save(
  FRic_dredge,
  file = paste0(
    "2_pipeline/store/models/FRic_dredge_",
    Sys.Date(),
    ".rData"
  )
)

# get a subset of top models
FRic_dredge_sub <- subset(FRic_dredge, delta < 5)
save(
  FRic_dredge_sub,
  file = paste0(
    "2_pipeline/store/models/FRic_can_dredge_sub_",
    Sys.Date(),
    ".rDATA"
  )
)

## calculate variable importance weights

FRic_dredge_imp <- as.data.frame(sw(FRic_dredge))
save(
  FRic_dredge_imp,
  file = paste0(
    "2_pipeline/store/models/FRic_dredge_imp_",
    Sys.Date(),
    ".rDATA"
  )
)

# top model; list variables retained in top models
var <- FRic_dredge_sub[5, ] %>%
  as.data.frame() %>%
  dplyr::select(
    -c(
      r2.R2m,
      r2.R2c,
      df,
      logLik,
      AICc,
      delta,
      weight,
      "(Intercept)",
      "offset(log(sampling_intensity))"
    )
  ) %>%
  dplyr::select_if(~ !any(is.na(.))) %>%
  dplyr::select(-contains("dNBR_perc")) %>%
  dplyr::select(-contains("ss_dst_timelag_nbr")) %>%
  colnames()

FRic_m1 <- lme4::glmer(
  FRic ~ poly(ss_dst_timelag_nbr, 2, raw = TRUE) *
    dNBR_perc +
    dist_to_edge +
    Herbs +
    Water +
    Shrubs +
    (1 | HFI_ID / survey_year) +
    offset(log(sampling_intensity)),
  data = d,
  family = Gamma(link = log),
  na.action = na.fail,
  control = glmerControl(
    optimizer = "bobyqa",
    optCtrl = list(maxfun = 1e9)
  )
)

save(
  FRic_m1,
  file = paste0(
    "3_output/models/FRic_m1_",
    Sys.Date(),
    ".rData"
  )
)

FRic_m2 <- lme4::glmer(
  FRic ~ poly(ss_dst_timelag_nbr, 2, raw = TRUE) *
    dNBR_perc +
    Herbs +
    Water +
    Shrubs +
    scale(sampling_intensity) +
    (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.fail,
  control = glmerControl(
    optimizer = "bobyqa",
    optCtrl = list(maxfun = 1e9)
  )
)

save(
  FRic_m2,
  file = paste0(
    "3_output/models/FRic_m2_",
    Sys.Date(),
    ".rData"
  )
)

## 5.6 Diagnostic plots ----
model_performance(FRic_m21)
plot(allEffects(FRic_m1))
performance::check_model(FRic_m1)

## 5.7 Plot interactions ----
# unscale predictors from stored scale/center attributes
sc_1 <- attr(d$ss_dst_timelag_nbr, "scaled:scale")
ce_1 <- attr(d$ss_dst_timelag_nbr, "scaled:center")

sc_2 <- attr(d$dNBR_perc, "scaled:scale")
ce_2 <- attr(d$dNBR_perc, "scaled:center")

# make predictions from model using ggpredict

pred_FRic_m2 <- ggpredict(
  FRic_m2,
  terms = c("ss_dst_timelag_nbr [all]", "dNBR_perc [all]")
) %>%
  as_tibble() %>%
  mutate(aa = as.numeric(as.character(group)) * sc_2 + ce_2) %>%
  mutate(timelag = x * sc_1 + ce_1) %>%
  mutate(
    g = ifelse(
      (aa < 1 & aa > .95),
      100,
      ifelse(
        (aa < .95 & aa > .85),
        95,
        ifelse(
          (aa < .85 & aa > .75),
          85,
          ifelse(
            (aa < .75 & aa > .65),
            75,
            ifelse(
              (aa < .65 & aa > .55),
              65,
              ifelse(
                (aa < .55 & aa > .45),
                55,
                ifelse(
                  (aa < .45 & aa > .35),
                  45,
                  ifelse(
                    (aa < .35 & aa > .25),
                    35,
                    ifelse((aa < .25 & aa > .05), 25, 0)
                  )
                )
              )
            )
          )
        )
      )
    )
  ) %>%
  mutate(response = "Functional Richness")


save(
  pred_FRic_m2,
  file = paste0(
    "3_output/model_predictions/pred_FRic_m2_",
    Sys.Date(),
    ".rData"
  )
)


pred_FRic <- ggpredict(
  FRic_m1,
  terms = c("ss_dst_timelag_nbr [all]", "dNBR_perc [all]")
) %>%
  as_tibble() %>%
  mutate(aa = as.numeric(as.character(group)) * sc_2 + ce_2) %>%
  mutate(timelag = x * sc_1 + ce_1) %>%
  mutate(
    g = ifelse(
      (aa < 1 & aa > .95),
      100,
      ifelse(
        (aa < .95 & aa > .85),
        95,
        ifelse(
          (aa < .85 & aa > .75),
          85,
          ifelse(
            (aa < .75 & aa > .65),
            75,
            ifelse(
              (aa < .65 & aa > .55),
              65,
              ifelse(
                (aa < .55 & aa > .45),
                55,
                ifelse(
                  (aa < .45 & aa > .35),
                  45,
                  ifelse(
                    (aa < .35 & aa > .25),
                    35,
                    ifelse((aa < .25 & aa > .05), 25, 0)
                  )
                )
              )
            )
          )
        )
      )
    )
  ) %>%
  mutate(response = "Functional Richness")


save(
  pred_FRic,
  file = paste0(
    "3_output/model_predictions/pred_FRic_",
    Sys.Date(),
    ".rData"
  )
)


gg1 <- (ggplot(dd2) +
  aes(
    timelag,
    predicted,
    ymin = conf.low,
    ymax = conf.high,
    colour = factor(g)
  ) +
  xlim(0, 25) +
  scale_color_manual(
    values = c(
      "#c6dbef",
      "#9ecae1",
      "#6baed6",
      "#4292c6",
      "#2171b5",
      "#08519c",
      "#08306b",
      "#08256b",
      "#08256f"
    )
  ) +
  stat_smooth(method = "lm", formula = y ~ poly(x, 3), se = TRUE) +
  labs(
    y = "Songbird FRic",
    x = "Time since harvest (yr)",
    color = "NBR disturbance (%)"
  ) +
  # white legend background under the geom_smooth CI ribbon
  guides(color = guide_legend(override.aes = list(fill = NA))) +
  theme(
    panel.background = element_blank(),
    legend.key = element_rect(colour = "transparent", fill = "white"),
    axis.ticks = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, size = .2),
    axis.title.y = element_text(
      margin = margin(t = 0, r = 10, b = 0, l = 0)
    ),
    axis.title.x = element_text(
      margin = margin(t = 10, r = 0, b = 0, l = 0)
    ),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "right",
    strip.background = element_rect(fill = "white")
  ))
gg1
ggsave(
  gg1,
  filename = paste0("3_output/figures/time_nbrDist_FRic.png"),
  width = 7,
  height = 4
)


# 6. FEve ----

## 6.1 Prepare data ----
d <- data %>%
  dplyr::select(-c(Snow_Ice, Unclassified, Bryoids)) %>%
  dplyr::select(-c(richness:qual.FRic, FDiv:RaoQ)) %>%
  filter(!is.na(FEve)) %>%
  dplyr::filter(!is.na(area))

## 6.2 Distribution of response ----
# evaluate the response distribution
fit_g <- fitdist(d$FEve, "gamma")
fit_ln <- fitdist(d$FEve, "lnorm")
fit_b <- fitdist(d$FEve, "beta")
fit_w <- fitdist(d$FEve, "weibull")
fit_norm <- fitdist(d$FEve, "norm")

par(mfrow = c(2, 2))
plot.legend <- c("Weibull", "gamma", "lognormal", "normal")
denscomp(list(fit_w, fit_g, fit_ln, fit_norm), legendtext = plot.legend)
cdfcomp(list(fit_w, fit_g, fit_ln, fit_norm), legendtext = plot.legend)
qqcomp(list(fit_w, fit_g, fit_ln, fit_norm), legendtext = plot.legend)
ppcomp(list(fit_w, fit_g, fit_ln, fit_norm), legendtext = plot.legend)

gofstat(fit_norm)
gofstat(fit_g)
gofstat(fit_ln)
gofstat(fit_w)
# Gamma

## 6.3 Nonlinear effects ----
# RdNBR
nmp1 <- lme4::glmer(
  FEve ~ dNBR_perc + (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.exclude
)

nmp2 <- lme4::glmer(
  FEve ~ poly(dNBR_perc, 2) + (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.exclude,
  control = glmerControl(optCtrl = list(maxfun = 1e9))
)

nmp3 <- lme4::glmer(
  FEve ~ poly(dNBR_perc, 3) + (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.exclude
)

nmp4 <- lme4::glmer(
  FEve ~ poly(dNBR_perc, 4) + (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.exclude
)

print(AIC(nmp1, nmp2, nmp3, nmp4))

sc_1 <- attr(d$dNBR_perc, "scaled:scale")
ce_1 <- attr(d$dNBR_perc, "scaled:center")

# make predictions from model using ggpredict
dd2 <- ggpredict(nmp2, terms = c("dNBR_perc [all]")) %>%
  as_tibble() %>%
  mutate(x = x * sc_1 + ce_1)

ggplot(dd2) +
  aes(x, predicted, ymin = conf.low, ymax = conf.high) +
  stat_smooth(method = "lm", formula = y ~ poly(x, 4), se = TRUE)
# nmp2

## ss_dst_timelag

nmp9 <- lme4::glmer(
  FEve ~ ss_dst_timelag_nbr + (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.exclude,
  control = glmerControl(optCtrl = list(maxfun = 1e9))
)

nmp10 <- lme4::glmer(
  FEve ~ poly(ss_dst_timelag_nbr, 2) + (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.exclude,
  control = glmerControl(optCtrl = list(maxfun = 1e9))
)

nmp11 <- lme4::glmer(
  FEve ~ poly(ss_dst_timelag_nbr, 3) + (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.exclude
)

nmp12 <- lme4::glmer(
  FEve ~ poly(ss_dst_timelag_nbr, 4) + (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.exclude,
  control = glmerControl(optCtrl = list(maxfun = 1e9))
)

print(AIC(nmp9, nmp10, nmp11, nmp12))

sc_1 <- attr(d$ss_dst_timelag_nbr, "scaled:scale")
ce_1 <- attr(d$ss_dst_timelag_nbr, "scaled:center")

# make predictions from model using ggpredict
dd2 <- ggpredict(nmp10, terms = c("ss_dst_timelag_nbr [all]")) %>%
  as_tibble() %>%
  mutate(x = x * sc_1 + ce_1)

ggplot(dd2) +
  aes(x, predicted, ymin = conf.low, ymax = conf.high) +
  stat_smooth(method = "lm", formula = y ~ poly(x, 3), se = TRUE)

# nmp11

## 6.4 Interaction effects ----
in_1 <- lme4::glmer(
  FEve ~ poly(ss_dst_timelag_nbr, 2, raw = TRUE) *
    poly(dNBR_perc, 2) +
    (1 | HFI_ID / survey_year),
  data = d,
  family = gaussian(link = log),
  na.action = na.fail
)
d_in_1 <- MuMIn::dredge(
  in_1,
  extra = c(r2 = function(x) round(r.squaredGLMM(x)[1, c(1, 2)], 3))
)

d_in_1
model_performance(in_1)
r2(in_1)

## 6.5 Global model ----
gm1 <- lme4::glmer(
  FEve ~ poly(ss_dst_timelag_nbr, 2, raw = TRUE) *
    poly(dNBR_perc, 2, raw = TRUE) +
    dist_to_edge +
    Coniferous +
    Exposed_Barren_land +
    Herbs +
    Mixedwood +
    Shrubs +
    Water +
    canopy_standard_deviation +
    lat +
    (1 | HFI_ID / survey_year) +
    offset(log(sampling_intensity)),
  data = d,
  family = Gamma(link = log),
  na.action = na.fail,
  control = glmerControl(
    optimizer = "bobyqa",
    optCtrl = list(maxfun = 1e9)
  )
)

summary(gm1)

FEve_dredge <- MuMIn::dredge(
  gm1,
  fixed = c(
    paste0(
      "poly(dNBR_perc, 2, raw = TRUE):",
      "poly(ss_dst_timelag_nbr, 2, raw = TRUE)"
    ),
    "offset(log(sampling_intensity))"
  ),
  extra = c(r2 = function(x) round(r.squaredGLMM(x)[1, c(1, 2)], 3))
)

save(
  FEve_dredge,
  file = paste0(
    "2_pipeline/store/models/FEve_dredge_",
    Sys.Date(),
    ".rData"
  )
)

# get a subset of top models
FEve_dredge_sub <- subset(FEve_dredge, delta < 5)
save(
  FEve_dredge_sub,
  file = paste0(
    "2_pipeline/store/models/FEve_can_dredge_sub_",
    Sys.Date(),
    ".rDATA"
  )
)

## calculate variable importance weights

FEve_dredge_imp <- as.data.frame(sw(FEve_dredge))
save(
  FEve_dredge_imp,
  file = paste0(
    "2_pipeline/store/models/FEve_dredge_imp_",
    Sys.Date(),
    ".rDATA"
  )
)

# top model; list variables retained in top models
var <- head(FEve_dredge_sub, 2) %>%
  as.data.frame() %>%
  dplyr::select(
    -c(
      r2.R2m,
      r2.R2c,
      df,
      logLik,
      AICc,
      delta,
      weight,
      "(Intercept)",
      "offset(log(sampling_intensity))"
    )
  ) %>%
  dplyr::select_if(~ !any(is.na(.))) %>%
  dplyr::select(-contains("dNBR_perc")) %>%
  dplyr::select(-contains("ss_dst_timelag_nbr")) %>%
  colnames()

FEve_m1 <- lme4::glmer(
  FEve ~ poly(ss_dst_timelag_nbr, 2, raw = TRUE) *
    dNBR_perc +
    Shrubs +
    Water +
    canopy_standard_deviation +
    (1 | HFI_ID / survey_year) +
    offset(log(sampling_intensity)),
  data = d,
  family = Gamma(link = log),
  na.action = na.fail,
  control = glmerControl(
    optimizer = "bobyqa",
    optCtrl = list(maxfun = 1e9)
  )
)

save(
  FEve_m1,
  file = paste0(
    "3_output/models/FEve_m1_",
    Sys.Date(),
    ".rData"
  )
)

FEve_m2 <- lme4::glmer(
  FEve ~ poly(ss_dst_timelag_nbr, 2, raw = TRUE):dNBR_perc +
    canopy_standard_deviation +
    Shrubs +
    Water +
    scale(sampling_intensity) +
    (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.fail,
  control = glmerControl(
    optimizer = "bobyqa",
    optCtrl = list(maxfun = 1e9)
  )
)

save(
  FEve_m2,
  file = paste0(
    "3_output/models/FEve_m2_",
    Sys.Date(),
    ".rData"
  )
)

## 6.6 Diagnostic plots ----
model_performance(FEve_m2)
plot(allEffects(FEve_m1))
performance::check_model(FEve_m1)

## 6.7 Plot interactions ----
# unscale predictors from stored scale/center attributes
sc_1 <- attr(d$ss_dst_timelag_nbr, "scaled:scale")
ce_1 <- attr(d$ss_dst_timelag_nbr, "scaled:center")

sc_2 <- attr(d$dNBR_perc, "scaled:scale")
ce_2 <- attr(d$dNBR_perc, "scaled:center")

# make predictions from model using ggpredict

pred_FEve_m2 <- ggpredict(
  FEve_m2,
  terms = c("ss_dst_timelag_nbr [all]", "dNBR_perc [all]")
) %>%
  as_tibble() %>%
  mutate(aa = as.numeric(as.character(group)) * sc_2 + ce_2) %>%
  mutate(timelag = x * sc_1 + ce_1) %>%
  mutate(
    g = ifelse(
      (aa < 1 & aa > .95),
      100,
      ifelse(
        (aa < .95 & aa > .85),
        95,
        ifelse(
          (aa < .85 & aa > .75),
          85,
          ifelse(
            (aa < .75 & aa > .65),
            75,
            ifelse(
              (aa < .65 & aa > .55),
              65,
              ifelse(
                (aa < .55 & aa > .45),
                55,
                ifelse(
                  (aa < .45 & aa > .35),
                  45,
                  ifelse(
                    (aa < .35 & aa > .25),
                    35,
                    ifelse((aa < .25 & aa > .05), 25, 0)
                  )
                )
              )
            )
          )
        )
      )
    )
  ) %>%
  mutate(response = "Functional Evenness")


save(
  pred_FEve_m2,
  file = paste0(
    "3_output/model_predictions/pred_FEve_m2_",
    Sys.Date(),
    ".rData"
  )
)

pred_FEve <- ggpredict(
  FEve_m1,
  terms = c("ss_dst_timelag_nbr [all]", "dNBR_perc [all]")
) %>%
  as_tibble() %>%
  mutate(aa = as.numeric(as.character(group)) * sc_2 + ce_2) %>%
  mutate(timelag = x * sc_1 + ce_1) %>%
  mutate(
    g = ifelse(
      (aa < 1 & aa > .95),
      100,
      ifelse(
        (aa < .95 & aa > .85),
        95,
        ifelse(
          (aa < .85 & aa > .75),
          85,
          ifelse(
            (aa < .75 & aa > .65),
            75,
            ifelse(
              (aa < .65 & aa > .55),
              65,
              ifelse(
                (aa < .55 & aa > .45),
                55,
                ifelse(
                  (aa < .45 & aa > .35),
                  45,
                  ifelse((aa < .35 & aa > .25), 35, 25)
                )
              )
            )
          )
        )
      )
    )
  ) %>%
  mutate(response = "Functional Evenness")


save(
  pred_FEve,
  file = paste0(
    "3_output/model_predictions/pred_FEve_",
    Sys.Date(),
    ".rData"
  )
)


gg1 <- (ggplot(pred_FEve_m2) +
  aes(
    timelag,
    predicted,
    ymin = conf.low,
    ymax = conf.high,
    colour = factor(g)
  ) +
  xlim(0, 25) +
  scale_color_manual(
    values = c(
      "#c6dbef",
      "#9ecae1",
      "#6baed6",
      "#4292c6",
      "#2171b5",
      "#08519c",
      "#08306b",
      "#08256b",
      "#08256f"
    )
  ) +
  stat_smooth(method = "lm", formula = y ~ poly(x, 3), se = TRUE) +
  labs(
    y = "Songbird FEve",
    x = "Time since harvest (yr)",
    color = "NBR disturbance (%)"
  ) +
  # white legend background under the geom_smooth CI ribbon
  guides(color = guide_legend(override.aes = list(fill = NA))) +
  theme(
    panel.background = element_blank(),
    legend.key = element_rect(colour = "transparent", fill = "white"),
    axis.ticks = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, size = .2),
    axis.title.y = element_text(
      margin = margin(t = 0, r = 10, b = 0, l = 0)
    ),
    axis.title.x = element_text(
      margin = margin(t = 10, r = 0, b = 0, l = 0)
    ),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "right",
    strip.background = element_rect(fill = "white")
  ))
gg1
ggsave(
  gg1,
  filename = paste0("3_output/figures/time_nbrDist_FEve.png"),
  width = 7,
  height = 4
)


# 7. FDiv ----

## 7.1 Prepare data ----
d <- data %>%
  dplyr::select(-c(Snow_Ice, Unclassified, Bryoids)) %>%
  dplyr::select(-c(richness:FEve, FDis:RaoQ)) %>%
  filter(FDiv > 0) %>%
  filter(!is.na(FDiv)) %>%
  dplyr::filter(!is.na(area))

## 7.2 Distribution of response ----
# evaluate the response distribution
fit_g <- fitdist(d$FDiv, "gamma")
fit_ln <- fitdist(d$FDiv, "lnorm")
fit_b <- fitdist(d$FDiv, "beta")
fit_w <- fitdist(d$FDiv, "weibull")
fit_norm <- fitdist(d$FDiv, "norm")

par(mfrow = c(2, 2))
plot.legend <- c("Weibull", "gamma", "lognormal", "normal")
denscomp(list(fit_w, fit_g, fit_ln, fit_norm), legendtext = plot.legend)
cdfcomp(list(fit_w, fit_g, fit_ln, fit_norm), legendtext = plot.legend)
qqcomp(list(fit_w, fit_g, fit_ln, fit_norm), legendtext = plot.legend)
ppcomp(list(fit_w, fit_g, fit_ln, fit_norm), legendtext = plot.legend)

gofstat(fit_norm)
gofstat(fit_g)
gofstat(fit_ln)
gofstat(fit_w)
# Gamma

## 7.3 Nonlinear effects ----
# RdNBR
nmp1 <- lme4::glmer(
  FDiv ~ dNBR_perc + (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.exclude
)

nmp2 <- lme4::glmer(
  FDiv ~ poly(dNBR_perc, 2) + (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.exclude,
  control = glmerControl(optCtrl = list(maxfun = 1e9))
)

nmp3 <- lme4::glmer(
  FDiv ~ poly(dNBR_perc, 3) + (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.exclude
)

nmp4 <- lme4::glmer(
  FDiv ~ poly(dNBR_perc, 4) + (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.exclude
)

print(AIC(nmp1, nmp2, nmp3, nmp4))

sc_1 <- attr(d$dNBR_perc, "scaled:scale")
ce_1 <- attr(d$dNBR_perc, "scaled:center")

# make predictions from model using ggpredict
dd2 <- ggpredict(nmp2, terms = c("dNBR_perc [all]")) %>%
  as_tibble() %>%
  mutate(x = x * sc_1 + ce_1)

ggplot(dd2) +
  aes(x, predicted, ymin = conf.low, ymax = conf.high) +
  stat_smooth(method = "lm", formula = y ~ poly(x, 3), se = TRUE)
# nmp2

## ss_dst_timelag

nmp9 <- lme4::glmer(
  FDiv ~ ss_dst_timelag_nbr + (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.exclude,
  control = glmerControl(optCtrl = list(maxfun = 1e9))
)

nmp10 <- lme4::glmer(
  FDiv ~ poly(ss_dst_timelag_nbr, 2) + (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.exclude,
  control = glmerControl(optCtrl = list(maxfun = 1e9))
)

nmp11 <- lme4::glmer(
  FDiv ~ poly(ss_dst_timelag_nbr, 3) + (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.exclude
)

nmp12 <- lme4::glmer(
  FDiv ~ poly(ss_dst_timelag_nbr, 4) + (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.exclude,
  control = glmerControl(optCtrl = list(maxfun = 1e9))
)

print(AIC(nmp9, nmp10, nmp11, nmp12))

sc_1 <- attr(d$ss_dst_timelag_nbr, "scaled:scale")
ce_1 <- attr(d$ss_dst_timelag_nbr, "scaled:center")

# make predictions from model using ggpredict
dd2 <- ggpredict(nmp10, terms = c("ss_dst_timelag_nbr [all]")) %>%
  as_tibble() %>%
  mutate(x = x * sc_1 + ce_1)

ggplot(dd2) +
  aes(x, predicted, ymin = conf.low, ymax = conf.high) +
  stat_smooth(method = "lm", formula = y ~ poly(x, 3), se = TRUE)

# nmp10

## 7.4 Interaction effects ----
in_1 <- lme4::glmer(
  FDiv ~ poly(ss_dst_timelag_nbr, 3, raw = TRUE) *
    poly(dNBR_perc, 2) +
    (1 | HFI_ID / survey_year),
  data = d,
  family = gaussian(link = log),
  na.action = na.fail
)
d_in_1 <- MuMIn::dredge(
  in_1,
  extra = c(r2 = function(x) round(r.squaredGLMM(x)[1, c(1, 2)], 3))
)

model_performance(in_1)
r2(in_1)

## 7.5 Global model ----
gm1 <- lme4::glmer(
  FDiv ~ poly(ss_dst_timelag_nbr, 3, raw = TRUE) *
    poly(dNBR_perc, 2, raw = TRUE) +
    dist_to_edge +
    Coniferous +
    Exposed_Barren_land +
    Herbs +
    Mixedwood +
    Shrubs +
    Water +
    canopy_standard_deviation +
    lat +
    (1 | HFI_ID / survey_year) +
    offset(log(sampling_intensity)),
  data = d,
  family = Gamma(link = log),
  na.action = na.fail,
  control = glmerControl(
    optimizer = "bobyqa",
    optCtrl = list(maxfun = 1e9)
  )
)

summary(gm1)

FDiv_dredge <- MuMIn::dredge(
  gm1,
  fixed = c(
    paste0(
      "poly(dNBR_perc, 2, raw = TRUE):",
      "poly(ss_dst_timelag_nbr, 2, raw = TRUE)"
    ),
    "offset(log(sampling_intensity))"
  ),
  extra = c(r2 = function(x) round(r.squaredGLMM(x)[1, c(1, 2)], 3))
)

save(
  FDiv_dredge,
  file = paste0(
    "2_pipeline/store/models/FDiv_dredge_",
    Sys.Date(),
    ".rData"
  )
)

# get a subset of top models
FDiv_dredge_sub <- subset(FDiv_dredge, delta < 5)
save(
  FDiv_dredge_sub,
  file = paste0(
    "2_pipeline/store/models/FDiv_can_dredge_sub_",
    Sys.Date(),
    ".rDATA"
  )
)

# calculate variable importance weights
FDiv_dredge_imp <- as.data.frame(sw(FDiv_dredge))
save(
  FDiv_dredge_imp,
  file = paste0(
    "2_pipeline/store/models/FDiv_dredge_imp_",
    Sys.Date(),
    ".rDATA"
  )
)

# top model; list variables retained in top models
var <- FDiv_dredge_sub[7, ] %>%
  as.data.frame() %>%
  dplyr::select(
    -c(
      r2.R2m,
      r2.R2c,
      df,
      logLik,
      AICc,
      delta,
      weight,
      "(Intercept)",
      "offset(log(sampling_intensity))"
    )
  ) %>%
  dplyr::select_if(~ !any(is.na(.))) %>%
  dplyr::select(-contains("dNBR_perc")) %>%
  dplyr::select(-contains("ss_dst_timelag_nbr")) %>%
  colnames()

FDiv_m1 <- lme4::glmer(
  FDiv ~ poly(ss_dst_timelag_nbr, 2, raw = TRUE) *
    dNBR_perc +
    dist_to_edge +
    Shrubs +
    canopy_standard_deviation +
    Water +
    (1 | HFI_ID / survey_year) +
    offset(log(sampling_intensity)),
  data = d,
  family = Gamma(link = log),
  na.action = na.fail,
  control = glmerControl(
    optimizer = "bobyqa",
    optCtrl = list(maxfun = 1e9)
  )
)

save(
  FDiv_m1,
  file = paste0(
    "3_output/models/FDiv_m1_",
    Sys.Date(),
    ".rData"
  )
)

FDiv_m2 <- lme4::glmer(
  FDiv ~ ss_dst_timelag_nbr *
    dNBR_perc +
    dist_to_edge +
    Shrubs +
    canopy_standard_deviation +
    scale(sampling_intensity) +
    (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.fail,
  control = glmerControl(
    optimizer = "bobyqa",
    optCtrl = list(maxfun = 1e9)
  )
)

save(
  FDiv_m2,
  file = paste0(
    "3_output/models/FDiv_m2_",
    Sys.Date(),
    ".rData"
  )
)

## 7.6 Diagnostic plots ----
model_performance(FDiv_m2)
plot(allEffects(FDiv_m1))
performance::check_model(FDiv_m1)

## 7.7 Plot interactions ----
# unscale predictors from stored scale/center attributes
sc_1 <- attr(d$ss_dst_timelag_nbr, "scaled:scale")
ce_1 <- attr(d$ss_dst_timelag_nbr, "scaled:center")

sc_2 <- attr(d$dNBR_perc, "scaled:scale")
ce_2 <- attr(d$dNBR_perc, "scaled:center")

# make predictions from model using ggpredict

pred_FDiv_m2 <- ggpredict(
  FDiv_m2,
  terms = c("ss_dst_timelag_nbr [all]", "dNBR_perc [all]")
) %>%
  as_tibble() %>%
  mutate(aa = as.numeric(as.character(group)) * sc_2 + ce_2) %>%
  mutate(timelag = x * sc_1 + ce_1) %>%
  mutate(
    g = ifelse(
      (aa < 1 & aa > .95),
      100,
      ifelse(
        (aa < .95 & aa > .85),
        95,
        ifelse(
          (aa < .85 & aa > .75),
          85,
          ifelse(
            (aa < .75 & aa > .65),
            75,
            ifelse(
              (aa < .65 & aa > .55),
              65,
              ifelse(
                (aa < .55 & aa > .45),
                55,
                ifelse(
                  (aa < .45 & aa > .35),
                  45,
                  ifelse(
                    (aa < .35 & aa > .25),
                    35,
                    ifelse((aa < .25 & aa > .05), 25, 0)
                  )
                )
              )
            )
          )
        )
      )
    )
  ) %>%
  mutate(response = "Functional Divergence")


save(
  pred_FDiv_m2,
  file = paste0(
    "3_output/model_predictions/pred_FDiv_m2_",
    Sys.Date(),
    ".rData"
  )
)

pred_FDiv <- ggpredict(
  FDiv_m1,
  terms = c("ss_dst_timelag_nbr [all]", "dNBR_perc [all]")
) %>%
  as_tibble() %>%
  mutate(aa = as.numeric(as.character(group)) * sc_2 + ce_2) %>%
  mutate(timelag = x * sc_1 + ce_1) %>%
  mutate(
    g = ifelse(
      (aa < 1 & aa > .95),
      100,
      ifelse(
        (aa < .95 & aa > .85),
        95,
        ifelse(
          (aa < .85 & aa > .75),
          85,
          ifelse(
            (aa < .75 & aa > .65),
            75,
            ifelse(
              (aa < .65 & aa > .55),
              65,
              ifelse(
                (aa < .55 & aa > .45),
                55,
                ifelse(
                  (aa < .45 & aa > .35),
                  45,
                  ifelse(
                    (aa < .35 & aa > .25),
                    35,
                    ifelse((aa < .25 & aa > .05), 25, 0)
                  )
                )
              )
            )
          )
        )
      )
    )
  ) %>%
  mutate(response = "Functional Divergence")

save(
  pred_FDiv,
  file = paste0(
    "3_output/model_predictions/pred_FDiv_",
    Sys.Date(),
    ".rData"
  )
)

gg1 <- (ggplot(pred_FDiv_m2) +
  aes(
    timelag,
    predicted,
    ymin = conf.low,
    ymax = conf.high,
    colour = factor(g)
  ) +
  xlim(0, 25) +
  scale_color_manual(
    values = c(
      "#c6dbef",
      "#9ecae1",
      "#6baed6",
      "#4292c6",
      "#2171b5",
      "#08519c",
      "#08306b",
      "#08256b",
      "#08256f"
    )
  ) +
  stat_smooth(method = "lm", formula = y ~ poly(x, 3), se = TRUE) +
  labs(
    y = "Songbird FDiv",
    x = "Time since harvest (yr)",
    color = "NBR disturbance (%)"
  ) +
  # white legend background under the geom_smooth CI ribbon
  guides(color = guide_legend(override.aes = list(fill = NA))) +
  theme(
    panel.background = element_blank(),
    legend.key = element_rect(colour = "transparent", fill = "white"),
    axis.ticks = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, size = .2),
    axis.title.y = element_text(
      margin = margin(t = 0, r = 10, b = 0, l = 0)
    ),
    axis.title.x = element_text(
      margin = margin(t = 10, r = 0, b = 0, l = 0)
    ),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "right",
    strip.background = element_rect(fill = "white")
  ))
gg1
ggsave(
  gg1,
  filename = paste0("3_output/figures/time_nbrDist_FDiv.png"),
  width = 7,
  height = 4
)


# 8. FDis ----

## 8.1 Prepare data ----
d <- data %>%
  dplyr::select(-c(Snow_Ice, Unclassified, Bryoids)) %>%
  dplyr::select(-c(richness:FDiv, qual.FRic:FDiv, RaoQ)) %>%
  filter(FDis > 0) %>%
  filter(!is.na(FDis)) %>%
  dplyr::filter(!is.na(area))

## 8.2 Distribution of response ----
# evaluate the response distribution
fit_g <- fitdist(d$FDis, "gamma")
fit_ln <- fitdist(d$FDis, "lnorm")
fit_b <- fitdist(d$FDis, "beta")
fit_w <- fitdist(d$FDis, "weibull")
fit_norm <- fitdist(d$FDis, "norm")

par(mfrow = c(2, 2))
plot.legend <- c("Weibull", "gamma", "lognormal", "normal")
denscomp(list(fit_w, fit_g, fit_ln, fit_norm), legendtext = plot.legend)
cdfcomp(list(fit_w, fit_g, fit_ln, fit_norm), legendtext = plot.legend)
qqcomp(list(fit_w, fit_g, fit_ln, fit_norm), legendtext = plot.legend)
ppcomp(list(fit_w, fit_g, fit_ln, fit_norm), legendtext = plot.legend)

gofstat(fit_norm)
gofstat(fit_g)
gofstat(fit_ln)
gofstat(fit_w)
# Gamma

## 8.3 Nonlinear effects ----
# RdNBR
nmp1 <- lme4::glmer(
  FDis ~ dNBR_perc + (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.exclude
)

nmp2 <- lme4::glmer(
  FDis ~ poly(dNBR_perc, 2) + (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.exclude,
  control = glmerControl(optCtrl = list(maxfun = 1e9))
)

nmp3 <- lme4::glmer(
  FDis ~ poly(dNBR_perc, 3) + (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.exclude
)

nmp4 <- lme4::glmer(
  FDis ~ poly(dNBR_perc, 4) + (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.exclude
)

print(AIC(nmp1, nmp2, nmp3, nmp4))

sc_1 <- attr(d$dNBR_perc, "scaled:scale")
ce_1 <- attr(d$dNBR_perc, "scaled:center")

# make predictions from model using ggpredict
dd2 <- ggpredict(nmp2, terms = c("dNBR_perc [all]")) %>%
  as_tibble() %>%
  mutate(x = x * sc_1 + ce_1)

ggplot(dd2) +
  aes(x, predicted, ymin = conf.low, ymax = conf.high) +
  stat_smooth(method = "lm", formula = y ~ poly(x, 3), se = TRUE)
# nmp2

## ss_dst_timelag

nmp9 <- lme4::glmer(
  FDis ~ ss_dst_timelag_nbr + (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.exclude,
  control = glmerControl(optCtrl = list(maxfun = 1e9))
)

nmp10 <- lme4::glmer(
  FDis ~ poly(ss_dst_timelag_nbr, 2) + (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.exclude,
  control = glmerControl(optCtrl = list(maxfun = 1e9))
)

nmp11 <- lme4::glmer(
  FDis ~ poly(ss_dst_timelag_nbr, 3) + (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.exclude
)

nmp12 <- lme4::glmer(
  FDis ~ poly(ss_dst_timelag_nbr, 4) + (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.exclude,
  control = glmerControl(optCtrl = list(maxfun = 1e9))
)

print(AIC(nmp9, nmp10, nmp11, nmp12))

sc_1 <- attr(d$ss_dst_timelag_nbr, "scaled:scale")
ce_1 <- attr(d$ss_dst_timelag_nbr, "scaled:center")

# make predictions from model using ggpredict
dd2 <- ggpredict(nmp10, terms = c("ss_dst_timelag_nbr [all]")) %>%
  as_tibble() %>%
  mutate(x = x * sc_1 + ce_1)

ggplot(dd2) +
  aes(x, predicted, ymin = conf.low, ymax = conf.high) +
  stat_smooth(method = "lm", formula = y ~ poly(x, 3), se = TRUE)

# nmp11

## 8.4 Interaction effects ----
in_1 <- lme4::glmer(
  FDis ~ poly(ss_dst_timelag_nbr, 3, raw = TRUE) *
    poly(dNBR_perc, 2) +
    (1 | HFI_ID / survey_year),
  data = d,
  family = gaussian(link = log),
  na.action = na.fail
)
d_in_1 <- MuMIn::dredge(
  in_1,
  extra = c(r2 = function(x) round(r.squaredGLMM(x)[1, c(1, 2)], 3))
)

model_performance(in_1)
r2(in_1)

## 8.5 Global model ----
gm1 <- lme4::glmer(
  FDis ~ poly(ss_dst_timelag_nbr, 2, raw = TRUE) *
    poly(dNBR_perc, 2, raw = TRUE) +
    dist_to_edge +
    Coniferous +
    Exposed_Barren_land +
    Herbs +
    Mixedwood +
    Shrubs +
    Water +
    canopy_standard_deviation +
    lat +
    (1 | HFI_ID / survey_year) +
    offset(log(sampling_intensity)),
  data = d,
  family = Gamma(link = log),
  na.action = na.fail,
  control = glmerControl(
    optimizer = "bobyqa",
    optCtrl = list(maxfun = 1e9)
  )
)

summary(gm1)

FDis_dredge <- MuMIn::dredge(
  gm1,
  fixed = c(
    paste0(
      "poly(dNBR_perc, 2, raw = TRUE):",
      "poly(ss_dst_timelag_nbr, 2, raw = TRUE)"
    ),
    "offset(log(sampling_intensity))"
  ),
  extra = c(r2 = function(x) round(r.squaredGLMM(x)[1, c(1, 2)], 3))
)

save(
  FDis_dredge,
  file = paste0(
    "2_pipeline/store/models/FDis_dredge_",
    Sys.Date(),
    ".rData"
  )
)

# get a subset of top models
FDis_dredge_sub <- subset(FDis_dredge, delta < 5)
save(
  FDis_dredge_sub,
  file = paste0(
    "2_pipeline/store/models/FDis_can_dredge_sub_",
    Sys.Date(),
    ".rDATA"
  )
)

# calculate variable importance weights
FDis_dredge_imp <- as.data.frame(sw(FDis_dredge))
save(
  FDis_dredge_imp,
  file = paste0(
    "2_pipeline/store/models/FDis_dredge_imp_",
    Sys.Date(),
    ".rDATA"
  )
)

# top model; list variables retained in top models
var <- FDis_dredge_sub[2, ] %>%
  as.data.frame() %>%
  dplyr::select(
    -c(
      r2.R2m,
      r2.R2c,
      df,
      logLik,
      AICc,
      delta,
      weight,
      "(Intercept)",
      "offset(log(sampling_intensity))"
    )
  ) %>%
  dplyr::select_if(~ !any(is.na(.))) %>%
  dplyr::select(-contains("dNBR_perc")) %>%
  dplyr::select(-contains("ss_dst_timelag_nbr")) %>%
  colnames()


FDis_m1 <- lme4::glmer(
  FDis ~ poly(ss_dst_timelag_nbr, 2, raw = TRUE) *
    dNBR_perc +
    dist_to_edge +
    Exposed_Barren_land +
    Shrubs +
    canopy_standard_deviation +
    (1 | HFI_ID / survey_year) +
    offset(log(sampling_intensity)),
  data = d,
  family = Gamma(link = log),
  na.action = na.fail,
  control = glmerControl(
    optimizer = "bobyqa",
    optCtrl = list(maxfun = 1e9)
  )
)

save(
  FDis_m1,
  file = paste0(
    "3_output/models/FDis_m1_",
    Sys.Date(),
    ".rData"
  )
)

FDis_m2 <- lme4::glmer(
  FDis ~ poly(ss_dst_timelag_nbr, 2, raw = TRUE) +
    dNBR_perc +
    dist_to_edge +
    Exposed_Barren_land +
    scale(sampling_intensity) +
    (1 | HFI_ID / survey_year),
  data = d,
  family = Gamma(link = log),
  na.action = na.fail,
  control = glmerControl(
    optimizer = "bobyqa",
    optCtrl = list(maxfun = 1e9)
  )
)

save(
  FDis_m2,
  file = paste0(
    "3_output/models/FDis_m2_",
    Sys.Date(),
    ".rData"
  )
)

## 8.6 Diagnostic plots ----
model_performance(FDis_m2)
plot(allEffects(FDis_m1))
performance::check_model(FDis_m1)

## 8.7 Plot interactions ----
# unscale predictors from stored scale/center attributes
sc_1 <- attr(d$ss_dst_timelag_nbr, "scaled:scale")
ce_1 <- attr(d$ss_dst_timelag_nbr, "scaled:center")

sc_2 <- attr(d$dNBR_perc, "scaled:scale")
ce_2 <- attr(d$dNBR_perc, "scaled:center")

# make predictions from model using ggpredict

pred_FDis_m2 <- ggpredict(
  FDis_m2,
  terms = c("ss_dst_timelag_nbr [all]", "dNBR_perc [all]")
) %>%
  as_tibble() %>%
  mutate(aa = as.numeric(as.character(group)) * sc_2 + ce_2) %>%
  mutate(timelag = x * sc_1 + ce_1) %>%
  mutate(
    g = ifelse(
      (aa < 1 & aa > .95),
      100,
      ifelse(
        (aa < .95 & aa > .85),
        95,
        ifelse(
          (aa < .85 & aa > .75),
          85,
          ifelse(
            (aa < .75 & aa > .65),
            75,
            ifelse(
              (aa < .65 & aa > .55),
              65,
              ifelse(
                (aa < .55 & aa > .45),
                55,
                ifelse(
                  (aa < .45 & aa > .35),
                  45,
                  ifelse(
                    (aa < .35 & aa > .25),
                    35,
                    ifelse((aa < .25 & aa > .05), 25, 0)
                  )
                )
              )
            )
          )
        )
      )
    )
  ) %>%
  mutate(response = "Functional Dispersion")

save(
  pred_FDis_m2,
  file = paste0(
    "3_output/model_predictions/pred_FDis_m2_",
    Sys.Date(),
    ".rData"
  )
)

pred_FDis <- ggpredict(
  FDis_m1,
  terms = c("ss_dst_timelag_nbr [all]", "dNBR_perc [all]")
) %>%
  as_tibble() %>%
  mutate(aa = as.numeric(as.character(group)) * sc_2 + ce_2) %>%
  mutate(timelag = x * sc_1 + ce_1) %>%
  mutate(
    g = ifelse(
      (aa < 1 & aa > .95),
      100,
      ifelse(
        (aa < .95 & aa > .85),
        95,
        ifelse(
          (aa < .85 & aa > .75),
          85,
          ifelse(
            (aa < .75 & aa > .65),
            75,
            ifelse(
              (aa < .65 & aa > .55),
              65,
              ifelse(
                (aa < .55 & aa > .45),
                55,
                ifelse(
                  (aa < .45 & aa > .35),
                  45,
                  ifelse(
                    (aa < .35 & aa > .25),
                    35,
                    ifelse((aa < .25 & aa > .05), 25, 0)
                  )
                )
              )
            )
          )
        )
      )
    )
  ) %>%
  mutate(response = "Functional Dispersion")

save(
  pred_FDis,
  file = paste0(
    "3_output/model_predictions/pred_FDis_",
    Sys.Date(),
    ".rData"
  )
)


gg1 <- (ggplot(pred_FDis_m2) +
  aes(
    timelag,
    predicted,
    ymin = conf.low,
    ymax = conf.high,
    colour = factor(g)
  ) +
  xlim(0, 25) +
  scale_color_manual(
    values = c(
      "#c6dbef",
      "#9ecae1",
      "#6baed6",
      "#4292c6",
      "#2171b5",
      "#08519c",
      "#08306b",
      "#08256b",
      "#08256f"
    )
  ) +
  stat_smooth(method = "lm", formula = y ~ poly(x, 3), se = TRUE) +
  labs(
    y = "Songbird FDis",
    x = "Time since harvest (yr)",
    color = "NBR disturbance (%)"
  ) +
  # white legend background under the geom_smooth CI ribbon
  guides(color = guide_legend(override.aes = list(fill = NA))) +
  theme(
    panel.background = element_blank(),
    legend.key = element_rect(colour = "transparent", fill = "white"),
    axis.ticks = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, size = .2),
    axis.title.y = element_text(
      margin = margin(t = 0, r = 10, b = 0, l = 0)
    ),
    axis.title.x = element_text(
      margin = margin(t = 10, r = 0, b = 0, l = 0)
    ),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "right",
    strip.background = element_rect(fill = "white")
  ))
gg1
ggsave(
  gg1,
  filename = paste0("3_output/figures/time_nbrDist_FDis.png"),
  width = 7,
  height = 4
)

# End of script ----
