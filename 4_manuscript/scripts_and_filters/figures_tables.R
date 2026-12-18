library(knitr)
library(kableExtra)
library(xlsx)
library(tinytex)
library(rrtable)
library(htmltools)
library(remotes)
remotes::install_github("gorkang/html2latex")
library("html2latex")
library(lme4)
library(huxtable)
library(ggplot2)
library(dplyr)
library(ggstance)
library(jtools)
library(readxl)
library(dolyr)


# #//////////////////////////////////////////////////////////////
# ####///////////////////////////////////////////////////////////
# #/// Chapter 1dff
# #//////////////////////////////////////////////////////////////
# #//////////////////////////////////////////////////////////////
#
#
#
# #//////////////////////////////////////////////////////////////
# ####///////////////////////////////////////////////////////////
# #/// Chapter 2ff
# #//////////////////////////////////////////////////////////////
# #//////////////////////////////////////////////////////////////

## ---- 2covDes
cov_description <- xlsx::read.xlsx(
  "figures_tables_images/lidar-lag/covariate_list.xlsx",
  "variables"
)
kable(
  cov_description,
  position = "p",
  col.names = c("Metric", "Source", "Description"),
  align = c("l", "l", "r"),
  escape = F,
  caption = 'Spatial covariates included in the analysis.',
  "latex",
  booktabs = TRUE,
  linesep = c("", "", "", "", "\\addlinespace")
) %>%
  # column_spec(column = 3, width = "50em") %>%
  kable_styling(latex_options = "scale_down", font_size = 9)
# kable_styling(font_size = 6, position = "center", full_width = T)

## ---- 2workflow
knitr::include_graphics(
  "figures_tables_images/lidar-lag/chapter1_workflow.pdf",
  dpi = 300,
  auto_pdf = TRUE
)

## ---- 2studyArea
knitr::include_graphics(
  "figures_tables_images/lidar-lag/studyArea_inset.png",
  dpi = 300,
  auto_pdf = TRUE
)

## ---- 2topModels
topModels <- xlsx::read.xlsx(
  "figures_tables_images/lidar-lag/top_models.xlsx",
  "Sheet3"
)
kable(
  topModels,
  position = "h!",
  col.names = c("Species", "Fixed effects", "$R^{2}m$", "$R^{2}c$", "AUC"),
  align = c("l", "l", "r", "r", "r"),
  escape = F,
  caption = 'The fixed effects and summary statistics for top models for each species. 
      Marginal $R^2$ ($R^{2}m$) is a measure of the variance explained by the fixed effects. Conditional $R^2$ ($R^{2}c$) is a measure of variance explained by the full model, both fixed and random effects (ref:nakagawaGeneralSimpleMethod2013).',
  caption.short = "Fixed effects and summary statistics for top models.",
  "latex",
  booktabs = TRUE,
  digits = 2,
  linesep = c("\\addlinespace", "\\addlinespace")
) %>%
  column_spec(2, width = "25em") %>%
  column_spec(1, latex_valign = "top") %>%
  kable_styling(latex_options = "scale_down", font_size = 10) %>%
  collapse_rows(
    columns = 2:5,
    latex_hline = "linespace",
    valign = "top",
    target = 2
  )

# kable(topModels, position = "h!",col.names = c("Species",
#                                                "Fixed effects",
#                                                "$r^{2}m$","$r^{2}c$", "AUC"),
#       booktabs=FALSE, digits=2)%>%
#   # column_spec(2, width = "30em")%>%
#   # kable_styling(latex_options="scale_down", font_size = 9)%>%
#   collapse_rows(columns = 2:5)

# kable_styling(font_size = 6, position = "center", full_width = T)

## ---- 2AUCLag
knitr::include_graphics(
  "figures_tables_images/lidar-lag/sppAll_AUC_lm.png",
  dpi = 300,
  auto_pdf = TRUE
)


## ---- 2sppAll_FACO
knitr::include_graphics(
  "figures_tables_images/lidar-lag/sppAll_FACO_lm.png",
  dpi = 300,
  auto_pdf = TRUE
)


## ---- 2fage
knitr::include_graphics(
  "figures_tables_images/lidar-lag/sppAll_FADIF_lm.png",
  dpi = 300,
  auto_pdf = TRUE
)


## ---- 2scatter
knitr::include_graphics(
  "figures_tables_images/lidar-lag/spp_scatter_00to15.png",
  dpi = 300,
  auto_pdf = TRUE
)


## ---- 2model_stats
knitr::include_graphics(
  "figures_tables_images/lidar-lag/spp_models_stats_00_b.png",
  dpi = 300,
  auto_pdf = TRUE
)

## ---- 2varImp
load("figures_tables_images/lidar-lag/spp_r2beta_long_rank.rData")
kable(
  spp_r2beta_long_rank,
  col.names = c("Predictor", "AMRE", "BTNW", "MOWA", "SWTH", "WIWR", "WTSP"),
  align = c("l", "r", "r", "r", "r", "r", "r"),
  caption = "Predictor variables ranked according to their semi-partial $R^2$. AMRE = American Redstart (\\emph{Setophaga ruticilla}); BTNW = Black-throated Green Warbler (\\emph{Setophaga virens}); MOWA = Mourning Warbler (\\emph{Geothlypis philadelphia}); SWTH = Swainson's Thrush (\\emph{Catharus ustulatus}); WIWR = Winter Wren (\\emph{Troglodytes hiemalis}); WTSP = White-throated Sparrow (\\emph{Zonotrichia albicollis}).",
  caption.short = "Predictor variables ranked according to their semi-partial $R^2$.",
  booktabs = TRUE,
  digits = 2,
  escape = FALSE
) %>%
  kable_styling(latex_options = "scale_down", font_size = 10) %>%
  column_spec(1, width = "20em")
# %>%
#   column_spec(c(2:7), width = "4em")

#
# %>%
#   row_spec(1, latex_valign = "b")

#//////////////////////////////////////////////////////////////
####///////////////////////////////////////////////////////////
#/// Chapter 3
#//////////////////////////////////////////////////////////////
#//////////////////////////////////////////////////////////////

## ---- 3covDes
cov_description <- xlsx::read.xlsx(
  "figures_tables_images/compare-remote-sensing/covariate_list.xlsx",
  "subset"
)
cov_description <- cov_description %>%
  filter(Metric != 'regen5yr, 10yr, 15yr, 20yr')

kable(
  cov_description,
  position = "ht",
  col.names = c("Metric", "Source", "Description"),
  align = c("l", "l", "r"),
  escape = F,
  caption = 'Spatial covariates included in the analysis.',
  "latex",
  linesep = "",
  longtable = T,
  booktabs = T
) %>%
  kable_styling(
    latex_options = c("HOLD_position", "repeat_header"),
    repeat_header_text = "\\textit{(continued)}",
    repeat_header_method = "replace",
    full_width = F,
    font_size = 9,
    position = "center"
  ) %>%
  column_spec(column = 3, width = "25em")


#       ,"latex", booktabs=TRUE, longtable=T, linesep="")%>%
#   # column_spec(column = 3, width = "30em") %>%
#   # kable_styling(latex_options="scale_down", font_size = 9)
# kable_styling(latex_options=c("HOLD_position", "repeat_header"), repeat_header_text = "\\textit{(continued)}", repeat_header_method="replace",
#               full_width = F, font_size = 9, position = "center")
# kable_styling(font_size = 6, position = "center", full_width = T)

# summ_top_2<-summ_top_2[c(1:2,4:6,8)]
# #summ_top_2<-summ_top_2[c(1:3)]
# knitr::kable(summ_top_2,
#              col.names = c("response","fixed effects", "df", "R2m", "R2c", "source"),
#              align=c("l","l","l","l","r","r","r","r", "r","r"), escape=F,
#              caption = "Top models for each response variable",
#              "latex", linesep="", longtable=T, booktabs=T)%>%
#   kable_styling(latex_options=c("HOLD_position", "repeat_header"), full_width = F, font_size = 6, position = "center")%>%
#   #kable_styling(font_size = 7)%>%
#   #column_spec(column = 1, width = "10em") %>%
#   column_spec(column = 2, width = "20em")

## ---- 3fdDes
fd_description <- readxl::read_xlsx(
  "figures_tables_images/compare-remote-sensing/FD_variable_list.xlsx",
  "Sheet1"
)
# cov_description<-xlsx::read.xlsx("figures_tables_images/harvest-nbr/covariate_list_1.xlsx", "variables")
kable(
  fd_description,
  position = "h",
  align = c("l", "l"),
  escape = F,
  caption = 'Descriptions of the functional diversity indices included in the analysis.',
  "latex",
  booktabs = TRUE,
  linesep = ""
) %>%
  column_spec(2, width = "30em") %>%
  kable_styling(latex_options = "scale_down", font_size = 10)
# kable_styling(font_size = 6, position = "center", full_width = T)

## ---- 3workflow
# file.copy(from="../images/chapter3_workflow.pdf", to="../figures/chapter3_workflow.pdf",
#           overwrite = TRUE, recursive = FALSE,
#           copy.mode = TRUE)
knitr::include_graphics(
  "figures_tables_images/compare-remote-sensing/chapter3_workflow.pdf",
  dpi = 300,
  auto_pdf = TRUE
)
# plot(0, type = 'n', axes = FALSE, ann = FALSE)

## ---- 3studyArea
# file.copy(from="../../empirical/3_output/maps/studyArea_inset.png", to="../figures/studyArea_inset.png",
#           overwrite = TRUE, recursive = FALSE,
#           copy.mode = TRUE)
knitr::include_graphics(
  "figures_tables_images/compare-remote-sensing/studyArea_inset.png",
  dpi = 300,
  auto_pdf = TRUE
)
# plot(0, type = 'n', axes = FALSE, ann = FALSE)

## ---- 3summAll
load("figures_tables_images/compare-remote-sensing/summ_top_4a_ltx.rData")
summ_top_4a <- summ_top_4a[c(3, 1:2, 4, 6:9)]
#summ_top_4a<-summ_top_4a[c(1:3)]
knitr::kable(
  summ_top_4a,
  col.names = c(
    "response",
    "rank",
    "source",
    "fixed effects",
    "df",
    "R2m",
    "R2c",
    "AIC"
  ),
  align = c("l", "l", "l", "l", "r", "r", "r", "r", "r", "r"),
  escape = F,
  caption = 'Top models for each covariate type for all response variables',
  "latex",
  longtable = TRUE,
  linesep = "",
  booktabs = T
) %>%
  kable_styling(
    latex_options = c("HOLD_position", "repeat_header"),
    full_width = F,
    font_size = 7,
    position = "center"
  ) %>%
  #kable_styling(font_size = 7)%>%
  #column_spec(column = 1, width = "10em") %>%
  column_spec(column = 3, width = "5em") %>%
  column_spec(column = 4, width = "20em") %>%
  #pack_rows(index = table(summ_top_4a$response), escape =F)%>%
  #group_rows(index=summ_top_4a$response, group_label = summ_top_4a$response) %>%
  collapse_rows(columns = 1, latex_hline = "major", valign = "middle") %>%
  kableExtra::landscape()


## ---- 3summTop
load("figures_tables_images/compare-remote-sensing/summ_top_2_ltx.rData")
summ_top_2 <- summ_top_2[c(1:2, 4:6, 8)] %>%
  # slice_head(n=4)%>%
  mutate(formula = as.character(formula)) %>%
  mutate(
    formula = str_replace_all(formula, pattern = "\\\\plus", replacement = "+")
  )

#summ_top_2<-summ_top_2[c(1:3)]
knitr::kable(
  summ_top_2,
  col.names = c(
    "Response",
    "Fixed effects",
    "df",
    "$R^{2}m$",
    "$R^{2}c$",
    "Source"
  ),
  align = c("l", "l", "r", "r", "r", "r", "r", "r"),
  escape = F,
  caption = "Top models for each response variable and corresponding $R^2_{GLMM}$ (marginal $R^2$ ($R^{2}m$) and conditional $R^2$ ($R^{2}c$).
             $R^{2}m$ is a measure of the variance explained by the fixed effects. $R^{2}c$ is a measure of variance explained by the full model, including random effects (ref:nakagawaGeneralSimpleMethod2013).",
  caption.short = "Top models for each response variable and corresponding $R^2_{GLMM}$.",
  "latex",
  linesep = "",
  longtable = T,
  booktabs = T
) %>%
  kable_styling(
    latex_options = c("HOLD_position", "repeat_header"),
    repeat_header_text = "\\textit{(continued)}",
    repeat_header_method = "replace",
    full_width = F,
    font_size = 9,
    position = "center"
  ) %>%
  # kable_styling(latex_options=c("HOLD_position", "repeat_header"), full_width = F, font_size = 6, position = "center")%>%

  #kable_styling(font_size = 7)%>%
  #column_spec(column = 1, width = "10em") %>%
  column_spec(column = 2, width = "16em")

# ## ---- 3summTopCom
# load("../../empirical/3_output/tables/summary_all/summ_top_2_ltx.rData")
# summ_top_com<-summ_top_2[c(1:2,4:6,8)]
# summ_top_com<- summ_top_com[c(1:5),]
# #summ_top_2<-summ_top_2[c(1:3)]
# knitr::kable(summ_top_com,
#              col.names = c("response","fixed effects", "df", "R2m", "R2c", "source"),
#              align=c("l","l","l","l","r","r","r","r", "r","r"), escape=F,
#              caption = "Top models for each response variable",
#              "latex", linesep="", longtable=T, booktabs=T)%>%
#   kable_styling(latex_options=c("HOLD_position", "repeat_header"), full_width = F, font_size = 6, position = "center")%>%
#   #kable_styling(font_size = 7)%>%
#   #column_spec(column = 1, width = "10em") %>%
#   column_spec(column = 2, width = "20em")
#
#
#
# ## ---- 3summTopSpp
# load("../../empirical/3_output/tables/summary_all/summ_top_2_ltx.rData")
# summ_top_spp<-summ_top_2[c(1:2,4:6,8)]
# summ_top_spp<- summ_top_spp[c(6:25),]
# #summ_top_2<-summ_top_2[c(1:3)]
# knitr::kable(summ_top_spp,
#              col.names = c("response","fixed effects", "df", "R2m", "R2c", "source"),
#              align=c("l","l","l","l","r","r","r","r", "r","r"), escape=F,
#              caption = "Top models for each response variable",
#              "latex", linesep="", longtable=T, booktabs=T)%>%
#   kable_styling(latex_options=c("HOLD_position", "repeat_header"), full_width = F, font_size = 6, position = "center")%>%
#   #kable_styling(font_size = 7)%>%
#   #column_spec(column = 1, width = "10em") %>%
#   column_spec(column = 2, width = "20em")

###### Frequency bar plots

## ---- 3CovFreqAll
# file.copy(from="../latex_../figures/summ_freq_all_c.png", to="../figures/summ_freq_all_c.png",
#           overwrite = TRUE, recursive = FALSE,
#           copy.mode = TRUE)
knitr::include_graphics(
  "figures_tables_images/compare-remote-sensing/summ_freq_all_c.png",
  dpi = 300
)
# plot(0, type = 'n', axes = FALSE, ann = FALSE)

###### semi-partial r2 change plots

## ---- 3r2Change
# file.copy(from="../../empirical/3_output/../figures/r2_plot_c.png", to="../figures/r2_plot_c.png",
#           overwrite = TRUE, recursive = FALSE,
#           copy.mode = TRUE)
knitr::include_graphics(
  "figures_tables_images/compare-remote-sensing/r2_plot_c.png",
  dpi = 5000
)
# plot(0, type = 'n', axes = FALSE, ann = FALSE)

##### % contribution of fixed effects

## ---- 3contrFixed
# file.copy(from="../latex_../figures/contrFixed_c.png", to="../figures/contrFixed_c.png",
#           overwrite = TRUE, recursive = FALSE,
#           copy.mode = TRUE)
#knitr::include_graphics("../figures/contrFixed_c.png", dpi = 300)
knitr::include_graphics(
  "figures_tables_images/compare-remote-sensing/fixedR2_cov_all.png",
  dpi = 300
)
# plot(0, type = 'n', axes = FALSE, ann = FALSE)

# ## ---- 3summrich
# load("../../empirical/2_pipeline/tmp/d5.rData")
# load("../../empirical/2_pipeline/store/models/rich_fmods_2.rData")
# load("../../empirical/2_pipeline/store/models/rich_cmods_2.rData")
# load("../../empirical/2_pipeline/store/models/rich_lMods_2.rData")
# load("../../empirical/2_pipeline/store/models/rich_nMods.rData")
# jtools::export_summs(
#   rich_cmods_2$cm29, rich_nMods$nm16, rich_lMods_2$lm23, rich_fmods_2$fm15,
#   digits=2, error_pos = "same",
#   model.names=c("CAS-FRI", "NBR", "LiDAR", "FUSION"))%>%
#   # set_width(1.25)%>%
#   # set_height(.50)%>%
#   set_font_size(7) %>%
#   set_latex_float("t") %>%
#   set_top_padding(0)%>%
#   set_bottom_padding(0)%>%
#   set_left_padding(0)%>%
#   set_left_padding(0)%>%
#   set_row_height(0.0)%>%
#   set_caption("Richness model summaries.")

# ## ---- 3summshann
# load("../../empirical/2_pipeline/tmp/d5.rData")
# load("../../empirical/2_pipeline/store/models/shann_fmods_2.rData")
# load("../../empirical/2_pipeline/store/models/shann_cmods_2.rData")
# load("../../empirical/2_pipeline/store/models/shann_lMods_2.rData")
# load("../../empirical/2_pipeline/store/models/shann_nMods.rData")
# jtools::export_summs(
#   shan_cmods_2$cm29, shan_nMods$nm16, shan_lMods_2$lm23, shan_fmods_2$fm15,
#   digits=2, error_pos = "same",
#   model.names=c("CAS-FRI", "NBR", "LiDAR", "FUSION"))%>%
#   # set_width(1.25)%>%
#   # set_height(.50)%>%
#   set_font_size(7) %>%
#   set_latex_float("t") %>%
#   set_top_padding(0)%>%
#   set_bottom_padding(0)%>%
#   set_left_padding(0)%>%
#   set_left_padding(0)%>%
#   set_row_height(0.0)%>%
#   set_caption("shan model summaries.")
#
# ## ---- 3summFRic
# load("../../empirical/2_pipeline/tmp/d5.rData")
# load("../../empirical/2_pipeline/store/models/FRic_fmods_2.rData")
# load("../../empirical/2_pipeline/store/models/FRic_cmods_2.rData")
# load("../../empirical/2_pipeline/store/models/FRic_lMods_2.rData")
# load("../../empirical/2_pipeline/store/models/FRic_nMods.rData")
# jtools::export_summs(
#   FRic_cmods_2$cm29, FRic_nMods$nm16, FRic_lMods_2$lm23, FRic_fmods_2$fm15,
#   digits=2, error_pos = "same",
#   model.names=c("CAS-FRI", "NBR", "LiDAR", "FUSION"))%>%
#   # set_width(1.25)%>%
#   # set_height(.50)%>%
#   set_font_size(7) %>%
#   set_latex_float("t") %>%
#   set_top_padding(0)%>%
#   set_bottom_padding(0)%>%
#   set_left_padding(0)%>%
#   set_left_padding(0)%>%
#   set_row_height(0.0)%>%
#   set_caption("FRic model summaries.")
#
# ## ---- 3summFDiv
# load("../../empirical/2_pipeline/tmp/d5.rData")
# load("../../empirical/2_pipeline/store/models/FDiv_fmods_2.rData")
# load("../../empirical/2_pipeline/store/models/FDiv_cmods_2.rData")
# load("../../empirical/2_pipeline/store/models/FDiv_lMods_2.rData")
# load("../../empirical/2_pipeline/store/models/FDiv_nMods.rData")
# jtools::export_summs(
#   FDiv_cmods_2$cm29, FDiv_nMods$nm16, FDiv_lMods_2$lm23, FDiv_fmods_2$fm15,
#   digits=2, error_pos = "same",
#   model.names=c("CAS-FRI", "NBR", "LiDAR", "FUSION"))%>%
#   # set_width(1.25)%>%
#   # set_height(.50)%>%
#   set_font_size(7) %>%
#   set_latex_float("t") %>%
#   set_top_padding(0)%>%
#   set_bottom_padding(0)%>%
#   set_left_padding(0)%>%
#   set_left_padding(0)%>%
#   set_row_height(0.0)%>%
#   set_caption("FDiv model summaries.")

#//////////////////////////////////////////////////////////////
####///////////////////////////////////////////////////////////
#/// Chapter 4
#//////////////////////////////////////////////////////////////
#//////////////////////////////////////////////////////////////

## ---- 4covDes
# cov_description<-xlsx::read.xlsx("figures_tables_images/harvest-nbr/covariate_list.xlsx", "variables")
# kable(cov_description, position = "h!", col.names = c("Metric",
#                                                       "Source",
#                                                       "Description"),
#       align = c("l","l","r"), escape=F, caption = 'Spatial covariates included in the analysis.',"latex", booktabs=TRUE, linesep=c("", "", "", "", "\\addlinespace"))%>%
#   # column_spec(column = 3, width = "50em") %>%
#   kable_styling(latex_options="scale_down", font_size = 9)
# kable_styling(font_size = 6, position = "center", full_width = T)
cov_description <- readxl::read_xlsx(
  "figures_tables_images/harvest-nbr/covariate_list.xlsx",
  "variables"
)
# cov_description<-xlsx::read.xlsx("figures_tables_images/harvest-nbr/covariate_list_1.xlsx", "variables")
# Display the relative-dNBR metric with the delta symbol (escape=F -> raw LaTeX).
cov_description[] <- lapply(cov_description, function(col) {
  col <- gsub("RdNBR", "R$\\\\Delta$NBR", col)
  gsub("Relative dNBR", "Relative $\\\\Delta$NBR", col)
})
# Long snake_case predictor names have no spaces, so allow a line
# break after each underscore to keep them inside their column.
cov_description$Predictor <- gsub(
  "\\textunderscore ",
  "\\textunderscore\\allowbreak{}",
  cov_description$Predictor,
  fixed = TRUE
)
kable(
  cov_description,
  position = "h!",
  align = c("l", "l", "l", "l"),
  escape = F,
  caption = 'Model covariates included in the analysis, by covariate group, with the rationale for including each covariate.',
  "latex",
  booktabs = TRUE,
  longtable = T,
  linesep = ""
) %>%
  # scale_down has no effect on longtable, so fix column widths
  # (~14.5 cm total, plus column padding) to wrap text within the page margins.
  kable_styling(
    latex_options = c("repeat_header"),
    repeat_header_text = "\\textit{(continued)}",
    repeat_header_method = "replace",
    full_width = F,
    font_size = 9,
    position = "center"
  ) %>%
  column_spec(1, width = "2.1cm") %>%
  column_spec(2, width = "3.0cm") %>%
  column_spec(3, width = "4.4cm") %>%
  column_spec(4, width = "5.0cm")
# kable_styling(font_size = 6, position = "center", full_width = T)

## ---- 4responseDes
res_description <- readxl::read_xlsx(
  "figures_tables_images/harvest-nbr/response_variable_list.xlsx",
  "Sheet1"
)
# cov_description<-xlsx::read.xlsx("figures_tables_images/harvest-nbr/covariate_list_1.xlsx", "variables")
kable(
  res_description,
  position = "h!",
  align = c("l", "l"),
  escape = F,
  caption = 'Response variables included in the analysis.',
  "latex",
  booktabs = TRUE,
  linesep = ""
) %>%
  column_spec(2, width = "30em") %>%
  kable_styling(latex_options = "scale_down", font_size = 10)
# kable_styling(font_size = 6, position = "center", full_width = T)

# ## ---- 4workflow
# knitr::include_graphics("figures_tables_images/harvest-nbr/chapter1_workflow.pdf", dpi = 300, auto_pdf = TRUE)

## ---- 4studyArea
# Most recent render from 1_code/r_scripts/study_area_map.R. Files are
# named study_area_map_<YYYY-MM-DD>.png, so the last in sort order is
# the newest.
study_area_maps <- sort(list.files(
  "../3_output/maps",
  pattern = "^study_area_map_.*[.]png$",
  full.names = TRUE
))
stopifnot(length(study_area_maps) > 0)
knitr::include_graphics(tail(study_area_maps, 1), dpi = 300)

## ---- 4dotFDiv
knitr::include_graphics(
  "figures_tables_images/harvest-nbr/time_nbrDist_dot_fdiv_2023-04-25.png"
)

## ---- 4dotDiv
knitr::include_graphics(
  "figures_tables_images/harvest-nbr/time_nbrDist_dot_div_2023-04-25.png",
  dpi = 300
)


## ---- 4mPerf
load("figures_tables_images/harvest-nbr/models_performance_2023-05-01.rData")
m_perf <- m_perf %>%
  dplyr::rename(R2c = R2_conditional, R2m = R2_marginal) %>%
  dplyr::mutate(dplyr::across(where(is.numeric), round, 2))
kable(
  m_perf,
  position = "h!",
  # align = c("l","l"),
  escape = F,
  caption = 'Performance of top models.',
  "latex",
  booktabs = TRUE,
  linesep = ""
) %>%
  # column_spec(2, width = "30em")%>%
  kable_styling(latex_options = "scale_down", font_size = 10)
# kable_styling(font_size = 6, position = "center", full_width = T)

## ---- 4topModels
load("figures_tables_images/harvest-nbr/models_performance_2023-05-01.rData")
topModels <- readxl::read_xlsx(
  "figures_tables_images/harvest-nbr/top_models.xlsx",
  "Sheet2"
) %>%
  dplyr::left_join(m_perf) %>%
  dplyr::rename(R2c = R2_conditional, R2m = R2_marginal) %>%
  dplyr::mutate(dplyr::across(where(is.numeric), round, 2)) %>%
  dplyr::select("Response variable", "Fixed effects", "R2c", "R2m") %>%
  dplyr::rename("$R^{2}m$" = R2m, "$R^{2}c$" = R2c) %>%
  dplyr::mutate(dplyr::across(where(is.numeric), round, 2))
# Match the term notation used in the appendix tables (S1/S2): RdNBR -> the
# delta form, '*'/':' interactions -> times, and tidy stray whitespace/newlines.
topModels[["Fixed effects"]] <- {
  fx <- topModels[["Fixed effects"]]
  fx <- gsub("[\r\n]+", " ", fx)
  fx <- gsub(" *\\* *", " $\\\\times$ ", fx)
  fx <- gsub(" *: *", " $\\\\times$ ", fx)
  fx <- gsub("RdNBR", "R$\\\\Delta$NBR", fx)
  trimws(gsub(" +", " ", fx))
}
kable(
  topModels,
  position = "h!",
  # align = c("l","l"),
  escape = F,
  caption = 'The fixed effects and $R^2_{GLMM}$ (marginal $R^2$ ($R^{2}m$) and conditional $R^2$ ($R^{2}c$) for the top model of each response variable. 
      $R^{2}m$ is a measure of the variance explained by the fixed effects. $R^{2}c$ is a measure of variance explained by the full model, both fixed and random effects (ref:nakagawaGeneralSimpleMethod2013).',
  caption.short = 'The fixed effects and $R^2_{GLMM}$ for the top model of each response variable.',
  "latex",
  booktabs = TRUE,
  linesep = ""
) %>%
  column_spec(2, width = "30em") %>%
  kable_styling(latex_options = "scale_down", font_size = 10)
# kable_styling(font_size = 6, position = "center", full_width = T)

## ---- 4modelStats
knitr::include_graphics(
  "figures_tables_images/harvest-nbr/models_stats_2023-04-26.png",
  dpi = 300,
  auto_pdf = TRUE
)

## ---- 4NBRworkflow
knitr::include_graphics(
  "../3_output/figures/NBR_workflow_2_final_cropped.pdf",
  dpi = 600,
  auto_pdf = TRUE
)

#//////////////////////////////////////////////////////////////
####///////////////////////////////////////////////////////////
#/// Chapter 5
#//////////////////////////////////////////////////////////////
#//////////////////////////////////////////////////////////////
