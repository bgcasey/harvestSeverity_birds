# ---
# title: Manuscript table and figure chunks
# author: Brendan Casey
# created: 2023-04-25; trimmed 2026-12-18
# inputs:
#   - static/covariate_list.xlsx (Table 1, sheet "variables")
#   - static/response_variable_list.xlsx (response table)
#   - static/NBR_workflow_2_final_cropped.pdf (Figure 2)
#   - ../../3_output/v2/maps/study_area_map.png (Figure 1, from
#     1_code/r/02_03_study_area_map.R)
# outputs:
#   - none; chunks are read into index.rmd by knitr::read_chunk()
#     and run where manuscript.md names them
# notes:
#   Paths are relative to 4_writing/manuscript/, where the book is
#   rendered. Only the chunks used by the accepted manuscript are
#   kept; the thesis-chapter chunks are in the archive.
#   Packages (knitr, kableExtra, dplyr, readxl) are attached in
#   index.rmd.
# ---

## ---- 4covDes
cov_description <- readxl::read_xlsx(
  "static/covariate_list.xlsx",
  "variables"
)
# Display the relative-dNBR metric with the delta symbol
# (escape = F passes raw LaTeX).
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
  caption = paste(
    "Model covariates included in the analysis, by covariate group,",
    "with the rationale for including each covariate."
  ),
  "latex",
  booktabs = TRUE,
  longtable = T,
  linesep = ""
) %>%
  # scale_down has no effect on longtable, so fix column widths
  # (~14.5 cm total, plus column padding) to wrap text within the
  # page margins.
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

## ---- 4responseDes
res_description <- readxl::read_xlsx(
  "static/response_variable_list.xlsx",
  "Sheet1"
)
kable(
  res_description,
  position = "h!",
  align = c("l", "l"),
  escape = F,
  caption = "Response variables included in the analysis.",
  "latex",
  booktabs = TRUE,
  linesep = ""
) %>%
  column_spec(2, width = "30em") %>%
  kable_styling(latex_options = "scale_down", font_size = 10)

## ---- 4studyArea
# Figure 1, rendered by 1_code/r/02_03_study_area_map.R.
knitr::include_graphics(
  "../../3_output/v2/maps/study_area_map.png",
  dpi = 300
)

## ---- 4NBRworkflow
# Figure 2, a static diagram (source: static/NBR_workflow_2.pptx).
knitr::include_graphics(
  "static/NBR_workflow_2_final_cropped.pdf",
  dpi = 600,
  auto_pdf = TRUE
)
