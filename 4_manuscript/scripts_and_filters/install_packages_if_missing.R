required_packages <- c(
  "rmarkdown",
  "bookdown",
  "knitr",
  "tinytex",
  "kableExtra",
  "roxygen2",
  "dplyr",
  "readxl",
  "here"
)

for (package in required_packages) {
  print(paste0("checking for install of ", package))
  if (!requireNamespace(package)) {
    install.packages(package, repos = "http://cran.rstudio.com")
  }
}
