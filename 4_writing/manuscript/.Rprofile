local({
    if (nzchar(Sys.getenv("RSTUDIO_PANDOC"))) {
        return(invisible(NULL))
    }

    candidates <- c(
        "C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools",
        "C:/Program Files/RStudio/bin/pandoc"
    )

    pandoc_dir <- candidates[file.exists(file.path(candidates, "pandoc.exe"))][
        1
    ]
    if (is.na(pandoc_dir) || !nzchar(pandoc_dir)) {
        return(invisible(NULL))
    }

    pandoc_dir <- normalizePath(pandoc_dir, winslash = "/", mustWork = TRUE)
    Sys.setenv(RSTUDIO_PANDOC = pandoc_dir)

    path_sep <- .Platform$path.sep
    path_parts <- strsplit(Sys.getenv("PATH"), path_sep, fixed = TRUE)[[1]]
    if (!(pandoc_dir %in% path_parts)) {
        Sys.setenv(PATH = paste(c(pandoc_dir, path_parts), collapse = path_sep))
    }

    invisible(NULL)
})
