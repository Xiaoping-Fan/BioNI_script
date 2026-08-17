# ============================================================
# init_project.R — BNI Indicator Analysis
# Run manually from the project root to create missing folders.
# Do not source this file from an Rmd.
# Existing files and folders are never overwritten.
# ============================================================

if (!requireNamespace("here", quietly = TRUE)) {
  stop("Package 'here' is required.")
}

project_root <- here::here()

analyses <- c(
  "01_data_cleaning",
  "02_standardisation",
  "03_bni_profiles",
  "04_plant_physiology"
)

project_dirs <- c(
  "00_input/01_raw",
  "00_input/02_processed",
  "01_rmd",
  "02_docs",
  "R",
  "archive/rmd",
  "archive/results",
  unlist(
    lapply(
      analyses,
      \(step) {
        file.path(
          "03_analysis",
          step,
          c("figures", "tables")
        )
      }
    )
  )
)

directory_status <- vapply(
  file.path(project_root, project_dirs),
  \(path) {
    existed <- dir.exists(path)

    if (!existed) {
      dir.create(
        path,
        recursive = TRUE,
        showWarnings = FALSE
      )
    }

    if (existed) "exists" else "created"
  },
  character(1)
)

here_marker <- file.path(
  project_root,
  ".here"
)

if (!file.exists(here_marker)) {
  file.create(here_marker)
}

cat(
  "\nBNI project root:\n ",
  normalizePath(
    project_root,
    winslash = "/",
    mustWork = FALSE
  ),
  "\n\n",
  sep = ""
)

print(
  data.frame(
    directory = project_dirs,
    status = unname(directory_status),
    row.names = NULL
  )
)

cat("\nProject initialisation complete.\n")
