# ============================================================
# config.R — Root exudate metabolomics analysis
# ============================================================

ANALYSES <- c(
  "01_metabolite_content",
  "02_metabolite_ordination",
  "03_random_forest",
  "04_random_forest_robustness"
)

get_paths <- function(step) {
  base <- here::here("03_analysis", step)
  paths <- list(
    figures = file.path(base, "figures"),
    tables = file.path(base, "tables")
  )
  purrr::walk(paths, dir.create, recursive = TRUE, showWarnings = FALSE)
  paths
}

INPUT <- list(
  metabolites = here::here("00_input", "metabolite_content_wide.csv"),
  rf = here::here("00_input", "metabolite_content_rf.csv"),
  metadata = here::here("00_input", "metadata.csv")
)

ALPHA <- 0.05
N_PERMS <- 999
EMM_MODE <- "df.error"
