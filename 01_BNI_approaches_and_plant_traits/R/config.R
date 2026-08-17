# ============================================================
# config.R — BNI Indicator Analysis
# Project paths are resolved from the .Rproj/.here project root.
# Source in every Rmd before utils.R:
#   source(here::here("R", "config.R"))
# ============================================================

# ── Analysis steps ───────────────────────────────────────────
ANALYSIS_STEPS <- c(
  data_cleaning    = "01_data_cleaning",
  standardisation = "02_standardisation",
  bni_profiles     = "03_bni_profiles",
  plant_physiology = "04_plant_physiology"
)

# ── Standardisation labels ───────────────────────────────────
STD_METHODS <- c("raw", "norm_01", "norm_11")

# ── Output paths ─────────────────────────────────────────────
get_paths <- function(step) {
  base <- here::here("03_analysis", step)

  list(
    figures = file.path(base, "figures"),
    tables = file.path(base, "tables")
  )
}

# ── Input and shared data-product paths ──────────────────────
INPUT <- list(
  raw = here::here(
    "00_input", "02_processed", "data_raw.rds"
  ),
  norm_01 = here::here(
    "00_input", "02_processed", "data_norm01.rds"
  ),
  norm_wide = here::here(
    "00_input", "02_processed", "norm_wide.rds"
  ),
  trait_groups = here::here(
    "00_input", "02_processed", "trait_groups.rds"
  ),

  # Shared replicate-level composite BNI data product.
  # 03_bni_profiles.Rmd currently writes this file so that
  # 04_plant_physiology.Rmd can read it. When 02_standardisation.Rmd is
  # reorganised, move the calculation there without changing this path.
  composite_bni = here::here(
    "03_analysis",
    "02_standardisation",
    "tables",
    "composite_BNI_index_per_replicate.csv"
  )
)
