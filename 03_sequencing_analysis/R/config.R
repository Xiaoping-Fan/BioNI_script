# ============================================================
# config.R
# Sourced at the top of every .Rmd. Do NOT re-run init_project.R.
# Usage: source(here::here("R", "config.R"))
# ============================================================

BASE_DIR <- here::here()

# Return output paths for a given gene and analysis step.
# Args:
#   gene : '16S', 'AOA', or 'AOB'
#   step : '01_QC', '02_alpha', '03_beta', '04_differential', '05_enrichment'
# Returns: list with $figures and $tables
#
# Usage:
#   paths <- get_paths("16S", "01_QC")
#   paths$figures  -->  .../16S/03_analysis/01_QC/figures
#   paths$tables   -->  .../16S/03_analysis/01_QC/tables
get_paths <- function(gene, step) {
  base <- file.path(BASE_DIR, gene, '03_analysis', step)
  list(
    figures = file.path(base, 'figures'),
    tables  = file.path(base, 'tables')
  )
}
