# ============================================================
# init_project.R
# Run ONCE to initialize the full project directory structure.
# Do NOT re-run after setup -- existing folders will be skipped.
#
# Project overview:
#   - Three amplicon genes: 16S, AOA, AOB
#   - Upstream processing: DADA2 (outputs: asv_table.csv, taxonomy.csv, metadata.csv)
#   - Downstream analysis: R / RStudio (.Rmd files)
#   - Each gene is fully self-contained in its own top-level folder
#
# Structure per gene:
#   00_input/       DADA2 outputs (read-only)
#   01_rmd/         .Rmd source files
#   02_docs/        workflow notes, parameter records, PI reports
#   03_analysis/    figures and tables per analysis step
# ============================================================

here::i_am("R/init_project.R")
BASE_DIR <- here::here()


# ------------------------------------------------------------
# Define genes and analysis steps
# ------------------------------------------------------------

genes <- c("16S", "AOA", "AOB")

analyses <- c(
  "01_QC",
  "02_alpha",
  "03_beta",
  "04_differential",
  "05_enrichment"
)

step_labels <- c(
  "01_QC"           = "01_QC_filtering",
  "02_alpha"        = "02_alpha_diversity",
  "03_beta"         = "03_beta_diversity",
  "04_differential" = "04_differential",
  "05_enrichment"   = "05_enrichment"
)

# ------------------------------------------------------------
# Helper: create a directory only if it does not already exist
# ------------------------------------------------------------

make_dir <- function(...) {
  path <- file.path(...)
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE)
    cat("Created :", path, "\n")
  } else {
    cat("Exists  :", path, "\n")
  }
}

# ------------------------------------------------------------
# 1. Per-gene folders
# ------------------------------------------------------------

cat("\n=== Per-gene structure ===\n")

for (gene in genes) {

  # 00_input/ -- DADA2 outputs, read-only after placement
  make_dir(BASE_DIR, gene, "00_input")

  # Create placeholder input files so expected filenames are clear
  for (f in c("asv_table.csv", "taxonomy_table.csv", "metadata.csv")) {
    fpath <- file.path(BASE_DIR, gene, "00_input", f)
    if (!file.exists(fpath)) {
      file.create(fpath)
      cat("Created placeholder :", fpath, "\n")
    }
  }

  # 01_rmd/ -- all .Rmd source files for this gene
  make_dir(BASE_DIR, gene, "01_rmd")

  # 02_docs/ -- workflow notes, parameter records, PI reports
  make_dir(BASE_DIR, gene, "02_docs")

  # 03_analysis/ -- one subfolder per analysis step, each with figures/ and tables/
  for (step in analyses) {
    make_dir(BASE_DIR, gene, "03_analysis", step, "figures")
    make_dir(BASE_DIR, gene, "03_analysis", step, "tables")
  }
}

# ------------------------------------------------------------
# 2. R/ -- shared config and utilities (root level)
#    Sourced inside each .Rmd, never re-run manually.
# ------------------------------------------------------------

cat("\n=== R/ ===\n")
make_dir(BASE_DIR, "R")

# --- config.R ------------------------------------------------
config_file <- file.path(BASE_DIR, "R", "config.R")
if (!file.exists(config_file)) {
  writeLines(
    c(
      "# ============================================================",
      "# config.R",
      "# Sourced at the top of every .Rmd. Do NOT re-run init_project.R.",
      "# Usage: source(here::here("R", "config.R"))",
      "# ============================================================",
      "",
      "BASE_DIR <- here::here()",
      "",
      "# Return output paths for a given gene and analysis step.",
      "# Args:",
      "#   gene : '16S', 'AOA', or 'AOB'",
      "#   step : '01_QC', '02_alpha', '03_beta', '04_differential', '05_enrichment'",
      "# Returns: list with $figures and $tables",
      "#",
      "# Usage:",
      '#   paths <- get_paths("16S", "01_QC")',
      "#   paths$figures  -->  .../16S/03_analysis/01_QC/figures",
      "#   paths$tables   -->  .../16S/03_analysis/01_QC/tables",
      "get_paths <- function(gene, step) {",
      "  base <- file.path(BASE_DIR, gene, '03_analysis', step)",
      "  list(",
      "    figures = file.path(base, 'figures'),",
      "    tables  = file.path(base, 'tables')",
      "  )",
      "}"
    ),
    config_file
  )
  cat("Created : R/config.R\n")
}

# --- utils.R -------------------------------------------------
utils_file <- file.path(BASE_DIR, "R", "utils.R")
if (!file.exists(utils_file)) {
  writeLines(
    c(
      "# ============================================================",
      "# utils.R",
      "# Shared helper functions used across all three genes.",
      "# Usage (from 01_rmd/): source('../../R/utils.R')",
      "# ============================================================",
      "",
      "library(ggplot2)",
      "",
      "# Consistent ggplot2 theme applied to all figures.",
      "theme_microbiome <- function() {",
      "  theme_bw() +",
      "    theme(",
      "      panel.grid.minor = element_blank(),",
      "      strip.background = element_rect(fill = 'grey90'),",
      "      legend.position  = 'right'",
      "    )",
      "}",
      "",
      "# Save a figure as both PDF and PNG in one call.",
      "# Args:",
      "#   plot     : ggplot object",
      "#   dir      : output directory (use paths$figures from get_paths())",
      "#   filename : file name without extension",
      "#   width, height : dimensions in inches",
      "#",
      "# Usage:",
      "#   save_figure(p, paths$figures, 'alpha_boxplot')",
      "save_figure <- function(plot, dir, filename, width = 8, height = 6) {",
      "  ggsave(file.path(dir, paste0(filename, '.pdf')),",
      "         plot = plot, width = width, height = height)",
      "  ggsave(file.path(dir, paste0(filename, '.png')),",
      "         plot = plot, width = width, height = height, dpi = 300)",
      "}"
    ),
    utils_file
  )
  cat("Created : R/utils.R\n")
}

# ------------------------------------------------------------
# 3. .Rmd templates -- one per gene x analysis step
#    Saved in each gene's 01_rmd/ folder
# ------------------------------------------------------------

cat("\n=== .Rmd templates ===\n")

for (gene in genes) {
  for (step in analyses) {
    label    <- step_labels[step]
    rmd_file <- file.path(BASE_DIR, gene, "01_rmd", paste0(label, ".Rmd"))

    if (!file.exists(rmd_file)) {
      writeLines(
        c(
          "---",
          paste0('title: "', gene, " -- ", label, '"'),
          'date: "`r Sys.Date()`"',
          "output: html_document",
          "---",
          "",
          "```{r setup, include=FALSE}",
          "knitr::opts_chunk$set(echo = TRUE, warning = FALSE, message = FALSE)",
          "",
          "# Load shared config and utilities",
          "source(here::here('R', 'config.R'))",
          "source(here::here('R', 'utils.R'))",
          "",
          "# Set output paths for this gene and step",
          paste0('paths <- get_paths("', gene, '", "', step, '")'),
          "```",
          "",
          "## Purpose",
          "",
          "<!-- Describe the goal of this analysis step and any decisions made. -->",
          "",
          "## Parameters",
          "",
          "| Parameter | Value | Reason |",
          "|-----------|-------|--------|",
          "| - | - | - |",
          "",
          "## Load DADA2 input data",
          "",
          "```{r load_data}",
          "# Load DADA2 outputs from 00_input/",
          paste0('input_dir <- here::here("', gene, '", "00_input")'),
          "",
          "asv      <- read.csv(file.path(input_dir, 'asv_table.csv'), row.names = 1)",
          "taxonomy <- read.csv(file.path(input_dir, 'taxonomy.csv'),  row.names = 1)",
          "metadata <- read.csv(file.path(input_dir, 'metadata.csv'),  row.names = 1)",
          "```",
          "",
          "## Analysis",
          "",
          "```{r analysis}",
          "# TODO: analysis code",
          "```",
          "",
          "## Save outputs",
          "",
          "```{r save}",
          "# Save figure: save_figure(p, paths$figures, 'my_plot')",
          "# Save table:  write.csv(df, file.path(paths$tables, 'result.csv'), row.names = FALSE)",
          "```"
        ),
        rmd_file
      )
      cat("Created :", rmd_file, "\n")
    }
  }
}

# ------------------------------------------------------------
# Done
# ------------------------------------------------------------

cat("\n============================================================\n")
cat("Project initialized at:\n")
cat(" ", normalizePath(BASE_DIR, mustWork = FALSE), "\n")
cat("============================================================\n\n")
cat("Structure per gene:\n")
cat("  <gene>/\n")
cat("    00_input/           asv_table.csv  taxonomy.csv  metadata.csv\n")
cat("    01_rmd/             .Rmd source files\n")
cat("    02_docs/            workflow notes, parameter records, PI reports\n")
cat("    03_analysis/\n")
cat("      01_QC/            figures/  tables/\n")
cat("      02_alpha/         figures/  tables/\n")
cat("      03_beta/          figures/  tables/\n")
cat("      04_differential/  figures/  tables/\n")
cat("      05_enrichment/    figures/  tables/\n")
cat("  R/\n")
cat("    config.R            sourced in every .Rmd\n")
cat("    utils.R             shared plotting and saving helpers\n\n")
cat("Next steps:\n")
cat("  1. Replace placeholders in 00_input/ with your DADA2 outputs\n")
cat("  2. Open the project from its .Rproj file or keep a .here file at the project root\n")
cat("  3. Open 01_rmd/<step>.Rmd and start your analysis\n\n")
cat("  init_project.R : run ONCE only\n")
cat("  config.R       : sourced automatically inside each .Rmd\n")
