# Run this script from the project root only when recreating empty folders.
root <- normalizePath(".", mustWork = TRUE)
steps <- c(
  "01_metabolite_content",
  "02_metabolite_ordination",
  "03_random_forest",
  "04_random_forest_robustness"
)

dirs <- c("00_input", "01_rmd", "02_docs", "R", "archive/rmd", "archive/results")
for (step in steps) dirs <- c(dirs, file.path("03_analysis", step, c("figures", "tables")))
for (dir in dirs) dir.create(file.path(root, dir), recursive = TRUE, showWarnings = FALSE)
file.create(file.path(root, ".here"))
cat("Project folders checked at:", root, "\n")
