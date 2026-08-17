# ============================================================
# utils.R — Shared constants and plotting helpers
# ============================================================

stage_levels <- c("Tillering", "Stem elongation", "Booting", "Flowering")
genotype_levels <- c("Roelfs_parent", "Roelfs_BNI", "Persia_44", "Unplanted")
condition_levels <- c("Soil", "Hydroponics")
planted_genotypes <- setdiff(genotype_levels, "Unplanted")

condition_cols <- c("Soil" = "#E69F00", "Hydroponics" = "#298c8c")
genotype_cols <- c(
  "Roelfs_parent" = "#fc8d62",
  "Roelfs_BNI" = "#8da0cb",
  "Persia_44" = "#66c2a5",
  "Unplanted" = "#e78ac3"
)
genotype_fill_cols <- c(
  "Roelfs_parent" = "#fdbb9f",
  "Roelfs_BNI" = "#c2cae1",
  "Persia_44" = "#a6dbc9",
  "Unplanted" = "#f0bad7"
)
stage_cols <- c(
  "Tillering" = "#1b9e77",
  "Stem elongation" = "#d95f02",
  "Booting" = "#7570b3",
  "Flowering" = "#e7298a"
)
stage_shapes <- c("Tillering" = 21, "Stem elongation" = 22, "Booting" = 24, "Flowering" = 23)
genotype_shapes <- c("Roelfs_parent" = 21, "Roelfs_BNI" = 22, "Persia_44" = 24, "Unplanted" = 23)
condition_shapes <- c("Soil" = 21, "Hydroponics" = 22)

set_factor_levels <- function(df) {
  if ("condition" %in% names(df)) df$condition <- factor(df$condition, levels = condition_levels)
  if ("method" %in% names(df)) df$method <- factor(df$method, levels = condition_levels)
  if ("genotype" %in% names(df)) df$genotype <- factor(df$genotype, levels = genotype_levels)
  if ("line" %in% names(df)) df$line <- factor(df$line, levels = genotype_levels)
  if ("stage" %in% names(df)) df$stage <- factor(df$stage, levels = stage_levels)
  df
}

clean_compound_names <- function(x) stringr::str_remove(x, "^norm_")

read_metabolite_matrix <- function(path) {
  raw <- readr::read_csv(path, show_col_types = FALSE) |>
    dplyr::rename(compound = 1) |>
    dplyr::mutate(compound = clean_compound_names(compound))

  if (anyDuplicated(raw$compound)) stop("Compound names are duplicated after removing the norm_ prefix.")

  mat <- raw |>
    tibble::column_to_rownames("compound") |>
    as.matrix() |>
    t()
  storage.mode(mat) <- "numeric"
  mat
}

theme_bni <- function(base_size = 7, x_angle = 0, legend_pos = "top") {
  ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = base_size, hjust = 0.5),
      plot.subtitle = ggplot2::element_text(size = base_size - 0.5, colour = "grey20", hjust = 0.5),
      legend.position = legend_pos,
      legend.title = ggplot2::element_text(face = "plain", size = 6.5),
      legend.text = ggplot2::element_text(size = 5.5),
      strip.placement = "outside",
      strip.background = ggplot2::element_rect(fill = "grey95", colour = NA),
      strip.text.x = ggplot2::element_text(face = "plain", size = 6.5, colour = "black", hjust = 0.5),
      strip.text.y = ggplot2::element_text(face = "plain", size = 6.5, colour = "black"),
      axis.text.x = ggplot2::element_text(size = 5.5, colour = "black", angle = x_angle, hjust = ifelse(x_angle > 0, 1, 0.5)),
      axis.text.y = ggplot2::element_text(size = 5.5, colour = "black"),
      axis.title = ggplot2::element_text(size = 6.5),
      axis.line = ggplot2::element_line(linewidth = 0.2, colour = "black"),
      axis.ticks = ggplot2::element_line(linewidth = 0.2, colour = "black"),
      axis.ticks.length = grid::unit(2.9, "pt"),
      panel.grid = ggplot2::element_blank()
    )
}

theme_pcoa <- function(base_size = 7, x_angle = 0, legend_pos = "top") {
  ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(colour = "black", fill = NA, linewidth = 0.3),
      plot.title = ggplot2::element_text(face = "bold", size = base_size, hjust = 0.5),
      plot.subtitle = ggplot2::element_text(size = base_size - 0.5, colour = "grey20", hjust = 0.5),
      legend.position = legend_pos,
      legend.title = ggplot2::element_text(face = "plain", size = 6.5),
      legend.text = ggplot2::element_text(size = 5.5),
      strip.placement = "outside",
      strip.background = ggplot2::element_rect(fill = "grey95", colour = NA),
      strip.text.x = ggplot2::element_text(face = "plain", size = 6.5, colour = "black", hjust = 0.5),
      strip.text.y = ggplot2::element_text(face = "plain", size = 6.5, colour = "black"),
      axis.text.x = ggplot2::element_text(size = 5.5, colour = "black", angle = x_angle, hjust = ifelse(x_angle > 0, 1, 0.5)),
      axis.text.y = ggplot2::element_text(size = 5.5, colour = "black"),
      axis.title = ggplot2::element_text(size = 6.5),
      axis.line = ggplot2::element_line(linewidth = 0.2, colour = "black"),
      axis.ticks = ggplot2::element_line(linewidth = 0.2, colour = "black"),
      axis.ticks.length = grid::unit(2.9, "pt")
    )
}

save_figure <- function(plot, dir, filename, width = 8, height = 6) {
  ggplot2::ggsave(file.path(dir, paste0(filename, ".pdf")), plot = plot, width = width, height = height, device = cairo_pdf)
  ggplot2::ggsave(file.path(dir, paste0(filename, ".png")), plot = plot, width = width, height = height, dpi = 300)
  invisible(plot)
}

save_table <- function(df, dir, filename) {
  readr::write_csv(df, file.path(dir, paste0(filename, ".csv")))
  invisible(df)
}

p_to_stars <- function(p) dplyr::case_when(
  is.na(p) ~ "",
  p < 0.001 ~ "***",
  p < 0.01 ~ "**",
  p < 0.05 ~ "*",
  p < 0.1 ~ ".",
  TRUE ~ "n.s."
)

fmt_p <- function(p) ifelse(is.na(p), "NA", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
fmt_r2 <- function(r2) ifelse(is.na(r2), "NA", sprintf("%.3f", r2))
