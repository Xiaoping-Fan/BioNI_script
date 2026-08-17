# ============================================================
# utils.R  —  BNI Indicator Analysis
# Shared helper functions and aesthetic constants sourced in every .Rmd.
# Usage (from 01_rmd/): source(here::here("R", "utils.R"))
# ============================================================

library(ggplot2)


# ── Factor levels ─────────────────────────────────────────────
# Canonical ordering used for factor() calls and palette ordering
# across all Rmd files. Edit here if levels change.
#
# Column name conventions used throughout the project:
#   condition  : growing method  (was: method / growing_method)
#   genotype   : wheat line      (was: line / wheat_line)
#   stage      : growth stage    (unchanged)

stage_levels     <- c("Tillering", "Stem elongation", "Booting", "Flowering")
genotype_levels  <- c("Roelfs_parent", "Roelfs_BNI", "Persia_44", "Unplanted")
condition_levels <- c("Soil", "Hydroponics")   # Soil always first


# ── Colour palettes ───────────────────────────────────────────
# Use scale_colour_manual(values = condition_cols) etc. in every plot.
# All three palette objects are provided in two alias forms:

# Growing condition
condition_cols <- c(
  "Soil"        = "#E69F00",   # amber
  "Hydroponics" = "#298c8c"    # teal
)

# Wheat genotype (includes Unplanted control)
genotype_cols <- c(
  "Roelfs_parent" = "#fc8d62",   # orange
  "Roelfs_BNI"    = "#8da0cb",   # blue-grey
  "Persia_44"     = "#66c2a5",   # green
  "Unplanted"     = "#e78ac3"    # pink
)

genotype_fill_cols <- c(
  "Roelfs_parent" = "#fdbb9f",
  "Roelfs_BNI"    = "#c2cae1",
  "Persia_44"     = "#a6dbc9",
  "Unplanted"     = "#f0bad7"
)

# Growth stage (colour)
stage_cols <- c(
  "Tillering"       = "#1b9e77",
  "Stem elongation" = "#d95f02",
  "Booting"         = "#7570b3",
  "Flowering"       = "#e7298a"
)

# Growth stage (point shape) — filled shapes for colour + fill mapping
stage_shapes <- c(
  "Tillering"       = 21,   # circle
  "Stem elongation" = 22,   # square
  "Booting"         = 24,   # triangle (up)
  "Flowering"       = 23    # diamond
)


# ── set_factor_levels() ───────────────────────────────────────
# Re-apply canonical factor levels when loading data in downstream Rmd files.
# Call once after readRDS(INPUT$raw) or read_csv().
#
# Usage:
#   data <- readRDS(INPUT$raw) |> set_factor_levels()

set_factor_levels <- function(df) {
  df |>
    dplyr::mutate(
      condition = factor(condition, levels = condition_levels),
      genotype  = factor(genotype,  levels = genotype_levels),
      stage     = factor(stage,     levels = stage_levels)
    )
}


# ── theme_bni() ──────────────────────────────────────────────
# Unified ggplot2 theme for all BNI figures.
# Built on theme_classic() for a clean, publication-ready look.
#
# Arguments:
#   base_size  : base font size in pts (default 10)
#   x_angle    : x-axis text rotation angle (default 0)
#   legend_pos : "top" | "bottom" | "right" | "none" (default "top")
#
# Usage:
#   p + theme_bni()
#   p + theme_bni(base_size = 12, x_angle = 25, legend_pos = "right")

theme_bni <- function(base_size  = 7,
                      x_angle    = 0,
                      legend_pos = "top") {
  theme_classic(base_size = base_size) +
    theme(
      # Title
      plot.title        = element_text(face = "bold", size = base_size, hjust = 0.5),
      plot.subtitle     = element_text(size = base_size - 0.5, colour = "grey20", hjust = 0.5),
      # Legend
      legend.position   = legend_pos,
      legend.title      = element_text(face = "plain", size = 6.5),
      legend.text       = element_text(size = 5.5),
      # Facet strips
      strip.placement   = "outside",
      strip.background  = element_rect(fill = "grey95", color = NA),
      strip.text.x      = element_text(face = "plain", size = 6.5,
                                       colour = "black", hjust = 0.5),
      strip.text.y      = element_text(face = "plain", size = 6.5 ,
                                       colour = "black"),
      # Axes
      axis.text.x       = element_text(size = 5.5, colour = "black",
                                       angle = x_angle,
                                       hjust = ifelse(x_angle > 0, 1, 0.5)),
      axis.text.y       = element_text(size = 5.5, colour = "black"),
      axis.title        = element_text(size = 6.5),
      axis.line         = element_line(linewidth = 0.2, colour = "black"),
      axis.ticks        = element_line(linewidth = 0.2, colour = "black"),
      axis.tick.length  = unit(2.9, "pt"),
      # Panel
      panel.grid        = element_blank()
    )
}


theme_pcoa <- function(base_size  = 7,
                       x_angle    = 0,
                       legend_pos = "top") {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid        = element_blank(),
      panel.border      = element_rect(colour = "black", fill = NA, linewidth = 0.3),
      # Title
      plot.title        = element_text(face = "bold", size = base_size, hjust = 0.5),
      plot.subtitle     = element_text(size = base_size - 0.5, colour = "grey20", hjust = 0.5),
      # Legend
      legend.position   = legend_pos,
      legend.title      = element_text(face = "plain", size = 6.5),
      legend.text       = element_text(size = 5.5),
      # Facet strips
      strip.placement   = "outside",
      strip.background  = element_rect(fill = "grey95", color = NA),
      strip.text.x      = element_text(face = "plain", size = 6.5,
                                       colour = "black", hjust = 0.5),
      strip.text.y      = element_text(face = "plain", size = 6.5 ,
                                       colour = "black"),
      # Axes
      axis.text.x       = element_text(size = 5.5, colour = "black",
                                       angle = x_angle,
                                       hjust = ifelse(x_angle > 0, 1, 0.5)),
      axis.text.y       = element_text(size = 5.5, colour = "black"),
      axis.title        = element_text(size = 6.5),
      axis.line         = element_line(linewidth = 0.2, colour = "black"),
      axis.ticks        = element_line(linewidth = 0.2, colour = "black"),
      axis.tick.length  = unit(2.9, "pt"),
    )
}

# ── save_figure() ────────────────────────────────────────────
# Save a ggplot as both PDF and PNG in one call.
#
# Arguments:
#   plot     : ggplot object
#   dir      : output directory (use paths$figures from get_paths())
#   filename : name WITHOUT extension
#   width    : figure width in inches (default 8)
#   height   : figure height in inches (default 6)
#
# Usage:
#   save_figure(p, paths$figures, "pcoa_all_traits")
#   save_figure(p, paths$figures, "radar_norm", width = 7, height = 7)

save_figure <- function(plot, dir, filename, width = 8, height = 6) {
  ggsave(file.path(dir, paste0(filename, ".pdf")),
         plot = plot, width = width, height = height)
  ggsave(file.path(dir, paste0(filename, ".png")),
         plot = plot, width = width, height = height, dpi = 300)
  invisible(plot)
}


# ── save_table() ─────────────────────────────────────────────
# Save a data frame as CSV to the tables/ output directory.
#
# Arguments:
#   df       : data frame
#   dir      : output directory (use paths$tables from get_paths())
#   filename : name WITHOUT extension
#
# Usage:
#   save_table(permanova_result, paths$tables, "permanova_result")
#   save_table(cld_df, paths$tables, "cld_radar_stats")

save_table <- function(df, dir, filename) {
  write.csv(df,
            file      = file.path(dir, paste0(filename, ".csv")),
            row.names = FALSE)
  invisible(df)
}


# ── normalise_01() ───────────────────────────────────────────
# Min-max normalise a numeric vector to [0, 1]. NA values are preserved.
# Used in 02_standardisation.Rmd and 06_radar_chart.Rmd.
#
# Usage:
#   df_norm <- df |> mutate(across(all_of(TRAIT_COLS), normalise_01))

normalise_01 <- function(x) {
  rng <- range(x, na.rm = TRUE)
  if (diff(rng) == 0) return(rep(0, length(x)))
  (x - rng[1]) / diff(rng)
}


# ── normalise_11() ───────────────────────────────────────────
# Rescale a numeric vector to [-1, 1]. NA values are preserved.
# Retained for completeness; this path was abandoned in the final analysis
# (see 02_standardisation.Rmd for the comparison and decision).

normalise_11 <- function(x) {
  rng <- range(x, na.rm = TRUE)
  if (diff(rng) == 0) return(rep(0, length(x)))
  2 * (x - rng[1]) / diff(rng) - 1
}


# ── radar_area() ─────────────────────────────────────────────
# Compute radar chart polygon area for one row of [0,1] trait values.
#
# Formula (regular polygon approximation):
#   A = (1/2) * sum_i( r_i * r_{i+1} * sin(2*pi/n) )
# where n = number of traits, r_i = [0,1] trait value.
#
# Arguments:
#   vals : numeric vector of [0,1] values (one sample, n traits in order)
#
# Returns: scalar area value
#
# Normalised area (used in 07_radar_stats.Rmd):
#   Divide by the unit polygon area (all r_i = 1) to make
#   Soil and Hydroponics samples comparable despite different trait counts.
#
#   unit_area <- radar_area(rep(1, length(trait_vals)))
#   norm_area <- radar_area(trait_vals) / unit_area
#
# Usage:
#   df |>
#     rowwise() |>
#     mutate(
#       area      = radar_area(c_across(all_of(TRAIT_COLS))),
#       unit_area = radar_area(rep(1, length(TRAIT_COLS))),
#       norm_area = area / unit_area
#     ) |>
#     ungroup()

radar_area <- function(vals) {
  n     <- length(vals)
  angle <- 2 * pi / n
  idx   <- seq_len(n)
  next_ <- c(idx[-1], idx[1])
  0.5 * sum(vals[idx] * vals[next_] * sin(angle))
}
