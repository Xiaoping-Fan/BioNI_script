# ============================================================
# utils.R
# Shared helper functions used across all three genes.
# Usage (from 01_rmd/): source('../../R/utils.R')
# ============================================================

library(ggplot2)
library(RColorBrewer)

# ------------------------------------------------------------
# theme_microbiome()
#
# Unified ggplot2 theme for all figures in this project.
# Built on theme_classic() for a clean, publication-ready look.
#
# Arguments:
#   base_size  : base font size in pts (default 11)
#   x_angle    : rotation angle for x-axis text (default 25)
#   legend_pos : legend position, e.g. "bottom", "right", "none" (default "bottom")
#
# Usage:
#   p + theme_microbiome()
#   p + theme_microbiome(base_size = 12, x_angle = 45, legend_pos = "right")
# ------------------------------------------------------------

theme_microbiome <- function(base_size  = 7,
                              x_angle    = 25,
                              legend_pos = "top") {
  theme_classic(base_size = base_size) +
    theme(
      # Title
      plot.title        = element_text(face = "bold", size = base_size, hjust = 0.5),
      plot.subtitle     = element_text(size = base_size - 0.5, colour = "grey40", hjust = 0.5),
      # Legend
      legend.position   = legend_pos,
      legend.title      = element_text(face = "plain", size = 6.5),
      legend.text       = element_text(face = "plain", size = 5.5),
      # Facet strips (outside, no background box)
      strip.placement   = "outside",
      strip.background  = element_rect(fill = "grey95", color = NA),
      strip.text.x      = element_text(face = "plain", size = 6.5,
                                       colour = "black", hjust = 0.5),
      strip.text.y      = element_text(face = "plain", size = 6.5,
                                       colour = "black"),
      # Axes text
      axis.text.x       = element_text(size = 5.5, colour = "black",
                                       angle = x_angle,
                                       hjust = ifelse(x_angle > 0, 1, 0.5)),
      axis.text.y       = element_text(size = 5.5, colour = "black"),
      axis.title        = element_text(size = 6.5),
      # Axis lines and ticks
      axis.line         = element_line(linewidth = 0.2, colour = "black"),
      axis.ticks        = element_line(linewidth = 0.2, colour = "black"),
      axis.tick.length  = unit(2.9, "pt"),
      # Panel
      panel.grid.minor  = element_blank(),
      panel.grid.major  = element_blank()
    )
}

# ------------------------------------------------------------
# save_figure()
#
# Save a ggplot figure as both PDF and PNG in one call.
#
# Arguments:
#   plot     : ggplot object
#   dir      : output directory (use paths$figures from get_paths())
#   filename : file name WITHOUT extension
#   width    : figure width in inches (default 8)
#   height   : figure height in inches (default 6)
#
# Usage:
#   save_figure(p, paths$figures, "fig1_diversity_boxplot")
#   save_figure(p, paths$figures, "fig2_pcoa", width = 10, height = 6)
# ------------------------------------------------------------

save_figure <- function(plot, dir, filename, width = 8, height = 6) {
  ggsave(file.path(dir, paste0(filename, ".pdf")),
         plot = plot, width = width, height = height)
  ggsave(file.path(dir, paste0(filename, ".png")),
         plot = plot, width = width, height = height, dpi = 300)
}


# Normalise NA / blank taxonomy labels to "Unassigned"
normalize_taxon <- function(x) {
  x <- as.character(x)
  ifelse(is.na(x) | x == "" | x == "NA", "Unassigned", x)
}

# Set3-based palette with n colours; "Other" always forced to grey
# Usage: pal <- make_taxa_palette(c("Firmicutes", "Proteobacteria", "Other"))
make_taxa_palette <- function(levels_vec, other_col = "grey85") {
  base <- RColorBrewer::brewer.pal(12, "Set3")
  pal  <- setNames(rep(base, length.out = length(levels_vec)), levels_vec)
  if ("Other" %in% names(pal)) pal[["Other"]] <- other_col
  pal
}