# ============================================================
# ordination_helpers.R — PCoA, PERMANOVA and final plot helpers
# ============================================================

enforce_factors <- function(df) dplyr::mutate(
  df,
  stage = factor(stage, levels = stage_levels),
  genotype = factor(genotype, levels = genotype_levels),
  condition = factor(condition, levels = condition_levels)
)

build_perm_label <- function(table, terms = c("condition", "genotype", "stage")) {
  rows <- dplyr::filter(table, Term %in% terms)
  if (!nrow(rows)) return("PERMANOVA: no results")
  paste(apply(rows, 1, function(row) sprintf("%s: R²=%s, p=%s", row["Term"], fmt_r2(as.numeric(row["R2"])), fmt_p(as.numeric(row["p"])))), collapse = "\n")
}

run_perm_global <- function(distance, metadata, formula_rhs = "condition + genotype + stage", distance_label = "distance", permutations = N_PERMS) {
  matrix <- as.matrix(distance)
  ids <- intersect(rownames(matrix), metadata$SampleID)
  meta <- metadata |>
    dplyr::filter(SampleID %in% ids) |>
    dplyr::arrange(match(SampleID, ids)) |>
    droplevels()
  set.seed(123)
  result <- vegan::adonis2(stats::as.formula(paste("as.dist(matrix[ids, ids]) ~", formula_rhs)), data = meta, permutations = permutations, by = "margin")
  as.data.frame(result) |>
    tibble::rownames_to_column("Term") |>
    dplyr::rename(p = `Pr(>F)`) |>
    dplyr::mutate(distance = distance_label, permutations = permutations)
}

build_stage_results <- function(distance, metadata, permutations = N_PERMS) {
  matrix <- as.matrix(distance)
  purrr::map(setNames(condition_levels, condition_levels), function(condition_i) {
    purrr::map(setNames(stage_levels, stage_levels), function(stage_i) {
      meta <- metadata |>
        dplyr::filter(condition == condition_i, stage == stage_i, genotype != "Unplanted") |>
        droplevels()
      ids <- intersect(meta$SampleID, rownames(matrix))
      meta <- meta |>
        dplyr::filter(SampleID %in% ids) |>
        dplyr::arrange(match(SampleID, ids))
      if (nrow(meta) < 4 || dplyr::n_distinct(meta$genotype) < 2) return(NULL)

      distance_sub <- as.dist(matrix[ids, ids])
      ordination <- ape::pcoa(distance_sub)
      variance <- round(100 * ordination$values$Relative_eig[1:2], 2)
      scores <- as.data.frame(ordination$vectors[, 1:2, drop = FALSE]) |>
        tibble::rownames_to_column("SampleID") |>
        dplyr::rename(PC1 = Axis.1, PC2 = Axis.2) |>
        dplyr::inner_join(meta, by = "SampleID")

      set.seed(123)
      permanova <- vegan::adonis2(distance_sub ~ genotype, data = meta, permutations = permutations, by = "margin")
      list(scores = scores, var1 = variance[1], var2 = variance[2], perm_R2 = permanova["genotype", "R2"], perm_p = permanova["genotype", "Pr(>F)"])
    })
  })
}

make_stage_pcoa <- function(results, condition_i, method_label = "") {
  plots <- purrr::map(stage_levels, function(stage_i) {
    result <- results[[condition_i]][[stage_i]]
    if (is.null(result)) return(ggplot2::ggplot() + ggplot2::theme_void() + ggplot2::labs(title = stage_i, subtitle = "n < 4"))

    data <- enforce_factors(result$scores)
    annotation <- sprintf("R²=%s\np=%s", fmt_r2(result$perm_R2), fmt_p(result$perm_p))
    ggplot2::ggplot(data, ggplot2::aes(PC1, PC2)) +
      geom_point(aes(fill = genotype, shape = genotype), size = 2, colour = "black", stroke = 0.25, alpha = 0.85) +
      annotate("text", x = -Inf, y = Inf, label = annotation, hjust = -0.05, vjust = 1.1, size = 2.2, colour = "grey15") +
      scale_fill_manual(values = genotype_cols[planted_genotypes], name = "Genotype", drop = FALSE) +
      scale_shape_manual(values = genotype_shapes[planted_genotypes], name = "Genotype", drop = FALSE) +
      ggh4x::force_panelsizes(rows = grid::unit(3.5, "cm"), cols = grid::unit(3.5, "cm")) +
      labs(x = sprintf("Axis1 (%.1f%%)", result$var1), y = sprintf("Axis2 (%.1f%%)", result$var2), title = stage_i) +
      theme_pcoa(base_size = 7, legend_pos = "none") +
      theme(plot.title = element_text(size = 7, hjust = 0.5))
  })

  patchwork::wrap_plots(plots, nrow = 1, guides = "collect") +
    patchwork::plot_annotation(title = paste0(method_label, " – ", condition_i), subtitle = "Each panel = subset ordination; axis % = variance within that stage") &
    theme(legend.position = "right")
}

make_global_pcoa <- function(scores, x_label, y_label, permanova_label, title = "") {
  data <- scores |>
    enforce_factors() |>
    dplyr::filter(genotype != "Unplanted") |>
    droplevels()

  dummy <- tibble::tibble(
    PC1 = 0, PC2 = 0,
    genotype = factor(planted_genotypes, levels = planted_genotypes)
  )

  ggplot2::ggplot(data, ggplot2::aes(PC1, PC2)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.2) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.2) +
    geom_point(data = dplyr::filter(data, condition == "Hydroponics"), aes(fill = genotype, shape = stage), size = 2, alpha = 0.85, stroke = 0, colour = "transparent") +
    geom_point(data = dplyr::filter(data, condition == "Soil"), aes(fill = genotype, shape = stage), size = 1.8, alpha = 0.85, stroke = 0.25, colour = "black") +
    annotate("text", x = -Inf, y = Inf, label = permanova_label, hjust = -0.04, vjust = 1.1, size = 1.93, colour = "grey15") +
    scale_fill_manual(values = genotype_cols[planted_genotypes], limits = planted_genotypes, drop = FALSE, name = "Genotype\n(Hydroponics)") +
    scale_shape_manual(values = stage_shapes, drop = FALSE, name = "Stage") +
    guides(
      fill = guide_legend(order = 2, override.aes = list(shape = 21, colour = "transparent", stroke = 0, alpha = 1, size = 2.2)),
      shape = guide_legend(order = 1, override.aes = list(shape = unname(stage_shapes[stage_levels]), fill = "white", colour = "black", stroke = 0.25, size = 2))
    ) +
    ggnewscale::new_scale_fill() +
    geom_point(data = dummy, aes(PC1, PC2, fill = genotype), inherit.aes = FALSE, shape = 21, size = 0.01, alpha = 0, stroke = 0.25, colour = "black", show.legend = TRUE) +
    scale_fill_manual(values = genotype_cols[planted_genotypes], limits = planted_genotypes, drop = FALSE, name = "Genotype\n(Soil)") +
    guides(fill = guide_legend(order = 3, override.aes = list(shape = 21, colour = "black", stroke = 0.25, size = 2, alpha = 1))) +
    ggh4x::force_panelsizes(rows = grid::unit(3.5, "cm"), cols = grid::unit(3.5, "cm")) +
    labs(x = x_label, y = y_label, title = title) +
    theme_pcoa(base_size = 7, legend_pos = "right") +
    theme(legend.spacing.y = grid::unit(0.12, "cm"), legend.key.height = grid::unit(0.3, "cm"))
}