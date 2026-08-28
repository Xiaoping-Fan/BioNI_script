# ============================================================
# bni_profiles_helpers.R
# ============================================================

# ── general-helpers ───────────────────────────────────────────────
p_to_stars <- function(p) {
  case_when(
    is.na(p) ~ "",
    p < 0.001 ~ "***",
    p < 0.01 ~ "**",
    p < 0.05 ~ "*",
    TRUE ~ "n.s."
  )
}

format_p <- function(p) {
  if (is.na(p)) {
    return("NA")
  }
  if (p < 0.0001) {
    return("< 0.0001")
  }
  if (p < 0.001) {
    return("< 0.001")
  }
  sprintf("= %.3f", p)
}

scale_01_df <- function(df, traits) {
  df |>
    mutate(across(all_of(traits), \(x) {
      if (all(is.na(x))) {
        return(x)
      }
      rng <- range(x, na.rm = TRUE)
      if (!all(is.finite(rng)) || diff(rng) == 0) {
        return(rep(0.5, length(x)))
      }
      (x - rng[1]) / diff(rng)
    }))
}

mean_or_na <- function(x) {
  if (all(is.na(x))) {
    NA_real_
  } else {
    mean(x, na.rm = TRUE)
  }
}

se_or_na <- function(x) {
  n <- sum(!is.na(x))
  if (n < 2) {
    NA_real_
  } else {
    sd(x, na.rm = TRUE) / sqrt(n)
  }
}

axis_breaks_with_limits <- function(limits,
                                    observed = NULL,
                                    n = 5) {
  if (is.null(limits) || length(limits) != 2) {
    return(ggplot2::waiver())
  }

  effective <- limits

  if (!is.null(observed)) {
    observed <- observed[is.finite(observed)]
    if (length(observed)) {
      if (!is.finite(effective[1])) {
        effective[1] <- min(observed)
      }
      if (!is.finite(effective[2])) {
        effective[2] <- max(observed)
      }
    }
  }

  if (any(!is.finite(effective)) || effective[1] >= effective[2]) {
    return(ggplot2::waiver())
  }

  internal <- pretty(effective, n = n)
  internal <- internal[internal > effective[1] &
    internal < effective[2]]
  finite_limits <- limits[is.finite(limits)]

  sort(unique(c(finite_limits, internal)))
}

safe_sheet_name <- function(x) {
  x <- str_replace_all(x, "[:\\\\/?*\\[\\]]", "_")
  str_sub(x, 1, 31)
}

write_workbook <- function(sheets, path) {
  workbook <- openxlsx::createWorkbook()

  used_names <- character()

  walk2(names(sheets), sheets, \(sheet_name, sheet_data) {
    sheet_name <- safe_sheet_name(sheet_name)

    if (sheet_name %in% used_names) {
      suffix <- sum(used_names == sheet_name) + 1
      sheet_name <- str_sub(paste0(sheet_name, "_", suffix), 1, 31)
    }

    used_names <<- c(used_names, sheet_name)

    openxlsx::addWorksheet(workbook, sheet_name)
    openxlsx::writeData(workbook, sheet_name, as.data.frame(sheet_data))
    openxlsx::freezePane(workbook, sheet_name, firstRow = TRUE)

    if (ncol(sheet_data) > 0) {
      openxlsx::setColWidths(workbook,
        sheet_name,
        cols = seq_len(ncol(sheet_data)),
        widths = "auto"
      )
    }
  })

  openxlsx::saveWorkbook(workbook, path, overwrite = TRUE)
  invisible(path)
}

save_complex_heatmap <- function(heatmap_object, filename, width, height) {
  pdf(file.path(figure_dir, paste0(filename, ".pdf")),
    width = width, height = height )
  draw(heatmap_object)
  dev.off()

  png(
    file.path(figure_dir, paste0(filename, ".png")),
    width = width, height = height, units = "in", res = 320 )
  draw(heatmap_object)
  dev.off()

  invisible(heatmap_object)
}

normalise_join_keys <- function(df, keys) {
  df |>
    mutate(across(all_of(keys), as.character))
}

assert_unique_keys <- function(df, keys, object_name) {
  duplicate_keys <- df |>
    count(across(all_of(keys)), name = "n") |>
    filter(n > 1)

  if (nrow(duplicate_keys)) {
    preview <- paste(capture.output(print(head(
      duplicate_keys, 10
    ))), collapse = "\n")

    stop(object_name, " contains duplicated join keys:\n", preview)
  }

  invisible(df)
}

# ── model-helpers ───────────────────────────────────────────────
EMM_MODE <- "df.error"

get_terms <- function(dat,
                      candidates = c("condition", "stage", "genotype")) {
  candidates[vapply(dat[candidates], \(x) n_distinct(droplevels(factor(x))) > 1, logical(1))]
}

build_formula <- function(dat, response = "value") {
  terms <- get_terms(dat)

  if (length(terms)) {
    reformulate(paste(terms, collapse = " * "), response)
  } else {
    reformulate("1", response)
  }
}

formula_text <- function(x) {
  paste(deparse(x), collapse = " ")
}

response_data <- function(df, response) {
  df |>
    filter(genotype != "Unplanted") |>
    dplyr::select(condition, genotype, stage, value = all_of(response)) |>
    filter(if_all(everything(), ~ !is.na(.x)), is.finite(value)) |>
    mutate(
      condition = factor(condition, levels = condition_levels),
      genotype = factor(genotype, levels = genotype_levels),
      stage = factor(stage, levels = stage_levels)
    ) |>
    droplevels()
}

restore_design_vars <- function(tbl, dat) {
  for (variable in c("condition", "stage")) {
    if (!variable %in% names(tbl)) {
      tbl[[variable]] <- dat[[variable]][1]
    }
  }

  tbl |>
    dplyr::select(any_of(c("condition", "stage", "genotype")), everything())
}

fit_gaussian_model <- function(dat) {
  terms <- get_terms(dat)
  formula <- build_formula(dat)
  variance_group_name <- NULL

  if (all(c("condition", "stage") %in% terms)) {
    dat <- dat |>
      mutate(variance_group = interaction(condition, stage, drop = TRUE))
    variance_group_name <- "condition_stage"
  } else if ("stage" %in% terms) {
    dat <- dat |>
      mutate(variance_group = stage)
    variance_group_name <- "stage"
  } else if ("condition" %in% terms) {
    dat <- dat |>
      mutate(variance_group = condition)
    variance_group_name <- "condition"
  }

  equal_model <- tryCatch(
    nlme::gls(formula, data = dat, method = "REML"),
    error = \(e) NULL
  )

  if (is.null(equal_model)) {
    model <- lm(formula, data = dat)

    attr(model, "model_info") <- tibble(
      model_type = "lm",
      formula = formula_text(formula),
      variance_group = "equal",
      AIC_equal = AIC(model),
      AIC_varIdent = NA_real_
    )

    attr(model, "model_data") <- dat
    return(model)
  }

  variance_model <- if (is.null(variance_group_name)) {
    NULL
  } else {
    tryCatch(
      nlme::gls(
        formula,
        data = dat,
        weights = nlme::varIdent(form = ~ 1 | variance_group),
        method = "REML"
      ),
      error = \(e) NULL
    )
  }

  use_variance_model <- !is.null(variance_model) &&
    AIC(variance_model) + 2 < AIC(equal_model)

  model <- if (use_variance_model) {
    variance_model
  } else {
    equal_model
  }

  attr(model, "model_info") <- tibble(
    model_type = if (use_variance_model) {
      "gls_varIdent"
    } else {
      "gls_equal_variance"
    },
    formula = formula_text(formula),
    variance_group = if (use_variance_model) {
      variance_group_name
    } else {
      "equal"
    },
    AIC_equal = AIC(equal_model),
    AIC_varIdent = if (is.null(variance_model)) {
      NA_real_
    } else {
      AIC(variance_model)
    }
  )

  attr(model, "model_data") <- dat
  model
}

joint_table <- function(model,
                        by = NULL,
                        data = attr(model, "model_data")) {
  as.data.frame(
    emmeans::joint_tests(
      model,
      by = by,
      data = data,
      mode = EMM_MODE,
      show0df = TRUE,
      showconf = TRUE
    )
  ) |>
    mutate(p_stars = p_to_stars(p.value))
}

joint_label <- function(joint_tests) {
  term_column <- grep("model.*term",
    names(joint_tests),
    value = TRUE,
    ignore.case = TRUE
  )[1]

  if (is.na(term_column)) {
    return("")
  }

  keep <- !grepl("confounded", joint_tests[[term_column]], ignore.case = TRUE) &
    (is.na(joint_tests$df1) | joint_tests$df1 > 0)

  paste0(joint_tests[[term_column]][keep], ": ", joint_tests$p_stars[keep], collapse = "\n")
}

clean_letters <- function(x) {
  characters <- strsplit(gsub("\\s+", "", x), "")[[1]]
  paste(sort(unique(characters)), collapse = "")
}

relabel_cld_group <- function(data, letters) {
  data$cld_raw <- vapply(data$.group, clean_letters, character(1))

  used <- sort(unique(unlist(strsplit(
    paste(data$cld_raw, collapse = ""), ""
  ))))

  if (!length(used)) {
    data$cld <- "a"
    return(data)
  }

  letter_max <- vapply(used, \(letter) max(data$emmean[grepl(letter, data$cld_raw)], na.rm = TRUE), numeric(1))

  old_letters <- used[order(letter_max, decreasing = TRUE)]
  new_letters <- strsplit(letters, "")[[1]][seq_along(old_letters)]
  letter_map <- setNames(new_letters, old_letters)

  data$cld <- vapply(data$cld_raw, \(label) {
    mapped <- unname(letter_map[strsplit(label, "")[[1]]])
    mapped <- mapped[!is.na(mapped)]
    paste(sort(unique(mapped)), collapse = "")
  }, character(1))

  data
}

cld_from_emm <- function(emm,
                         adjust = "tukey",
                         letters = "abcdefghijklmnopqrstuvwxyz") {
  output <- as.data.frame(multcomp::cld(emm, Letters = letters, adjust = adjust))

  by_variables <- intersect(c("condition", "stage"), names(output))

  output <- if (length(by_variables)) {
    output |>
      group_by(across(all_of(by_variables))) |>
      group_modify(~ relabel_cld_group(.x, letters)) |>
      ungroup()
  } else {
    relabel_cld_group(output, letters)
  }

  output |>
    transmute(across(any_of(c(
      "condition", "stage", "genotype"
    ))), cld)
}

# Stage comparisons within each condition x genotype combination.
# CLD letters are relabelled so that the highest estimated marginal mean
# receives "a", consistent with the existing genotype-within-stage CLDs.
stage_cld_from_model <- function(model,
                                 data = attr(model, "model_data"),
                                 adjust = "tukey",
                                 letters = "abcdefghijklmnopqrstuvwxyz") {
  by_variables <- intersect(c("condition", "genotype"), names(data))
  
  stage_emm <- emmeans::emmeans(
    model,
    specs = "stage",
    by = by_variables,
    data = data,
    mode = EMM_MODE
  )
  
  output <- as.data.frame(
    multcomp::cld(stage_emm, Letters = letters, adjust = adjust)
  )
  
  if (length(by_variables)) {
    output <- output |>
      group_by(across(all_of(by_variables))) |>
      group_modify(~ relabel_cld_group(.x, letters)) |>
      ungroup()
  } else {
    output <- relabel_cld_group(output, letters)
  }
  
  output |>
    transmute(
      across(any_of(c("condition", "genotype", "stage"))),
      emmean, SE, df,
      across(any_of(c("lower.CL", "upper.CL"))),
      cld = cld
    )
}


condition_joint_p_label <- function(joint_tests, condition_value = NULL) {
  data <- joint_tests
  
  if (!is.null(condition_value) && "condition" %in% names(data)) {
    data <- data |>
      filter(as.character(condition) == condition_value)
  }
  
  term_column <- grep(
    "model.*term", names(data), value = TRUE, ignore.case = TRUE
  )[1]
  
  if (is.na(term_column) || !"p.value" %in% names(data) || !nrow(data)) {
    return("")
  }
  
  wanted_terms <- c("stage", "genotype", "stage:genotype")
  display_labels <- c("Stage", "Genotype", "Stage × genotype")
  
  rows <- match(wanted_terms, as.character(data[[term_column]]))
  keep <- !is.na(rows)
  
  if (!any(keep)) {
    return("")
  }
  
  paste0(
    display_labels[keep],
    ": p ",
    vapply(data$p.value[rows[keep]], format_p, character(1)),
    collapse = "\n"
  )
}


diagnose_model <- function(model) {
  model_data <- attr(model, "model_data")
  model_info <- attr(model, "model_info")

  residual_values <- if (inherits(model, "gls")) {
    residuals(model, type = "normalized")
  } else {
    residuals(model)
  }

  residual_df <- tibble(residuals = as.numeric(residual_values))

  if ("variance_group" %in% names(model_data)) {
    residual_df$variance_group <- model_data$variance_group
  }

  shapiro_p <- tryCatch(
    shapiro.test(residual_df$residuals)$p.value,
    error = \(e) NA_real_
  )

  levene_p <- if ("variance_group" %in% names(residual_df) &&
    n_distinct(residual_df$variance_group) > 1) {
    tryCatch(
      car::leveneTest(
        residuals ~ variance_group,
        data = residual_df,
        center = median
      )$`Pr(>F)`[1],
      error = \(e) NA_real_
    )
  } else {
    NA_real_
  }

  tibble(
    model_type = model_info$model_type,
    shapiro_p = shapiro_p,
    levene_p = levene_p,
    levene_role = if_else(
      model_info$model_type == "gls_varIdent",
      "post-fit variance-structure check",
      "equal-variance diagnostic"
    ),
    deviation_noted = case_when(
      !is.na(shapiro_p) &&
        shapiro_p < 0.05 &&
        !is.na(levene_p) &&
        levene_p < 0.05 ~ "normality and variance",
      !is.na(shapiro_p) &&
        shapiro_p < 0.05 ~ "normality",
      !is.na(levene_p) &&
        levene_p < 0.05 ~ "variance",
      TRUE ~ "none"
    ),
    n = length(residual_values)
  )
}

run_gaussian_response <- function(df, response, cld_adjust = "tukey") {
  data <- response_data(df, response)

  if (!nrow(data)) {
    return(NULL)
  }

  model <- fit_gaussian_model(data)
  model_data <- attr(model, "model_data")
  model_info <- attr(model, "model_info") |>
    mutate(
      response = response,
      n_used = nrow(model_data),
      .before = 1
    )

  terms <- get_terms(model_data)

  joint_global <- joint_table(model, data = model_data) |>
    mutate(
      response = response,
      model_type = model_info$model_type,
      .before = 1
    )

  joint_condition <- if ("condition" %in% terms) {
    joint_table(model, by = "condition", data = model_data) |>
      mutate(
        response = response,
        model_type = model_info$model_type,
        .before = 1
      )
  } else {
    tibble()
  }

  condition_contrasts <- if ("condition" %in% terms) {
    overall <- as.data.frame(pairs(
      emmeans(model, ~condition, data = model_data, mode = EMM_MODE),
      adjust = "tukey"
    )) |>
      mutate(
        response = response,
        scope = "overall",
        p_stars = p_to_stars(p.value),
        .before = 1
      )

    by_stage <- if ("stage" %in% terms) {
      as.data.frame(pairs(
        emmeans(
          model,
          ~ condition | stage,
          data = model_data,
          mode = EMM_MODE
        ),
        adjust = "tukey"
      )) |>
        mutate(
          response = response,
          scope = "within_stage",
          p_stars = p_to_stars(p.value),
          .before = 1
        )
    } else {
      tibble()
    }

    by_stage_genotype <- if (all(c("stage", "genotype") %in% terms)) {
      as.data.frame(pairs(
        emmeans(
          model,
          ~ condition | stage * genotype,
          data = model_data,
          mode = EMM_MODE
        ),
        adjust = "tukey"
      )) |>
        mutate(
          response = response,
          scope = "within_stage_genotype",
          p_stars = p_to_stars(p.value),
          .before = 1
        )
    } else {
      tibble()
    }

    bind_rows(overall, by_stage, by_stage_genotype)
  } else {
    tibble()
  }

  by_variables <- intersect(c("condition", "stage"), terms)

  genotype_emm <- emmeans(
    model,
    specs = "genotype",
    by = by_variables,
    data = model_data,
    mode = EMM_MODE
  )

  cld <- cld_from_emm(genotype_emm, adjust = cld_adjust) |>
    restore_design_vars(model_data) |>
    mutate(response = response, .before = 1)

  pairwise <- as.data.frame(pairs(genotype_emm, adjust = "tukey")) |>
    mutate(
      response = response,
      p_stars = p_to_stars(p.value),
      .before = 1
    ) |>
    restore_design_vars(model_data)

  summary <- data |>
    group_by(condition, stage, genotype) |>
    summarise(
      mean = mean(value, na.rm = TRUE),
      se = se_or_na(value),
      n = sum(!is.na(value)),
      .groups = "drop"
    ) |>
    left_join(
      cld |>
        dplyr::select(condition, stage, genotype, cld),
      by = c("condition", "stage", "genotype")
    ) |>
    mutate(
      response = response,
      cld = replace_na(cld, ""),
      .before = 1
    )

  cell_counts <- data |>
    count(condition, genotype, stage, name = "n") |>
    mutate(response = response, .before = 1)

  diagnostics <- diagnose_model(model) |>
    mutate(response = response, .before = 1)

  list(
    model = model,
    model_info = model_info,
    joint_global = joint_global,
    joint_condition = joint_condition,
    condition_contrasts = condition_contrasts,
    pairwise = pairwise,
    cld = cld,
    summary = summary,
    cell_counts = cell_counts,
    diagnostics = diagnostics
  )
}

# ── fig1b-functions ───────────────────────────────────────────────

drop_all_na <- function(df, traits) {
  mat <- as.matrix(df[traits])
  keep_rows <- rowSums(!is.na(mat)) > 0
  keep_cols <- colSums(!is.na(mat)) > 0

  list(df = df[keep_rows, , drop = FALSE], traits = traits[keep_cols])
}

fill_na_group_mean <- function(df, traits) {
  df |>
    group_by(condition, genotype, stage) |>
    mutate(across(all_of(traits), \(x) if_else(is.na(x), mean(x, na.rm = TRUE), x))) |>
    ungroup()
}

run_pcoa <- function(df, traits) {
  matrix <- as.matrix(df[traits])
  distance <- vegan::vegdist(matrix, method = "bray")

  pcoa <- cmdscale(distance, eig = TRUE, k = 2)

  positive_eigenvalues <- pcoa$eig[pcoa$eig > 0]

  variance_percent <- pcoa$eig / sum(positive_eigenvalues) * 100

  coordinates <- as.data.frame(pcoa$points)

  colnames(coordinates) <- c("Axis1", "Axis2")

  variance_table <- tibble(
    axis = paste0("PCo", seq_along(pcoa$eig)),
    eigenvalue = pcoa$eig,
    variance_percent_positive_total = variance_percent,
    positive_eigenvalue = pcoa$eig > 0
  )

  list(
    data = bind_cols(df, coordinates),
    distance = distance,
    variance_table = variance_table
  )
}

run_permanova <- function(distance, metadata, permutations = 9999) {
  set.seed(123)

  result <- vegan::adonis2(
    distance ~ condition + genotype + stage,
    data = metadata,
    permutations = permutations,
    by = "margin"
  )

  as.data.frame(result) |>
    rownames_to_column("term")
}

make_permanova_label <- function(table, n) {
  get_value <- function(term, column) {
    row <- table |>
      filter(.data$term == .env$term)

    if (!nrow(row)) {
      return(NA_real_)
    }
    row[[column]][1]
  }

  paste0(
    "G: R² = ",
    sprintf("%.3f", get_value("genotype", "R2")),
    ", p ",
    format_p(get_value("genotype", "Pr(>F)")),
    "\n",
    "C: R² = ",
    sprintf("%.3f", get_value("condition", "R2")),
    ", p ",
    format_p(get_value("condition", "Pr(>F)")),
    "\n",
    "S: R² = ",
    sprintf("%.3f", get_value("stage", "R2")),
    ", p ",
    format_p(get_value("stage", "Pr(>F)"))
  )
}

make_pcoa_plot <- function(data, x_label, y_label, permanova_label) {
  ggplot(data, aes(Axis1, Axis2)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.2 ) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.2 ) +
    
    geom_point(data = filter(data, condition == "Hydroponics"),
               aes(fill = genotype, shape = stage), 
               colour = "transparent",size = 2, alpha = 0.85, stroke = 0 ) +
    scale_fill_manual(
      values = planted_cols,
      limits = planted_genotypes,
      breaks = planted_genotypes,
      labels = c("Roelfs parent", "Roelfs BNI", "Persia 44"),
      drop = FALSE,
      name = "Genotype\n(Hydroponics)",
      guide = guide_legend(order = 1, 
                           override.aes = list( shape = 21, colour = NA, 
                                                stroke = 0, size = 2.2, alpha = 1 ))) +
    ggnewscale::new_scale_fill() +
    
    geom_point(data = filter(data, condition == "Soil"), 
               aes(fill = genotype, shape = stage), 
               colour = "black", size = 1.8, alpha = 0.85, stroke = 0.25 ) +
    scale_fill_manual(
      values = planted_cols,
      limits = planted_genotypes,
      breaks = planted_genotypes,
      labels = c("Roelfs parent", "Roelfs BNI", "Persia 44"),
      drop = FALSE,
      name = "Genotype\n(Soil)",
      guide = guide_legend(order = 2, 
                           override.aes = list( shape = 21, colour = "black", 
                                                stroke = 0.25, size = 2, alpha = 1 ))) +
    annotate(
      "text", x = Inf, y = Inf, label = permanova_label, hjust = 1.05,
      vjust = 1.1, size = 1.93, colour = "black", lineheight = 1.05 ) +
    scale_shape_manual(
      values = stage_shapes, limits = stage_levels, breaks = stage_levels,
      drop = FALSE, name = "Stage" ) +
    scale_y_continuous(
      breaks = seq(-0.25, 0.35, by = 0.15),
      limits = c(-0.25, 0.35),
      labels = scales::number_format(accuracy = 0.01)
    ) +
    guides(shape = guide_legend(order = 3, 
                                override.aes = list( fill = "white", colour = "black", 
                                                     stroke = 0.25, size = 2 ) )) + 
    
    ggh4x::force_panelsizes(rows = unit(3.5, "cm"), cols = unit(3.5, "cm")) +
    labs(x = x_label, y = y_label) +
    theme_pcoa(legend_pos = "right") +
    theme( legend.spacing.y = unit(0.12, "cm"), legend.key.height = unit(0.3, "cm") )
}

# ── radar-functions ───────────────────────────────────────────────
compute_radar_area <- function(values) {
  values <- as.numeric(values)
  n <- length(values)

  if (n < 3 || anyNA(values)) {
    return(NA_real_)
  }

  0.5 *
    sin(2 * pi / n) *
    sum(values *
      c(values[-1], values[1]))
}

prepare_radar_means <- function(df, condition_value, scaled_traits) {
  data <- df |>
    filter(condition == condition_value, genotype %in% planted_genotypes) |>
    group_by(condition, genotype, stage) |>
    summarise(across(all_of(scaled_traits), mean_or_na), .groups = "drop") |>
    filter(rowSums(!is.na(across(
      all_of(scaled_traits)
    ))) > 0)

  retained_traits <- scaled_traits[colSums(!is.na(data[scaled_traits])) > 0]

  list(data = data, traits = retained_traits)
}

set_radar_linewidth <- function(plot, linewidth = 0.25) {
  for (index in seq_along(plot$layers)) {
    if ("GeomPath" %in% class(plot$layers[[index]]$geom) ||
      "GeomPolygon" %in% class(plot$layers[[index]]$geom)) {
      plot$layers[[index]]$aes_params$linewidth <- linewidth
    }
  }

  plot
}

make_radar_panel <- function(radar_data, axis_labels, plot_title) {
  radar_data$group <- factor(radar_data$group, levels = planted_genotypes)

  present_groups <- levels(droplevels(radar_data$group))

  present_colours <- planted_cols[present_groups]

  fullscore <- rep(1, length(axis_labels))

  plot <- ggradar2(
    plot.data = radar_data,
    axis.labels = axis_labels,
    grid.min = 0,
    grid.max = 1,
    fullscore = fullscore,
    grid.line.width = 0.1,
    grid.line.trend = "classic",
    gridline.min.linetype = "dashed",
    gridline.mid.linetype = "dashed",
    gridline.max.linetype = "solid",
    gridline.min.colour = "grey70",
    gridline.mid.colour = "grey70",
    gridline.max.colour = "grey40",
    gridline.label = c(0, 0.25, 0.5, 0.75, 1),
    gridline.label.type = "numeric",
    grid.label.size = 3,
    gridline.label.offset = -0.05,
    grid.labels.color = "grey20",
    axis.label.size = 3,
    axis.label.offset = 1.15,
    axis.line.colour = "grey70",
    group.line.width = 0.1,
    group.point.size = 0.4,
    group.colours = present_colours,
    polygonfill = TRUE,
    polygonfill.transparency = 0.1,
    group.fill.colours = scales::alpha(present_colours, 0.1),
    background.circle.colour = "white",
    background.circle.transparency = 0,
    plot.legend = FALSE,
    plot.title = plot_title,
    radarshape = "round"
  ) +
    scale_colour_manual(
      values = planted_cols,
      breaks = planted_genotypes,
      name = "Genotype"
    ) +
    scale_fill_manual(
      values = scales::alpha(planted_cols, 0.15),
      breaks = planted_genotypes,
      name = "Genotype"
    ) +
    theme(
      plot.title = element_text(size = 6.5, face = "plain", hjust = 0.25),
      plot.title.position = "plot",
      legend.position = "bottom",
      legend.text = element_text(size = 5.5),
      legend.title = element_text(size = 6),
      legend.key.size = unit(0.25, "cm"),
      legend.spacing.y = unit(1, "cm"),
      legend.margin = margin(0, 0, 0, 0)
    )

  set_radar_linewidth(plot, linewidth = 0.25)
}

# ── composite-index-functions ───────────────────────────────────────────────
maximum_radar_area <- function(n) {
  0.5 * n * sin(2 * pi / n)
}

prepare_composite_system <- function(df, condition_value, scaled_traits) {
  metadata <- c( "condition", "genotype", "stage", "replicate", "pot_id", "xiaoping_pot_id" ) 
  metadata <- intersect(metadata, names(df))
  data <- df |>
    filter(condition == condition_value, genotype %in% planted_genotypes) |>
    dplyr::select(all_of(metadata), all_of(scaled_traits))

  trait_matrix <- as.matrix(data[scaled_traits])

  keep_rows <- rowSums(!is.na(trait_matrix)) > 0

  data <- data[keep_rows, , drop = FALSE]

  retained_traits <- scaled_traits[colSums(!is.na(data[scaled_traits])) > 0]

  data <- data |>
    mutate(n_missing_initial = rowSums(is.na(across(
      all_of(retained_traits)
    )))) |>
    group_by(condition, genotype, stage) |>
    mutate(across(all_of(retained_traits), \(x) if_else(is.na(x), mean(x, na.rm = TRUE), x))) |>
    ungroup() |>
    mutate(
      n_missing_after_group_mean = rowSums(is.na(across(
        all_of(retained_traits)
      ))),
      n_imputed_group_mean =
        n_missing_initial -
          n_missing_after_group_mean,
      n_imputed_zero =
        n_missing_after_group_mean,
      across(all_of(retained_traits), \(x) replace_na(x, 0))
    )

  reference_area <- maximum_radar_area(length(retained_traits))

  data <- data |>
    rowwise() |>
    mutate(
      radar_area = compute_radar_area(c_across(all_of(retained_traits))),
      radar_area_norm = radar_area / reference_area,
      composite_BNI_index = radar_area_norm,
      n_indicators = length(retained_traits),
      reference_area = reference_area
    ) |>
    ungroup() |>
    mutate(
      condition = factor(condition, levels = condition_levels),
      genotype = factor(genotype, levels = planted_genotypes),
      stage = factor(stage, levels = stage_levels)
    )

  list(data = data, traits = retained_traits)
}

# ── composite-plot-functions ───────────────────────────────────────────────
make_composite_bar_plot <- function(summary_data,
                                    replicate_data,
                                    annotation_label) {
  first_row <- summary_data[1, ]

  annotation <- tibble(
    condition = factor(as.character(first_row$condition), levels = condition_levels),
    stage = factor(as.character(first_row$stage), levels = stage_levels),
    genotype = factor(as.character(first_row$genotype), levels = planted_genotypes),
    x = -Inf, y = Inf, label = annotation_label )

  ggplot( summary_data, aes(genotype, mean, fill = genotype, colour = genotype) ) +
    geom_col(width = 0.65, fill = NA, linewidth = 0.35 ) +
    geom_col(width = 0.65, colour = NA, aes(fill = genotype)) +
    geom_point(data = replicate_data, aes(genotype, composite_BNI_index), 
               inherit.aes = FALSE,
               position = position_jitter(width = 0.14, height = 0, seed = 42 ),
               shape = 21, size = 1, fill = "white", colour = "grey40", stroke = 0.25, 
               alpha = 0.5, show.legend = FALSE ) +
    geom_errorbar(aes(ymin = mean - se, ymax = mean + se),
                  width = 0.12, linewidth = 0.2, colour = "black") +
    geom_text(aes(y = mean + se + 0.05, label = cld),
              vjust = 0, size = 1.93, colour = "black" ) +
    geom_text(data = annotation, aes(x, y, label = label),
              inherit.aes = FALSE, hjust = -0.02, vjust = 1, size = 1.7,
              colour = "black", lineheight = 1.05 ) +
    scale_colour_manual(
      values = planted_cols,
      limits = planted_genotypes,
      breaks = planted_genotypes,
      drop = FALSE, guide = "none" ) +
    scale_fill_manual(
      values = scales::alpha(planted_cols, 0.8),
      limits = planted_genotypes,
      breaks = planted_genotypes,
      drop = FALSE, name = "Genotype" ) +
    ggh4x::facet_grid2( condition ~ stage, scales = "fixed", axes = "all", remove_labels = "y" ) +
    ggh4x::force_panelsizes(rows = unit(2.5, "cm"), cols = unit(2.5, "cm")) +
    scale_y_continuous( limits = c(0, 1), breaks = seq(0, 1, by = 0.25), 
                        expand = expansion(mult = c(0, 0.05)) ) +
    labs(x = NULL, y = "Composite BNI index") +
    theme_bni( base_size = 7, x_angle = 25, legend_pos = "right" )
}

# make_composite_line_plot <- function(summary_data, condition_value) {
#   data <- summary_data |>
#     filter(as.character(condition) == condition_value)
# 
#   ggplot(data, aes(stage, mean, group = genotype, colour = genotype)) +
#     geom_line(linewidth = 0.25) +
#     geom_point(size = 1.2) +
#     geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.08, linewidth = 0.25) +
#     scale_colour_manual(
#       values = planted_cols,
#       limits = planted_genotypes,
#       breaks = planted_genotypes,
#       drop = FALSE,
#       name = "Genotype"
#     ) +
#     ggh4x::force_panelsizes(rows = unit(3.5, "cm"), cols = unit(3.5, "cm")) +
#     scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.25),
#                        expand = expansion(mult = c(0, 0.03))) +
#     labs(x = NULL, y = "Composite BNI index", title = condition_value) +
#     theme_bni( base_size = 7, x_angle = 25, legend_pos = "right" ) +
#     theme(plot.title = element_text(size = 7, face = "plain"))
# }

make_composite_line_plot <- function(summary_data,
                                     condition_value,
                                     stage_cld_data = NULL,
                                     condition_joint_tests = NULL) {
  data <- summary_data |>
    filter(as.character(condition) == condition_value)
  
  # Fixed vertical order requested for stage-within-genotype CLDs:
  # Roelfs BNI (top), Persia 44, Roelfs parent (bottom).
  cld_order <- c("Roelfs_BNI", "Persia_44", "Roelfs_parent")
  
  cld_annotation <- tibble()
  
  if (!is.null(stage_cld_data) && nrow(stage_cld_data)) {
    stage_top <- data |>
      group_by(stage) |>
      summarise(y_base = max(mean + replace_na(se, 0), na.rm = TRUE),
                .groups = "drop")
    
    cld_annotation <- stage_cld_data |>
      filter(as.character(condition) == condition_value) |>
      mutate(
        genotype = factor(as.character(genotype), levels = cld_order),
        stage = factor(as.character(stage), levels = stage_levels)
      ) |>
      left_join(stage_top, by = "stage") |>
      mutate(
        cld_rank = match(as.character(genotype), cld_order),
        y_label = y_base + 0.025 +
          (length(cld_order) - cld_rank) * 0.055
      ) |>
      group_by(stage) |>
      mutate(y_shift = max(0, max(y_label, na.rm = TRUE) - 0.965),
             y_label = y_label - y_shift) |>
      ungroup()
  }
  
  joint_annotation <- tibble()
  
  if (!is.null(condition_joint_tests) &&
      nrow(condition_joint_tests)) {
    joint_text <- condition_joint_p_label(condition_joint_tests, condition_value = condition_value)
    
    if (nzchar(joint_text)) {
      joint_annotation <- tibble(x = -Inf,
                                 y = Inf,
                                 label = joint_text)
    }
  }
  
  plot <- ggplot(data, aes(stage, mean, group = genotype, colour = genotype)) +
    geom_line(linewidth = 0.25) +
    geom_point(size = 1.2) +
    geom_errorbar(aes(ymin = mean - se, ymax = mean + se),
                  width = 0.08, linewidth = 0.25)
  
  if (nrow(cld_annotation)) {
    plot <- plot +
      geom_text(
        data = cld_annotation,
        aes(stage, y_label, label = cld, colour = genotype),
        inherit.aes = FALSE, size = 1.93, vjust = 0, show.legend = FALSE
      )
  }
  
  if (nrow(joint_annotation)) {
    plot <- plot +
      geom_text(
        data = joint_annotation,aes(x, y, label = label), inherit.aes = FALSE,
        hjust = -0.02, vjust = 1.05, size = 1.55, colour = "black", lineheight = 1.0
      )
  }
  
  plot +
    scale_colour_manual(
      values = planted_cols,
      limits = planted_genotypes,
      breaks = planted_genotypes,
      drop = FALSE, name = "Genotype"
    ) +
    ggh4x::force_panelsizes(rows = unit(3.5, "cm"), cols = unit(3.5, "cm")) +
    scale_y_continuous(
      limits = c(0, 1), breaks = seq(0, 1, by = 0.25),
      expand = expansion(mult = c(0, 0.03))
    ) +
    labs(x = NULL, y = "Composite BNI index", title = condition_value) +
    theme_bni(base_size = 7,  x_angle = 25, legend_pos = "right") +
    theme(plot.title = element_text(size = 7, face = "plain"))
}

# ── figs2-plot-functions ───────────────────────────────────────────────
make_indicator_panel <- function(summary_data,
                                 trait,
                                 condition_value,
                                 show_y_axis = FALSE,
                                 show_condition_tag = FALSE,
                                 condition_tag = condition_value,
                                 y_limits = NULL) {
  data <- summary_data |>
    filter(as.character(condition) ==
      condition_value) |>
    transmute(stage, genotype, mean_value = mean, se_value = se, cld )
  observed_upper <- data$mean_value +
    replace_na(data$se_value, 0)

  effective_limits <- y_limits

  if (is.null(effective_limits)) {
    effective_limits <- c(NA_real_, NA_real_)
  }

  observed_range <- range(c(
    data$mean_value -
      replace_na(data$se_value, 0),
    observed_upper
  ), na.rm = TRUE)

  effective_range <- effective_limits

  if (!is.finite(effective_range[1])) {
    effective_range[1] <- observed_range[1]
  }

  if (!is.finite(effective_range[2])) {
    effective_range[2] <- observed_range[2]
  }

  y_range <- diff(effective_range)

  if (!is.finite(y_range) || y_range <= 0) {
    y_range <- 1
  }

  y_offset <- y_range * 0.03
  letter_gap <- y_range * 0.08

  stage_top <- data |>
    group_by(stage) |>
    summarise(
      y_base = max(mean_value +
        replace_na(se_value, 0), na.rm = TRUE),
      .groups = "drop"
    )

  cld_annotation <- data |>
    dplyr::select(stage, genotype, cld, mean_value) |>
    left_join(stage_top, by = "stage") |>
    group_by(stage) |>
    arrange(desc(mean_value), .by_group = TRUE) |>
    mutate(
      n_genotypes = n(),
      rank_descending = row_number(),
      y_label =
        y_base +
          y_offset +
          (n_genotypes -
            rank_descending) *
            letter_gap
    ) |>
    ungroup()

  ggplot(data, aes(stage, mean_value, colour = genotype, group = genotype)) +
    geom_line(linewidth = 0.25) +
    geom_point(size = 0.9) +
    geom_errorbar(
      aes(ymin = mean_value - se_value, ymax = mean_value + se_value),
      width = 0.15, linewidth = 0.2 ) +
    geom_text(
      data = cld_annotation,
      aes(stage, y_label, label = cld, colour = genotype),
      inherit.aes = FALSE, size = 1.93, vjust = 0, show.legend = FALSE ) +
    scale_colour_manual(
      values = planted_cols,
      limits = planted_genotypes,
      breaks = planted_genotypes,
      drop = FALSE, name = "Genotype" ) +
    scale_y_continuous(limits = y_limits, breaks = scales::breaks_width(20),
                       expand = expansion(mult = c(0.02, 0.15))
    ) +
    labs(
      x = NULL,
      y = if (show_y_axis) {
        "Inhibition efficiency (%)"
      } else {
        NULL
      },
      title = unname(short_labels[trait]),
      tag = if (show_condition_tag) {
        condition_tag
      } else {
        NULL
      }
    ) +
    ggh4x::force_panelsizes(rows = unit(2.35, "cm"), cols = unit(2.35, "cm")) +
    theme_bni( base_size = 7, x_angle = 25, legend_pos = "right" ) + 
    theme(axis.ticks.y = element_line(linewidth = 0.2),
      plot.title = element_text(size = 7, face = "plain"),
      plot.tag = element_text( size = 6.5, hjust = 0, vjust = 0.5 ),
      plot.tag.position = "right"
    )
}

# ── figs4-functions ───────────────────────────────────────────────
maximum_ngon_area <- function(n) {
  0.5 * n * sin(2 * pi / n)
}

normalised_area <- function(values) {
  values <- as.numeric(values)
  n <- length(values)

  if (n < 3 || anyNA(values)) {
    return(NA_real_)
  }

  compute_radar_area(values) /
    maximum_ngon_area(n)
}

permutation_mean_index <- function(values) {
  values <- as.numeric(values)
  n <- length(values)

  if (n < 3 || anyNA(values)) {
    return(NA_real_)
  }

  (sum(values)^2 -
    sum(values^2)) /
    (n *
      (n - 1))
}

all_permutations <- function(x) {
  if (length(x) <= 1) {
    return(matrix(x, 1))
  }

  do.call(rbind, lapply(seq_along(x), \(index) {
    cbind(x[index], all_permutations(x[-index]))
  }))
}

unique_axis_orders <- function(n) {
  if (n < 3) {
    return(matrix(seq_len(n), 1))
  }

  remaining <- all_permutations(2:n)

  cbind(1L, remaining[remaining[, 1] <
    remaining[, ncol(remaining)], , drop = FALSE])
}

complete_radar_panels <- function(data, traits) {
  data |>
    filter(genotype %in% planted_genotypes) |>
    group_by(stage) |>
    filter(
      n_distinct(genotype) ==
        length(planted_genotypes),
      if_all(all_of(traits), ~ all(!is.na(.x)))
    ) |>
    ungroup()
}

scan_axis_orders <- function(mean_data, traits, condition_value) {
  complete_data <- complete_radar_panels(mean_data, traits)

  axis_orders <- unique_axis_orders(length(traits))

  map_dfr(stage_levels, \(stage_value) {
    stage_data <- complete_data |>
      filter(stage == stage_value) |>
      mutate(genotype = factor(genotype, levels = planted_genotypes)) |>
      arrange(genotype)

    if (nrow(stage_data) !=
      length(planted_genotypes)) {
      return(tibble())
    }

    matrix <- as.matrix(stage_data[, traits, drop = FALSE])

    map_dfr(seq_len(nrow(axis_orders)), \(order_id) {
      order <- axis_orders[order_id, ]

      tibble(
        condition = condition_value,
        stage = stage_value,
        order_id = order_id,
        genotype = stage_data$genotype,
        normalised_area = apply(matrix[, order, drop = FALSE], 1, normalised_area)
      )
    })
  })
}

# ── figs5-functions ───────────────────────────────────────────────
arithmetic_mean_index <- function(values) {
  values <- as.numeric(values)

  if (anyNA(values)) {
    return(NA_real_)
  }

  mean(values)
}

biological_dimensions <- list(
  AOA = "inhib_aoa_rhizo_scaled_01",
  AOB = "inhib_aob_rhizo_scaled_01",
  Nv = "fast_nviennensis_scaled_01",
  Nf = "fast_nfranklandianus_scaled_01",
  Nm = "fast_nmultifomis_scaled_01",
  Neuropaea = c(
    "fast_lux_neuropaea_scaled_01",
    "biolumi_neuropaea_scaled_01"
  )
)

collapse_biological_dimensions <- function(values, traits) {
  values <- as.numeric(values)
  names(values) <- traits

  dimensions <- lapply(biological_dimensions, intersect, traits)

  dimensions <- dimensions[vapply(dimensions, length, integer(1)) > 0]

  vapply(dimensions, \(columns) {
    dimension_values <- values[columns]

    if (anyNA(dimension_values)) {
      return(NA_real_)
    }

    mean(dimension_values)
  }, numeric(1))
}

biological_dimension_index <- function(values, traits) {
  dimensions <- collapse_biological_dimensions(values, traits)

  if (length(dimensions) < 3 ||
    anyNA(dimensions)) {
    return(NA_real_)
  }

  mean(dimensions)
}

calculate_method_scores <- function(df, condition_value, traits) {
  df |>
    filter(condition == condition_value, genotype %in% planted_genotypes) |>
    dplyr::select(condition, genotype, stage, replicate, pot_id, all_of(traits)) |>
    filter(if_all(all_of(traits), ~ !is.na(.x))) |>
    rowwise() |>
    mutate(
      fixed_order_area = normalised_area(c_across(all_of(traits))),
      permutation_mean_area = permutation_mean_index(c_across(all_of(traits))),
      arithmetic_mean = arithmetic_mean_index(c_across(all_of(traits))),
      biological_dimension = biological_dimension_index(c_across(all_of(traits)), traits)
    ) |>
    ungroup()
}

z_within_group <- function(x) {
  standard_deviation <- sd(x, na.rm = TRUE)

  if (is.na(standard_deviation) ||
    standard_deviation == 0) {
    return(rep(0, length(x)))
  }

  (x -
    mean(x, na.rm = TRUE)) /
    standard_deviation
}

method_labels <- c(
  fixed_order_area = "Fixed-order radar area",
  permutation_mean_area = "Permutation-mean radar index",
  arithmetic_mean = "Arithmetic mean",
  biological_dimension = "Biological-dimension index"
)

# ── source-data-helpers ───────────────────────────────────────────────
summary_with_replicates <- function(replicate_data,
                                    summary_data,
                                    response,
                                    condition_value = NULL) {
  raw <- replicate_data

  if (!is.null(condition_value)) {
    raw <- raw |>
      filter(as.character(condition) ==
        condition_value)
  }

  raw <- raw |>
    dplyr::select(condition, genotype, stage, replicate, pot_id, value = all_of(response) )
  summary <- summary_data

  if (!is.null(condition_value)) {
    summary <- summary |>
      filter(as.character(condition) ==
        condition_value)
  }

  summary <- summary |> transmute( condition, genotype, stage, group_n = n, group_mean = mean, group_se = se, CLD = cld )
  raw |> left_join(summary, by = c("condition", "genotype", "stage")) }
