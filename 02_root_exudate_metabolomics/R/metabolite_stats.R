# ============================================================
# metabolite_stats.R — Gaussian GLS workflow for metabolite content
# ============================================================

clean_letters <- function(x) {
  chars <- strsplit(gsub("\\s+", "", x), "")[[1]]
  paste(sort(unique(chars)), collapse = "")
}

relabel_cld_group <- function(data, letters = "abcdefghijklmnopqrstuvwxyz") {
  data$cld_raw <- vapply(data$.group, clean_letters, character(1))
  used <- sort(unique(unlist(strsplit(paste(data$cld_raw, collapse = ""), ""))))

  if (!length(used)) {
    data$cld <- "a"
    return(data)
  }

  letter_max <- vapply(used, function(letter) max(data$emmean[grepl(letter, data$cld_raw)], na.rm = TRUE), numeric(1))
  old <- used[order(letter_max, decreasing = TRUE)]
  map <- setNames(strsplit(letters, "")[[1]][seq_along(old)], old)
  data$cld <- vapply(data$cld_raw, function(x) paste(sort(unique(unname(map[strsplit(x, "")[[1]]]))), collapse = ""), character(1))
  data
}

cld_from_emm <- function(emm, adjust = "tukey") {
  out <- as.data.frame(multcomp::cld(emm, Letters = base::letters, adjust = adjust))
  out |>
    dplyr::group_by(condition, stage) |>
    dplyr::group_modify(~ relabel_cld_group(.x)) |>
    dplyr::ungroup() |>
    dplyr::transmute(condition, stage, genotype, cld)
}

fit_metabolite_model <- function(data) {
  data <- data |>
    dplyr::mutate(variance_group = interaction(condition, stage, drop = TRUE)) |>
    droplevels()

  form <- value ~ condition * stage * genotype
  equal <- tryCatch(nlme::gls(form, data = data, method = "REML"), error = function(e) NULL)

  if (is.null(equal)) {
    model <- stats::lm(form, data = data)
    attr(model, "model_info") <- tibble::tibble(
      model_type = "lm",
      formula = paste(deparse(form), collapse = " "),
      variance_group = "equal",
      AIC_equal = stats::AIC(model),
      AIC_varIdent = NA_real_
    )
    attr(model, "model_data") <- data
    return(model)
  }

  unequal <- tryCatch(
    nlme::gls(form, data = data, weights = nlme::varIdent(form = ~ 1 | variance_group), method = "REML"),
    error = function(e) NULL
  )

  use_unequal <- !is.null(unequal) && stats::AIC(unequal) + 2 < stats::AIC(equal)
  model <- if (use_unequal) unequal else equal
  attr(model, "model_info") <- tibble::tibble(
    model_type = if (use_unequal) "gls_varIdent" else "gls_equal_variance",
    formula = paste(deparse(form), collapse = " "),
    variance_group = if (use_unequal) "condition_stage" else "equal",
    AIC_equal = stats::AIC(equal),
    AIC_varIdent = if (is.null(unequal)) NA_real_ else stats::AIC(unequal)
  )
  attr(model, "model_data") <- data
  model
}

run_metabolite_model <- function(data, compound, table_dir) {
  dat <- data |>
    dplyr::filter(tar == compound, !is.na(value), genotype %in% planted_genotypes) |>
    dplyr::mutate(
      condition = factor(condition, levels = condition_levels),
      stage = factor(stage, levels = stage_levels),
      genotype = factor(genotype, levels = planted_genotypes)
    ) |>
    droplevels()

  if (nrow(dat) < 6 || dplyr::n_distinct(dat$value) < 2) {
    cld <- dat |>
      dplyr::distinct(condition, stage, genotype) |>
      dplyr::mutate(cld = "a")
    return(list(cld = cld, model = NULL, diagnostics = NULL))
  }

  model <- fit_metabolite_model(dat)
  model_data <- attr(model, "model_data")
  model_info <- attr(model, "model_info") |> dplyr::mutate(compound = compound, n = nrow(model_data), .before = 1)

  joint <- as.data.frame(emmeans::joint_tests(model, data = model_data, mode = EMM_MODE, show0df = TRUE, showconf = TRUE)) |>
    dplyr::mutate(compound = compound, model_type = model_info$model_type, p_stars = p_to_stars(p.value), .before = 1)

  joint_condition <- as.data.frame(emmeans::joint_tests(model, by = "condition", data = model_data, mode = EMM_MODE, show0df = TRUE, showconf = TRUE)) |>
    dplyr::mutate(compound = compound, model_type = model_info$model_type, p_stars = p_to_stars(p.value), .before = 1)

  emm <- emmeans::emmeans(model, specs = "genotype", by = c("condition", "stage"), data = model_data, mode = EMM_MODE)
  cld <- cld_from_emm(emm)
  pairwise <- as.data.frame(pairs(emm, adjust = "tukey")) |>
    dplyr::mutate(compound = compound, p_stars = p_to_stars(p.value), .before = 1)

  residuals <- if (inherits(model, "gls")) stats::residuals(model, type = "normalized") else stats::residuals(model)
  residual_data <- tibble::tibble(residual = as.numeric(residuals), variance_group = model_data$variance_group)
  shapiro_p <- tryCatch(stats::shapiro.test(residual_data$residual)$p.value, error = function(e) NA_real_)
  levene_p <- tryCatch(car::leveneTest(residual ~ variance_group, data = residual_data, center = median)$`Pr(>F)`[1], error = function(e) NA_real_)
  diagnostics <- tibble::tibble(compound = compound, model_type = model_info$model_type, shapiro_p = shapiro_p, levene_p = levene_p, n = nrow(model_data))

  file_stub <- stringr::str_replace_all(compound, "[^A-Za-z0-9._-]+", "_")
  save_table(model_info, table_dir, paste0(file_stub, "_model_selection"))
  save_table(joint, table_dir, paste0(file_stub, "_joint_tests_global"))
  save_table(joint_condition, table_dir, paste0(file_stub, "_joint_tests_within_condition"))
  save_table(pairwise, table_dir, paste0(file_stub, "_pairwise_genotype_tukey"))

  list(cld = cld, model = model_info, diagnostics = diagnostics)
}
