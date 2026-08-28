# ============================================================
# rf_robustness_helpers.R — Alternative validation only
# ============================================================

rf_cv_3fold <- function(data, response, predictors, seed = 900, repeats = 30, trees = 2000, mtry_frac = 0.2, min_node = 5) {
  model_data <- data |>
    dplyr::select(dplyr::all_of(c(response, predictors))) |>
    dplyr::mutate(dplyr::across(dplyr::everything(), to_num)) |>
    dplyr::filter(!if_all(dplyr::all_of(predictors), is.na))

  predictors <- predictors[vapply(model_data[predictors], function(x) length(unique(x[!is.na(x)])) > 1, logical(1))]
  model_data <- dplyr::select(model_data, dplyr::all_of(c(response, predictors))) |>
    dplyr::mutate(.row_id = dplyr::row_number())
  if (nrow(model_data) < 6 || length(predictors) < 2 || stats::var(model_data[[response]], na.rm = TRUE) <= 0) return(NULL)

  mtry <- max(1L, floor(length(predictors) * mtry_frac))
  y_sd <- stats::sd(model_data[[response]], na.rm = TRUE)
  set.seed(seed)
  folds <- rsample::vfold_cv(model_data, v = min(3, nrow(model_data)), repeats = repeats)

  predictions <- purrr::imap_dfr(folds$splits, function(split, split_id) {
    train <- rsample::analysis(split)
    test <- rsample::assessment(split)
    fit <- ranger::ranger(
      x = dplyr::select(train, dplyr::all_of(predictors)),
      y = train[[response]],
      num.trees = trees,
      mtry = min(mtry, length(predictors)),
      min.node.size = min_node,
      importance = "none",
      seed = seed + split_id,
      na.action = "na.learn"
    )
    tibble::tibble(split_id = split_id, row_id = test$.row_id, obs = test[[response]], pred = predict(fit, data = dplyr::select(test, dplyr::all_of(predictors)))$predictions)
  })

  pooled <- predictions |>
    dplyr::group_by(row_id) |>
    dplyr::summarise(obs = dplyr::first(obs), pred = mean(pred, na.rm = TRUE), .groups = "drop")

  metrics <- tibble::tibble(
    cv_scheme = paste0(repeats, "x repeated 3-fold; pooled predictions"),
    n = nrow(model_data),
    p = length(predictors),
    mtry = mtry,
    min_node = min_node,
    rmse = sqrt(mean((pooled$pred - pooled$obs)^2, na.rm = TRUE)),
    mae = mean(abs(pooled$pred - pooled$obs), na.rm = TRUE),
    rsq = pooled_rsq(pooled$obs, pooled$pred),
    rho = pooled_rho(pooled$obs, pooled$pred),
    nrmse = if (is.finite(y_sd) && y_sd > 0) sqrt(mean((pooled$pred - pooled$obs)^2, na.rm = TRUE)) / y_sd else NA_real_
  )
  list(metrics = metrics, predictions = pooled, predictors = predictors, mtry = mtry)
}

rf_importance_multiseed <- function(data, response, predictors, seeds = 901:930, trees = 2000, mtry_frac = 0.2, min_node = 5) {
  model_data <- data |>
    dplyr::select(dplyr::all_of(c(response, predictors))) |>
    dplyr::mutate(dplyr::across(dplyr::everything(), to_num)) |>
    dplyr::filter(!if_all(dplyr::all_of(predictors), is.na))
  predictors <- predictors[vapply(model_data[predictors], function(x) length(unique(x[!is.na(x)])) > 1, logical(1))]
  if (nrow(model_data) < 6 || length(predictors) < 2) return(NULL)
  mtry <- max(1L, floor(length(predictors) * mtry_frac))

  importance <- purrr::map_dfr(seeds, function(seed) {
    fit <- ranger::ranger(
      x = dplyr::select(model_data, dplyr::all_of(predictors)),
      y = model_data[[response]],
      num.trees = trees,
      mtry = min(mtry, length(predictors)),
      min.node.size = min_node,
      importance = "permutation",
      seed = seed,
      na.action = "na.learn"
    )
    tibble::tibble(seed = seed, feature = names(ranger::importance(fit)), importance = as.numeric(ranger::importance(fit)))
  })

  summary <- importance |>
    dplyr::group_by(feature) |>
    dplyr::summarise(importance_mean = mean(importance), importance_sd = stats::sd(importance), positive_fraction = mean(importance > 0), .groups = "drop") |>
    dplyr::arrange(dplyr::desc(importance_mean)) |>
    dplyr::mutate(robust_rank = dplyr::row_number())
  list(raw = importance, summary = summary)
}
