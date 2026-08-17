# Main-workflow helpers retained from 03_RF_raw.Rmd.

to_num <- function(x) suppressWarnings(as.numeric(x))

pooled_rsq <- function(obs, pred) {
  keep <- is.finite(obs) & is.finite(pred)
  obs  <- obs[keep]
  pred <- pred[keep]
  if (length(obs) < 2 || stats::var(obs, na.rm = TRUE) <= 0) return(NA_real_)
  1 - sum((obs - pred)^2, na.rm = TRUE) / sum((obs - mean(obs, na.rm = TRUE))^2, na.rm = TRUE)
}

pooled_rho <- function(obs, pred) {
  keep <- is.finite(obs) & is.finite(pred)
  obs  <- obs[keep]
  pred <- pred[keep]
  if (length(obs) < 2) return(NA_real_)
  suppressWarnings(stats::cor(pred, obs, method = "spearman", use = "complete.obs"))
}

prepare_model_df <- function(df_in, response_col = "BNI_index", comp_cols) {
  df_x <- df_in |>
    dplyr::select(dplyr::all_of(c(response_col, comp_cols))) |>
    dplyr::mutate(
      dplyr::across(dplyr::all_of(c(response_col, comp_cols)), to_num)
    ) |>
    dplyr::filter(!if_all(dplyr::all_of(comp_cols), is.na))

  if (nrow(df_x) < MIN_N_SAMPLES) {
    return(list(df=NULL, compounds=character(0), drop_reason="too_few_rows_after_removing_all_NA_compound_rows"))
  }

  # Minimal structural cleanup only within the current group:
  # remove compound columns that are all NA or constant in this subset.
  keep_comp <- comp_cols[colSums(!is.na(df_x[, comp_cols, drop = FALSE])) > 0]

  if (length(keep_comp) == 0) {
    return(list(df=NULL, compounds=character(0), drop_reason="no_nonmissing_compounds_in_group"))
  }

  keep_comp <- keep_comp[vapply(df_x[, keep_comp, drop=FALSE],
    function(z) length(unique(z[!is.na(z)])) > 1, logical(1))]

  if (length(keep_comp) < 2) {
    return(list(df=NULL, compounds=keep_comp, drop_reason="too_few_nonconstant_compounds_in_group"))
  }

  if (stats::var(df_x[[response_col]], na.rm = TRUE) <= 0) {
    return(list(df=NULL, compounds=keep_comp, drop_reason="response_constant_in_group"))
  }

  df_x <- df_x |> dplyr::select(dplyr::all_of(c(response_col, keep_comp)))

  list(df=df_x, compounds=keep_comp, drop_reason=NA_character_)
}

rf_cv_metrics <- function(df_train, response_col, seed, n_trees,
                          mtry_frac, min_node_size, n_folds, n_repeats) {
  set.seed(seed)

  df_cv <- df_train |>
    dplyr::mutate(.row_id = dplyr::row_number())

  n    <- nrow(df_cv)
  p    <- ncol(df_cv) - 2
  mtry <- max(1L, floor(p * mtry_frac))
  # Dynamic min_node_size: at least 40% of n to prevent overfitting in small groups
  min_node_size <- max(min_node_size, round(n * 0.4))
  y_sd_all <- stats::sd(df_cv[[response_col]], na.rm = TRUE)

  oof_predictions <- purrr::map_dfr(seq_len(n_repeats), function(rep_id) {
    cv_obj <- rsample::vfold_cv(df_cv, v = min(n_folds, n))

    purrr::imap_dfr(cv_obj$splits, function(sp, fold_id) {
      tr <- rsample::analysis(sp)
      te <- rsample::assessment(sp)

      x_tr <- dplyr::select(tr, -dplyr::all_of(c(response_col, ".row_id")))
      y_tr <- tr[[response_col]]
      x_te <- dplyr::select(te, -dplyr::all_of(c(response_col, ".row_id")))
      y_te <- te[[response_col]]

      fit <- ranger::ranger(x=x_tr, y=y_tr, num.trees=n_trees,
        mtry=min(mtry,ncol(x_tr)), min.node.size=min_node_size,
        importance="none", seed=seed+rep_id, na.action="na.learn")

      pred <- predict(fit, data = x_te)$predictions

      tibble::tibble(repeat_id=rep_id, fold_id=as.integer(fold_id),
                     row_id=te$.row_id, obs=y_te, pred=pred)
    })
  })

  repeat_metrics <- oof_predictions |>
    dplyr::group_by(repeat_id) |>
    dplyr::summarise(
      rmse=sqrt(mean((pred-obs)^2,na.rm=TRUE)), mae=mean(abs(pred-obs),na.rm=TRUE),
      rsq=pooled_rsq(obs,pred), rho=pooled_rho(obs,pred),
      nrmse=if(is.finite(y_sd_all)&&y_sd_all>0) sqrt(mean((pred-obs)^2,na.rm=TRUE))/y_sd_all else NA_real_,
      n_predictions=dplyr::n(), .groups="drop")

  summary_tbl <- repeat_metrics |>
    dplyr::summarise(
      rmse_mean=mean(rmse,na.rm=TRUE), rmse_sd=sd(rmse,na.rm=TRUE),
      mae_mean=mean(mae,na.rm=TRUE),   mae_sd=sd(mae,na.rm=TRUE),
      rsq_mean=mean(rsq,na.rm=TRUE),   rsq_sd=sd(rsq,na.rm=TRUE),
      rho_mean=mean(rho,na.rm=TRUE),   rho_sd=sd(rho,na.rm=TRUE),
      nrmse_mean=mean(nrmse,na.rm=TRUE), nrmse_sd=sd(nrmse,na.rm=TRUE),
      n_repeats=dplyr::n(), n_oof_predictions=nrow(oof_predictions))

  list(metrics=repeat_metrics, oof_predictions=oof_predictions, summary=summary_tbl, mtry=mtry)
}

rf_fit_importance <- function(df_train, response_col, seed, n_trees,
                              mtry, min_node_size) {
  set.seed(seed)
  x <- dplyr::select(df_train, -all_of(response_col))
  y <- df_train[[response_col]]
  # Dynamic min_node_size consistent with rf_cv_metrics
  min_node_size <- max(min_node_size, round(length(y) * 0.4))

  fit <- ranger::ranger(x=x, y=y, num.trees=n_trees, mtry=min(mtry,ncol(x)),
    min.node.size=min_node_size, importance="permutation", seed=seed, na.action="na.learn")

  imp      <- ranger::importance(fit)
  oob_pred <- fit$predictions

  list(
    importance = tibble::tibble(feature=names(imp), importance_perm=as.numeric(imp)) |>
      dplyr::arrange(dplyr::desc(importance_perm)),
    oob = tibble::tibble(oob_rmse=sqrt(mean((oob_pred-y)^2,na.rm=TRUE)),
                         oob_mae=mean(abs(oob_pred-y),na.rm=TRUE),
                         oob_rsq=pooled_rsq(y,oob_pred), oob_rho=pooled_rho(y,oob_pred))
  )
}

# Rank compounds within one condition by sum of importance across all stages.
# Missing stage × compound combinations are zero-filled before summing.
build_feature_order <- function(imp_df, condition_name) {
  imp_df |>
    dplyr::filter(as.character(condition) == condition_name) |>
    dplyr::mutate(imp_plot=if(TRUNCATE_NEG) pmax(importance_perm,0) else importance_perm,
                  stage=factor(stage,levels=stage_levels_use), feature=as.character(feature)) |>
    dplyr::group_by(stage, feature) |>
    dplyr::summarise(score = mean(imp_plot, na.rm = TRUE), .groups = "drop") |>
    tidyr::complete(stage, feature, fill = list(score = 0)) |>
    dplyr::group_by(feature) |>
    dplyr::summarise(score_sum = sum(score, na.rm = TRUE), .groups = "drop") |>
    dplyr::arrange(dplyr::desc(score_sum), feature) |>
    dplyr::pull(feature)
}

safe_metric_label <- function(rmse, mae, rho, oob_rsq)
  paste0("RMSE=",sprintf("%.2f",rmse),"\nMAE=",sprintf("%.2f",mae),
         "\nrho=",sprintf("%.2f",rho),"\nOOB R^2=",sprintf("%.2f",oob_rsq))
