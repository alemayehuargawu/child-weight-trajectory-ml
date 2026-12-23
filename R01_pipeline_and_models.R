# ==============================================================================
# R01_pipeline_and_models.R
# - Preprocessing, model suite, GBM-only helper, metrics, and cached main fit
# ==============================================================================

get_predictor_sets <- function(df) {
  num_vars <- intersect(
    c("Age", "lagged_weight", "growth_rate", "horizon_yr",
      "Wealth_tm1", "HHSize_tm1", "Father.Age_tm1", "Mother.Age_tm1"),
    names(df)
  )
  fac_vars <- intersect(
    c("Country", "Gender", "Residence_tm1", "Father.Edu_tm1", "Mother.Edu_tm1",
      "AccesstoSafeWater_tm1", "AccesstoSanitation_tm1", "AccesstoElectricity_tm1"),
    names(df)
  )
  list(num_vars = num_vars, fac_vars = fac_vars)
}

fit_prep <- function(tr_df, num_vars, fac_vars) {
  meds <- map_dbl(num_vars, function(v) {
    val <- median(tr_df[[v]], na.rm = TRUE)
    if (is.finite(val)) val else 0
  })
  names(meds) <- num_vars
  
  sds <- map_dbl(num_vars, function(v) {
    x_imp <- ifelse(is.na(tr_df[[v]]), meds[[v]], tr_df[[v]])
    s_val <- sd(x_imp, na.rm = TRUE)
    if (is.finite(s_val) && s_val > 1e-8) s_val else 1
  })
  names(sds) <- num_vars
  
  fac_levels <- map(fac_vars, function(v) {
    lv <- levels(factor(tr_df[[v]]))
    if (!"Other_Rare" %in% lv) lv <- c(lv, "Other_Rare")
    lv
  })
  names(fac_levels) <- fac_vars
  
  list(num_vars = num_vars, fac_vars = fac_vars, meds = meds, sds = sds, fac_levels = fac_levels)
}

apply_prep <- function(prep, df, scale_num = FALSE) {
  out <- tibble(y_target = df$y_target)
  for (v in prep$num_vars) {
    x <- suppressWarnings(as.numeric(df[[v]]))
    x[is.na(x)] <- prep$meds[[v]]
    if (scale_num) x <- (x - prep$meds[[v]]) / prep$sds[[v]]
    out[[v]] <- x
  }
  for (v in prep$fac_vars) {
    xc <- as.character(df[[v]])
    xc[is.na(xc) | !(xc %in% prep$fac_levels[[v]])] <- "Other_Rare"
    out[[v]] <- factor(xc, levels = prep$fac_levels[[v]])
  }
  out
}

fit_gbm_only <- function(tr_df, num_vars = NULL, fac_vars = NULL, seed = SEED_MAIN) {
  if (!has_gbm) return(NULL)
  set.seed(seed)
  if (is.null(num_vars) || is.null(fac_vars)) {
    ps <- get_predictor_sets(tr_df)
    num_vars <- ps$num_vars
    fac_vars <- ps$fac_vars
  }
  all_vars <- c(num_vars, fac_vars)
  form_all <- as.formula(paste("y_target ~", paste(all_vars, collapse = " + ")))
  prep_raw <- fit_prep(tr_df, num_vars, fac_vars)
  d_raw    <- apply_prep(prep_raw, tr_df, scale_num = FALSE)
  
  gbm_tuned <- gbm::gbm(
    form_all, data = d_raw, distribution = "gaussian", n.trees = 1000,
    interaction.depth = 3, shrinkage = 0.01, bag.fraction = 0.8,
    n.minobsinnode = 20, verbose = FALSE
  )
  gbm_untuned <- gbm::gbm(
    form_all, data = d_raw, distribution = "gaussian", n.trees = 500,
    interaction.depth = 6, shrinkage = 0.05, bag.fraction = 1.0,
    n.minobsinnode = 10, verbose = FALSE
  )
  list(prep_raw = prep_raw, gbm_tuned = gbm_tuned, gbm_untuned = gbm_untuned)
}

fit_suite <- function(tr_df, num_vars = NULL, fac_vars = NULL, seed = SEED_MAIN) {
  set.seed(seed)
  if (is.null(num_vars) || is.null(fac_vars)) {
    ps <- get_predictor_sets(tr_df)
    num_vars <- ps$num_vars
    fac_vars <- ps$fac_vars
  }
  
  all_vars <- c(num_vars, fac_vars)
  form_all <- as.formula(paste("y_target ~", paste(all_vars, collapse = " + ")))
  
  prep_raw <- fit_prep(tr_df, num_vars, fac_vars)
  prep_sc  <- fit_prep(tr_df, num_vars, fac_vars)
  
  d_raw <- apply_prep(prep_raw, tr_df, scale_num = FALSE)
  d_sc  <- apply_prep(prep_sc,  tr_df, scale_num = TRUE)
  
  svr_fit <- if (has_e1071) {
    d_svr <- if (nrow(d_sc) > 12000) dplyr::slice_sample(d_sc, n = 12000) else d_sc
    e1071::svm(form_all, data = d_svr, type = "eps-regression", kernel = "radial",
               cost = 100, gamma = 0.01, epsilon = 0.1)
  } else NULL
  
  rf_fit <- if (has_rf) {
    randomForest::randomForest(form_all, data = d_raw, ntree = 500,
                               mtry = max(1L, floor(sqrt(length(all_vars)))),
                               nodesize = 20, importance = TRUE, na.action = na.pass)
  } else NULL
  
  gbm_tuned <- if (has_gbm) {
    gbm::gbm(form_all, data = d_raw, distribution = "gaussian", n.trees = 1000,
             interaction.depth = 3, shrinkage = 0.01, bag.fraction = 0.8,
             n.minobsinnode = 20, verbose = FALSE)
  } else NULL
  
  gbm_untuned <- if (has_gbm) {
    gbm::gbm(form_all, data = d_raw, distribution = "gaussian", n.trees = 500,
             interaction.depth = 6, shrinkage = 0.05, bag.fraction = 1.0,
             n.minobsinnode = 10, verbose = FALSE)
  } else NULL
  
  gamm_fit <- if (has_mgcv) {
    smooth_terms <- paste0("s(", intersect(c("Age", "lagged_weight", "growth_rate"), num_vars), ", k = 6)")
    extra_lin    <- setdiff(all_vars, intersect(c("Age", "lagged_weight", "growth_rate"), num_vars))
    gamm_form    <- as.formula(paste("y_target ~", paste(c(smooth_terms, extra_lin), collapse = " + ")))
    mgcv::gam(gamm_form, data = d_sc, method = "REML")
  } else NULL
  
  list(
    prep_raw = prep_raw, prep_sc = prep_sc,
    svr_fit = svr_fit, rf_fit = rf_fit,
    gbm_tuned = gbm_tuned, gbm_untuned = gbm_untuned, gamm_fit = gamm_fit
  )
}

predict_suite <- function(models_obj, new_df) {
  n_row <- nrow(new_df)
  d_raw <- apply_prep(models_obj$prep_raw, new_df, scale_num = FALSE)
  d_sc  <- apply_prep(models_obj$prep_sc,  new_df, scale_num = TRUE)
  
  safe_pred <- function(expr) as.numeric(tryCatch(expr, error = function(e) rep(NA_real_, n_row)))
  
  tibble(
    Persistence = safe_pred(new_df$lagged_weight),
    GAMM_Spline = if (!is.null(models_obj$gamm_fit)) safe_pred(predict(models_obj$gamm_fit, newdata = d_sc, na.action = na.pass)) else rep(NA_real_, n_row),
    GBM_Untuned = if (!is.null(models_obj$gbm_untuned)) safe_pred(predict(models_obj$gbm_untuned, newdata = d_raw, n.trees = 500)) else rep(NA_real_, n_row),
    RF          = if (!is.null(models_obj$rf_fit)) safe_pred(predict(models_obj$rf_fit, newdata = d_raw, na.action = na.pass)) else rep(NA_real_, n_row),
    GBM_Tuned   = if (!is.null(models_obj$gbm_tuned)) safe_pred(predict(models_obj$gbm_tuned, newdata = d_raw, n.trees = 1000)) else rep(NA_real_, n_row),
    SVR         = if (!is.null(models_obj$svr_fit)) safe_pred(predict(models_obj$svr_fit, newdata = d_sc, na.action = na.pass)) else rep(NA_real_, n_row)
  )
}

calc_metrics <- function(y, yhat) {
  ok <- is.finite(y) & is.finite(yhat)
  if (sum(ok) < 2L) return(c(N = sum(ok), RMSE = NA_real_, MAE = NA_real_, Bias = NA_real_, MAPE = NA_real_, R2 = NA_real_))
  yo <- y[ok]; yp <- yhat[ok]; err <- yo - yp
  rmse <- sqrt(mean(err^2))
  mae  <- mean(abs(err))
  bias <- mean(yp - yo)
  nz   <- abs(yo) > 1e-8
  mape <- if (any(nz)) mean(abs(err[nz] / yo[nz])) * 100 else NA_real_
  sst  <- sum((yo - mean(yo))^2)
  r2   <- if (sst > 0) 1 - (sum(err^2) / sst) else NA_real_
  c(N = length(yo), RMSE = rmse, MAE = mae, Bias = bias, MAPE = mape, R2 = r2)
}

stopifnot("DATA_FILE does not exist: " = file.exists(DATA_FILE))

main_cache <- file.path(cache_dir, "main_objects.rds")
if (file.exists(main_cache)) {
  obj <- readRDS(main_cache)
  raw_data      <- obj$raw_data
  base_df       <- obj$base_df
  panel_df      <- obj$panel_df
  panel_no_anchor <- obj$panel_no_anchor
  yl_splits     <- obj$yl_splits
  ps_main       <- obj$ps_main
  suite         <- obj$suite
  test_pr       <- obj$test_pr
  active_models <- obj$active_models
  pred_active   <- obj$pred_active
  train_df      <- obj$train_df
  test_df       <- obj$test_df
} else {
  raw_data        <- readr::read_csv(DATA_FILE, show_col_types = FALSE)
  base_df         <- prepare_yl_base(raw_data)
  panel_df        <- build_leakage_free_panel(base_df, use_birth_anchor_r2 = TRUE)
  panel_no_anchor <- build_leakage_free_panel(base_df, use_birth_anchor_r2 = FALSE)
  yl_splits       <- make_subject_splits(panel_df, test_prop = 0.20, n_folds = 10, seed = SEED_MAIN)
  
  ps_main       <- get_predictor_sets(yl_splits$train)
  suite         <- fit_suite(yl_splits$train, ps_main$num_vars, ps_main$fac_vars, seed = SEED_MAIN)
  test_pr       <- predict_suite(suite, yl_splits$test)
  active_models <- names(test_pr)[colSums(is.finite(as.matrix(test_pr))) > 0]
  pred_active   <- test_pr[, active_models, drop = FALSE]
  train_df      <- yl_splits$train
  test_df       <- yl_splits$test
  
  saveRDS(list(
    raw_data = raw_data, base_df = base_df, panel_df = panel_df,
    panel_no_anchor = panel_no_anchor, yl_splits = yl_splits,
    ps_main = ps_main, suite = suite, test_pr = test_pr,
    active_models = active_models, pred_active = pred_active,
    train_df = train_df, test_df = test_df
  ), main_cache)
}