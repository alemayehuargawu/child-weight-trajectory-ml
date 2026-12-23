# ==============================================================================
# R02_tables_and_figures.R
# - Figure 1: Sample-flow diagram (600 DPI PNG)
# - Table 1 & 1B: Held-out test metrics, 1,000-rep child bootstrap CIs, paired diffs
# - Table 2: Stratified subgroup performance
# - Table 3A-3D: GBM-only CV audit, RF importance stability, R2 anchor check, LOCO
# - Figures 2-6: Trajectories, scatter, RF stability, residuals, PDP
# ==============================================================================

# 1. FIGURE 1: SAMPLE-FLOW DIAGRAM
get_n_kids <- function(df) {
  id_col <- intersect(c("ChildID", "Childid", "childid", "child_id", "id"), names(df))[1]
  if (is.na(id_col)) stop("No child ID column found in data frame.")
  dplyr::n_distinct(df[[id_col]])
}

fmt_n <- function(x) format(x, big.mark = ",", trim = TRUE)

boxes_flow <- tibble::tribble(
  ~xmin, ~xmax, ~ymin, ~ymax, ~fill_col, ~label_txt,
  0.14,  0.54,  0.83,  0.96,  "#FFFFFF",
  sprintf("Young Lives Younger Cohort (Rounds 1-5)\n%s records across %s children",
          fmt_n(nrow(raw_data)), fmt_n(get_n_kids(raw_data))),
  0.60,  0.97,  0.64,  0.96,  "#FFFFFF",
  sprintf("Excluded / Filtered for Main Panel (%s rows)\n- Round 1 baseline target rows (no t-1 lag)\n- Missing/invalid Age, Weight, or lag velocity\n- Sensitivity spec without R2 anchor: %s rows",
          fmt_n(nrow(raw_data) - nrow(panel_df)), fmt_n(nrow(panel_no_anchor))),
  0.18,  0.50,  0.46,  0.58,  "#FFFFFF",
  sprintf("Eligible Post-Baseline Panel (Lags <= t-1)\n%s records across %s children",
          fmt_n(nrow(panel_df)), fmt_n(get_n_kids(panel_df))),
  0.05,  0.43,  0.12,  0.28,  "#FFFFFF",
  sprintf("Training Set (80%% ChildID-grouped)\n%s records across %s children\n10-fold grouped CV & model fitting",
          fmt_n(nrow(train_df)), fmt_n(get_n_kids(train_df))),
  0.57,  0.95,  0.12,  0.28,  "#FFFFFF",
  sprintf("Held-Out Test Set (20%% unseen ChildID)\n%s records across %s children\nSingle evaluation + 1,000 cluster bootstraps",
          fmt_n(nrow(test_df)), fmt_n(get_n_kids(test_df)))
)

fig_consort_style <- ggplot() +
  annotate("segment", x = 0.34, xend = 0.34, y = 0.83, yend = 0.58, color = "#222222", linewidth = 0.65) +
  annotate("segment", x = 0.34, xend = 0.60, y = 0.73, yend = 0.73, color = "#222222", linewidth = 0.65,
           arrow = arrow(length = unit(0.2, "cm"), type = "closed")) +
  annotate("segment", x = 0.34, xend = 0.34, y = 0.46, yend = 0.37, color = "#222222", linewidth = 0.65) +
  annotate("segment", x = 0.24, xend = 0.76, y = 0.37, yend = 0.37, color = "#222222", linewidth = 0.65) +
  annotate("segment", x = 0.24, xend = 0.24, y = 0.37, yend = 0.28, color = "#222222", linewidth = 0.65,
           arrow = arrow(length = unit(0.2, "cm"), type = "closed")) +
  annotate("segment", x = 0.76, xend = 0.76, y = 0.37, yend = 0.28, color = "#222222", linewidth = 0.65,
           arrow = arrow(length = unit(0.2, "cm"), type = "closed")) +
  geom_rect(data = boxes_flow, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill_col),
            color = "#222222", linewidth = 0.65) +
  scale_fill_identity() +
  geom_text(data = boxes_flow, aes(x = (xmin + xmax) / 2, y = (ymin + ymax) / 2, label = label_txt),
            size = 2.75, lineheight = 1.18, color = "#111111") +
  coord_cartesian(xlim = c(0.02, 0.99), ylim = c(0.08, 0.99), expand = FALSE) +
  theme_void() +
  theme(plot.background = element_rect(fill = "white", color = NA),
        panel.background = element_rect(fill = "white", color = NA),
        plot.margin = ggplot2::margin(8, 8, 8, 8))

ggsave(file.path(fig_dir, "Figure1_Sample_Flow_Classic.png"), fig_consort_style,
       width = 7.5, height = 5.0, dpi = 600, bg = "white")

# 2. TABLE 1 & 1B: CLUSTER BOOTSTRAP
set.seed(SEED_MAIN)
y_test  <- as.numeric(test_df$y_target)
id_test <- as.character(test_df$ChildID)
u_kids  <- unique(id_test)
n_kids  <- length(u_kids)
idx_kid <- split(seq_along(id_test), id_test)[u_kids]

pt_mat <- sapply(active_models, function(m) calc_metrics(y_test, pred_active[[m]]))

boot_rmse <- matrix(NA_real_, nrow = N_BOOT, ncol = length(active_models), dimnames = list(NULL, active_models))
boot_mae  <- boot_rmse; boot_bias <- boot_rmse; boot_mape <- boot_rmse; boot_r2 <- boot_rmse

for (b in seq_len(N_BOOT)) {
  kids_b <- sample(u_kids, size = n_kids, replace = TRUE)
  idx_b  <- unlist(idx_kid[kids_b], use.names = FALSE)
  yb     <- y_test[idx_b]
  for (m in active_models) {
    mt <- calc_metrics(yb, pred_active[[m]][idx_b])
    boot_rmse[b, m] <- mt["RMSE"]; boot_mae[b, m] <- mt["MAE"]; boot_bias[b, m] <- mt["Bias"]
    boot_mape[b, m] <- mt["MAPE"]; boot_r2[b, m] <- mt["R2"]
  }
}

fmt_ci <- function(x) {
  q <- quantile(x, probs = c(0.025, 0.975), na.rm = TRUE, names = FALSE)
  sprintf("[%.3f, %.3f]", q[1], q[2])
}

table1_df <- map_dfr(active_models, function(m) {
  tibble(
    Model = m, N_test = as.integer(pt_mat["N", m]),
    RMSE = round(pt_mat["RMSE", m], 4), RMSE_95CI = fmt_ci(boot_rmse[, m]),
    MAE  = round(pt_mat["MAE", m], 4),  MAE_95CI  = fmt_ci(boot_mae[, m]),
    Bias = round(pt_mat["Bias", m], 4), Bias_95CI = fmt_ci(boot_bias[, m]),
    MAPE = round(pt_mat["MAPE", m], 2), MAPE_95CI = fmt_ci(boot_mape[, m]),
    R2   = round(pt_mat["R2", m], 3),   R2_95CI   = fmt_ci(boot_r2[, m])
  )
})

table1b_paired_df <- if ("SVR" %in% active_models) {
  map_dfr(setdiff(active_models, "SVR"), function(comp) {
    d_b <- boot_rmse[, "SVR"] - boot_rmse[, comp]
    d_p <- pt_mat["RMSE", "SVR"] - pt_mat["RMSE", comp]
    q   <- quantile(d_b, probs = c(0.025, 0.975), na.rm = TRUE, names = FALSE)
    tibble(Comparison = paste0("SVR - ", comp), Delta_RMSE = round(d_p, 4),
           Delta_95CI = sprintf("[%.3f, %.3f]", q[1], q[2]),
           SVR_Win_Pct = round(mean(d_b < 0, na.rm = TRUE) * 100, 1))
  })
} else tibble()

write.csv(table1_df, file.path(out_dir, "Table1_Overall_Test_Performance.csv"), row.names = FALSE)
write.csv(table1b_paired_df, file.path(out_dir, "Table1B_Paired_Comparisons_SVR.csv"), row.names = FALSE)

# 3. TABLE 2: SUBGROUP PERFORMANCE
subgroup_metrics <- function(df, pr_tbl, var_name) {
  if (!var_name %in% names(df)) return(tibble())
  vals <- as.character(df[[var_name]])
  map_dfr(unique(vals[!is.na(vals)]), function(g) {
    idx <- which(vals == g)
    map_dfr(names(pr_tbl), function(m) {
      mt <- calc_metrics(df$y_target[idx], pr_tbl[[m]][idx])
      tibble(Subgroup_Var = var_name, Subgroup = g, N = as.integer(mt["N"]),
             Model = m, RMSE = round(mt["RMSE"], 3), MAE = round(mt["MAE"], 3),
             Bias = round(mt["Bias"], 4), MAPE = round(mt["MAPE"], 2), R2 = round(mt["R2"], 3))
    })
  })
}

table2_df <- bind_rows(
  subgroup_metrics(test_df, pred_active, "Country"),
  subgroup_metrics(test_df, pred_active, "Gender"),
  subgroup_metrics(test_df, pred_active, "Round"),
  subgroup_metrics(test_df, pred_active, "wealth_tercile")
)
write.csv(table2_df, file.path(out_dir, "Table2_Subgroup_Performance.csv"), row.names = FALSE)

# 4. TABLE 3 COMPONENTS (CACHED)
folds <- sort(unique(train_df$fold_id))

cv_cache <- file.path(cache_dir, "cv_gbm_preds.rds")
if (file.exists(cv_cache)) {
  cv_preds <- readRDS(cv_cache)
} else {
  cv_preds <- map_dfr(folds, function(k) {
    tr_k <- filter(train_df, fold_id != k)
    va_k <- filter(train_df, fold_id == k)
    g_k  <- fit_gbm_only(tr_k, ps_main$num_vars, ps_main$fac_vars, seed = SEED_MAIN + k)
    d_va <- apply_prep(g_k$prep_raw, va_k, scale_num = FALSE)
    tibble(
      y     = va_k$y_target,
      gbm_u = as.numeric(predict(g_k$gbm_untuned, newdata = d_va, n.trees = 500)),
      gbm_t = as.numeric(predict(g_k$gbm_tuned,   newdata = d_va, n.trees = 1000))
    )
  })
  saveRDS(cv_preds, cv_cache)
}

tr_preds <- predict_suite(suite, train_df)
table3a_gbm <- tibble(
  Model          = c("GBM_Untuned", "GBM_Tuned"),
  Train_RMSE     = round(c(calc_metrics(train_df$y_target, tr_preds$GBM_Untuned)["RMSE"],
                           calc_metrics(train_df$y_target, tr_preds$GBM_Tuned)["RMSE"]), 3),
  GroupedCV_RMSE = round(c(calc_metrics(cv_preds$y, cv_preds$gbm_u)["RMSE"],
                           calc_metrics(cv_preds$y, cv_preds$gbm_t)["RMSE"]), 3)
)

rf_cache <- file.path(cache_dir, "table3b_rf.rds")
if (file.exists(rf_cache)) {
  table3b_rf <- readRDS(rf_cache)
} else if (has_rf) {
  all_p <- c(ps_main$num_vars, ps_main$fac_vars)
  f_rf  <- as.formula(paste("y_target ~", paste(all_p, collapse = " + ")))
  rf_fn <- function(k) {
    tr_k <- filter(train_df, fold_id != k)
    pr_k <- fit_prep(tr_k, ps_main$num_vars, ps_main$fac_vars)
    d_k  <- apply_prep(pr_k, tr_k, scale_num = FALSE)
    rf_k <- randomForest::randomForest(
      f_rf, data = d_k, ntree = 500, mtry = max(1L, floor(sqrt(length(all_p)))),
      nodesize = 20, importance = TRUE, na.action = na.omit
    )
    imp <- randomForest::importance(rf_k, type = 1)
    tibble(Fold = k, Predictor = rownames(imp), IncMSE = as.numeric(imp[, 1]))
  }
  rf_raw <- if (N_WORKERS > 1L && .Platform$OS.type != "windows") {
    bind_rows(parallel::mclapply(folds, rf_fn, mc.cores = N_WORKERS))
  } else {
    map_dfr(folds, rf_fn)
  }
  table3b_rf <- rf_raw %>%
    group_by(Predictor) %>%
    summarise(Mean_IncMSE = round(mean(IncMSE, na.rm = TRUE), 2),
              SD_IncMSE   = round(sd(IncMSE, na.rm = TRUE), 2), .groups = "drop") %>%
    arrange(desc(Mean_IncMSE))
  saveRDS(table3b_rf, rf_cache)
} else table3b_rf <- tibble()

table3c_anchor <- tibble(
  Specification = c("With Round-2 Birth Anchor", "Without Round-2 Birth Anchor"),
  Panel_Rows    = c(nrow(panel_df), nrow(panel_no_anchor)),
  Panel_Kids    = c(n_distinct(panel_df$ChildID), n_distinct(panel_no_anchor$ChildID))
)

loco_cache <- file.path(cache_dir, "table3d_loco.rds")
if (file.exists(loco_cache)) {
  table3d_loco <- readRDS(loco_cache)
} else {
  countries <- levels(factor(panel_df$Country))
  loco_fn <- function(hc) {
    tr_c <- filter(panel_df, as.character(Country) != hc)
    te_c <- filter(panel_df, as.character(Country) == hc)
    ps_c <- get_predictor_sets(tr_c)
    m_c  <- fit_suite(tr_c, ps_c$num_vars, ps_c$fac_vars, seed = SEED_MAIN)
    p_c  <- predict_suite(m_c, te_c)
    ms_c <- names(p_c)[colSums(is.finite(as.matrix(p_c))) > 0]
    map_dfr(ms_c, function(m) {
      mt <- calc_metrics(te_c$y_target, p_c[[m]])
      tibble(Held_Out_Country = hc, Model = m, N_test = as.integer(mt["N"]),
             RMSE = round(mt["RMSE"], 3), MAE = round(mt["MAE"], 3),
             Bias = round(mt["Bias"], 4), MAPE = round(mt["MAPE"], 2), R2 = round(mt["R2"], 3))
    })
  }
  table3d_loco <- if (N_WORKERS > 1L && .Platform$OS.type != "windows") {
    bind_rows(parallel::mclapply(countries, loco_fn, mc.cores = min(N_WORKERS, length(countries))))
  } else {
    map_dfr(countries, loco_fn)
  }
  saveRDS(table3d_loco, loco_cache)
}

write.csv(table3a_gbm,    file.path(out_dir, "Table3A_GBM_Tuning_Audit.csv"), row.names = FALSE)
write.csv(table3b_rf,     file.path(out_dir, "Table3B_RF_Importance_Stability.csv"), row.names = FALSE)
write.csv(table3c_anchor, file.path(out_dir, "Table3C_Birth_Anchor_Sensitivity.csv"), row.names = FALSE)
write.csv(table3d_loco,   file.path(out_dir, "Table3D_LOCO_Validation.csv"), row.names = FALSE)

# 5. FIGURES 2-6
pub_theme <- theme_classic(base_size = 10) +
  theme(legend.position = "top", legend.title = element_text(face = "bold", size = 9),
        legend.text = element_text(size = 8.5), strip.background = element_rect(fill = "grey95", color = "grey70"),
        strip.text = element_text(face = "bold", size = 9), axis.title = element_text(face = "bold", size = 9.5),
        plot.margin = ggplot2::margin(6, 8, 6, 6))

m_traj <- intersect(c("SVR", "GBM_Tuned", "RF", "GAMM_Spline"), active_models)
f2_df <- bind_cols(select(test_df, Age, Country, y_target), pred_active[, m_traj, drop = FALSE]) %>%
  mutate(Age_yr = round(Age, 0)) %>%
  group_by(Country, Age_yr) %>%
  summarise(Observed = mean(y_target, na.rm = TRUE), across(all_of(m_traj), ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  pivot_longer(cols = all_of(m_traj), names_to = "Model", values_to = "Predicted")
fig2 <- ggplot(f2_df, aes(x = Age_yr, y = Predicted, color = Model)) +
  geom_line(linewidth = 0.85) + geom_point(aes(y = Observed), shape = 21, fill = "white", color = "black", size = 1.7) +
  facet_wrap(~ Country, ncol = 2) + labs(x = "Age (years)", y = "Weight (kg)", color = "Model") + pub_theme
ggsave(file.path(fig_dir, "Figure2_Trajectories_By_Country.png"), fig2, width = 7.1, height = 4.9, dpi = 600)

m_scat <- intersect(c("SVR", "GBM_Tuned", "RF"), active_models)
f3_df <- bind_cols(tibble(Observed = test_df$y_target), pred_active[, m_scat, drop = FALSE]) %>%
  pivot_longer(cols = -Observed, names_to = "Model", values_to = "Predicted") %>%
  filter(is.finite(Observed), is.finite(Predicted))
fig3 <- ggplot(f3_df, aes(x = Observed, y = Predicted, color = Model)) +
  geom_point(alpha = 0.25, size = 0.85) + geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "black", linewidth = 0.7) +
  labs(x = "Observed Weight (kg)", y = "Predicted Weight (kg)", color = "Model") + pub_theme
ggsave(file.path(fig_dir, "Figure3_Predicted_vs_Observed.png"), fig3, width = 7.1, height = 4.3, dpi = 600)

if (nrow(table3b_rf) > 0) {
  f4_df <- table3b_rf %>% arrange(Mean_IncMSE) %>% mutate(Predictor = factor(Predictor, levels = Predictor))
  fig4 <- ggplot(f4_df, aes(x = Mean_IncMSE, y = Predictor)) +
    geom_col(fill = "#2B5C8F", width = 0.65) +
    geom_errorbarh(aes(xmin = pmax(0, Mean_IncMSE - SD_IncMSE), xmax = Mean_IncMSE + SD_IncMSE), height = 0.25, color = "black") +
    labs(x = "Mean % Increase in MSE (±1 SD across folds)", y = "Predictor") + pub_theme + theme(legend.position = "none")
  ggsave(file.path(fig_dir, "Figure4_RF_Importance_Stability.png"), fig4, width = 7.1, height = 4.5, dpi = 600)
}

if ("SVR" %in% active_models) {
  f5_df <- tibble(Predicted = pred_active$SVR, Residual = test_df$y_target - pred_active$SVR) %>%
    filter(is.finite(Predicted), is.finite(Residual))
  fig5 <- ggplot(f5_df, aes(x = Predicted, y = Residual)) +
    geom_point(alpha = 0.25, size = 0.85, color = "#2B5C8F") +
    geom_hline(yintercept = 0, linetype = "dashed", color = "#B22222", linewidth = 0.7) +
    labs(x = "Predicted Weight (kg, SVR)", y = "Residual: Observed − Predicted (kg)") + pub_theme
  ggsave(file.path(fig_dir, "Figure5_SVR_Residuals.png"), fig5, width = 7.1, height = 4.1, dpi = 600)
}

if (has_pdp && !is.null(suite$svr_fit)) {
  d_pd <- apply_prep(suite$prep_sc, train_df, scale_num = TRUE)
  if (nrow(d_pd) > 2000) {
    set.seed(SEED_MAIN)
    d_pd <- dplyr::slice_sample(d_pd, n = 2000)
  }
  pd5 <- pdp::partial(suite$svr_fit, pred.var = c("Age", "Country"), train = d_pd, grid.resolution = 15)
  pd5$Age_yr <- pd5$Age * suite$prep_sc$sds[["Age"]] + suite$prep_sc$meds[["Age"]]
  fig6 <- ggplot(pd5, aes(x = Age_yr, y = yhat, color = Country)) +
    geom_line(linewidth = 0.9) + labs(x = "Age (years)", y = "Predicted Weight (kg)", color = "Country") + pub_theme
  ggsave(file.path(fig_dir, "Figure6_SVR_Partial_Dependence.png"), fig6, width = 7.1, height = 4.1, dpi = 600)
}

cat("\nCompleted. Outputs saved in:", normalizePath(out_dir), "\n")