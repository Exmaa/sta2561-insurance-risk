suppressPackageStartupMessages({
  library(rpart, lib.loc = .Library) # rpart bawaan sistem R (aman dari DLL policy)
  library(ranger)
  library(ggplot2)
  library(gridExtra)
})

# ------------------------------------------------------------------------------
# 1. Kelas S3 OOP: rf_risk_model (B = 1000 pohon untuk stabilitas Jackknife IJ)
# ------------------------------------------------------------------------------

fit_rf_risk_model <- function(formula, data, num_trees = 1000, mtry = NULL,
                              min_node_size = 5, seed = 2026) {
  if (!inherits(formula, "formula")) stop("Argumen 'formula' harus berupa formula R.")
  target_var <- all.vars(formula)[1]
  y_actual <- data[[target_var]]

  rf_fit <- ranger(
    formula = formula,
    data = data,
    num.trees = num_trees,
    mtry = mtry,
    min.node.size = min_node_size,
    keep.inbag = TRUE,
    importance = "permutation",
    seed = seed
  )

  oob_pred <- rf_fit$predictions
  residuals <- y_actual - oob_pred
  # Duan's smearing factor (1983) untuk koreksi retransformation bias ke USD
  smearing_factor <- mean(exp(residuals))

  obj <- list(
    formula = formula,
    target = target_var,
    features = attr(terms(formula, data = data), "term.labels"),
    num_trees = num_trees,
    mtry = rf_fit$mtry,
    min_node_size = min_node_size,
    seed = seed,
    engine = rf_fit,
    y_actual = y_actual,
    oob_pred = oob_pred,
    residuals = residuals,
    smearing_factor = smearing_factor,
    oob_rmse = sqrt(mean(residuals^2)),
    oob_mae = mean(abs(residuals)),
    oob_r2 = rf_fit$r.squared,
    n = nrow(data)
  )
  class(obj) <- "rf_risk_model"
  return(obj)
}

print.rf_risk_model <- function(x, ...) {
  cat("=== Objek S3: rf_risk_model (Random Forest Bagging) ===\n")
  cat("Formula      :", deparse(x$formula), "\n")
  cat(sprintf("Train (n)    : %d | Pohon (B): %d | mtry: %d | min.node: %d\n",
              x$n, x$num_trees, x$mtry, x$min_node_size))
  cat(sprintf("OOB RMSE     : %.4f | OOB MAE : %.4f | OOB R2 : %.4f | Smearing: %.4f\n",
              x$oob_rmse, x$oob_mae, x$oob_r2, x$smearing_factor))
  invisible(x)
}

summary.rf_risk_model <- function(object, ...) {
  print(object)
  imp <- sort(object$engine$variable.importance, decreasing = TRUE)
  imp_tbl <- data.frame(
    Fitur = names(imp),
    Permutation_Importance = round(as.numeric(imp), 5),
    row.names = NULL
  )
  cat("\nPermutation Importance (Train OOB):\n")
  print(imp_tbl)
  invisible(imp_tbl)
}

predict.rf_risk_model <- function(object, newdata, type = c("response", "se", "usd"), ...) {
  type <- match.arg(type)
  if (type == "se") {
    out <- predict(object$engine, data = newdata, type = "se", se.method = "infjack")
    return(data.frame(pred = out$predictions, se_jackknife = out$se))
  } else if (type == "usd") {
    pred_log <- predict(object$engine, data = newdata)$predictions
    # Koreksi Duan's Smearing Estimate (1983)
    return(exp(pred_log) * object$smearing_factor)
  } else {
    return(predict(object$engine, data = newdata)$predictions)
  }
}

plot.rf_risk_model <- function(x, save_path = NULL, ...) {
  diag_df <- data.frame(actual = x$y_actual, pred = x$oob_pred, resid = x$residuals)

  p1 <- ggplot(diag_df, aes(x = pred, y = actual)) +
    geom_point(alpha = 0.45, color = "#2563EB", size = 1.6) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#DC2626", linewidth = 0.9) +
    labs(title = "Aktual vs Prediksi OOB (Data Latih)",
         subtitle = sprintf("OOB R2 = %.4f | OOB RMSE = %.4f", x$oob_r2, x$oob_rmse),
         x = "Prediksi OOB ln(Biaya)", y = "Aktual ln(Biaya)") +
    theme_minimal(base_size = 11)

  p2 <- ggplot(diag_df, aes(x = pred, y = resid)) +
    geom_point(alpha = 0.45, color = "#0D9488", size = 1.6) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "#DC2626", linewidth = 0.9) +
    labs(title = "Residual OOB vs Prediksi",
         subtitle = "Sebaran galat latih (dasar pemodelan MCMC & Bootstrap)",
         x = "Prediksi OOB ln(Biaya)", y = "Residual OOB") +
    theme_minimal(base_size = 11)

  g <- arrangeGrob(p1, p2, ncol = 2)
  if (!is.null(save_path)) ggsave(save_path, g, width = 10, height = 4.2, dpi = 300)
  invisible(g)
}

# ------------------------------------------------------------------------------
# 2. Evaluasi Fitur LOCO (Leave-One-Covariate-Out) pada 80% Train OOB
# ------------------------------------------------------------------------------

evaluate_features_loco_oob <- function(rf_full_train, train_data,
                                       tbl_path = "output/tables/02_evaluasi_fitur_oob.csv",
                                       fig_path = "output/figures/03_evaluasi_fitur_oob.png") {
  feats <- rf_full_train$features
  base_rmse <- rf_full_train$oob_rmse

  res_list <- lapply(feats, function(f) {
    rem <- setdiff(feats, f)
    form_sub <- as.formula(paste(rf_full_train$target, "~", paste(rem, collapse = " + ")))
    sub_mod <- fit_rf_risk_model(form_sub, data = train_data, num_trees = 500, seed = rf_full_train$seed)
    data.frame(
      Fitur_Dilepas = f,
      RMSE_OOB_Tanpa_Fitur = round(sub_mod$oob_rmse, 4),
      Delta_RMSE_LOCO = round(sub_mod$oob_rmse - base_rmse, 4),
      R2_Tanpa_Fitur = round(sub_mod$oob_r2, 4),
      stringsAsFactors = FALSE
    )
  })

  feat_tbl <- do.call(rbind, res_list)
  feat_tbl <- feat_tbl[order(-feat_tbl$Delta_RMSE_LOCO), ]
  rownames(feat_tbl) <- NULL
  write.csv(feat_tbl, tbl_path, row.names = FALSE)

  feat_tbl$Status <- ifelse(feat_tbl$Delta_RMSE_LOCO > 0, "Meningkatkan Akurasi", "Noise / Tidak Berkontribusi")
  p_feat <- ggplot(feat_tbl, aes(x = reorder(Fitur_Dilepas, Delta_RMSE_LOCO), y = Delta_RMSE_LOCO, fill = Status)) +
    geom_col(width = 0.65, alpha = 0.9) +
    geom_hline(yintercept = 0, color = "#334155") +
    coord_flip() +
    scale_fill_manual(values = c("Meningkatkan Akurasi" = "#2563EB", "Noise / Tidak Berkontribusi" = "#94A3B8")) +
    labs(title = "Evaluasi Fitur LOCO (Leave-One-Covariate-Out) pada Train OOB",
         subtitle = "Kenaikan RMSE OOB saat fitur dilepas (dilakukan ketat di 80% Data Latih)",
         x = "Fitur yang Dilepas", y = "Delta RMSE OOB", fill = "Kesimpulan") +
    theme_minimal(base_size = 11) +
    theme(legend.position = "top")

  ggsave(fig_path, p_feat, width = 8.2, height = 4.5, dpi = 300)
  return(feat_tbl)
}

# ------------------------------------------------------------------------------
# 3. Tuning Parameter Mini (Probst et al., 2019: mtry x min.node.size di Train OOB)
# ------------------------------------------------------------------------------

tune_rf_grid <- function(formula, train_data, seed = 2026,
                         tbl_path = "output/tables/02b_tuning_rf_grid.csv") {
  p <- length(attr(terms(formula, data = train_data), "term.labels"))
  grid <- expand.grid(mtry = seq_len(p), min_node_size = c(3, 5, 10))
  grid$OOB_RMSE <- NA_real_
  grid$OOB_R2 <- NA_real_

  for (i in seq_len(nrow(grid))) {
    m <- fit_rf_risk_model(
      formula, data = train_data, num_trees = 500,
      mtry = grid$mtry[i], min_node_size = grid$min_node_size[i], seed = seed
    )
    grid$OOB_RMSE[i] <- round(m$oob_rmse, 4)
    grid$OOB_R2[i] <- round(m$oob_r2, 4)
  }

  grid <- grid[order(grid$OOB_RMSE), ]
  rownames(grid) <- NULL
  write.csv(grid, tbl_path, row.names = FALSE)
  return(grid)
}

# ------------------------------------------------------------------------------
# 4. Evaluasi Final pada 20% Hold-Out Test Set + 95% Bootstrap CI
# ------------------------------------------------------------------------------

bootstrap_test_rmse <- function(y_true, y_pred, B = 1000, seed = 2026) {
  set.seed(seed)
  n <- length(y_true)
  sq_err <- (y_true - y_pred)^2
  boot_vals <- replicate(B, sqrt(mean(sample(sq_err, n, replace = TRUE))))
  as.numeric(quantile(boot_vals, c(0.025, 0.975)))
}

compare_models_on_test <- function(train_data, test_data, rf_full, rf_tuned_pruned, seed = 2026,
                                   tbl_path = "output/tables/03_perbandingan_model.csv",
                                   fig_path = "output/figures/04_perbandingan_model.png") {
  # Model 1: Single Decision Tree dilatih di 80% Train
  tree_fit <- rpart(rf_full$formula, data = train_data)
  tree_resid_tr <- train_data$log_charges - predict(tree_fit, newdata = train_data)
  tree_smear <- mean(exp(tree_resid_tr))

  # Prediksi pada 20% Hold-Out Test Set (skala log & skala USD dengan koreksi smearing)
  y_test_log <- test_data$log_charges
  y_test_usd <- test_data$charges

  p_tree_log <- predict(tree_fit, newdata = test_data)
  p_tree_usd <- exp(p_tree_log) * tree_smear

  p_rf6_log <- predict(rf_full, newdata = test_data, type = "response")
  p_rf6_usd <- predict(rf_full, newdata = test_data, type = "usd")

  p_rf5_log <- predict(rf_tuned_pruned, newdata = test_data, type = "response")
  p_rf5_usd <- predict(rf_tuned_pruned, newdata = test_data, type = "usd")

  eval_one <- function(name, n_feat, pred_log, pred_usd) {
    rmse_log <- sqrt(mean((y_test_log - pred_log)^2))
    mae_log  <- mean(abs(y_test_log - pred_log))
    r2_log   <- 1 - sum((y_test_log - pred_log)^2) / sum((y_test_log - mean(y_test_log))^2)
    ci_rmse  <- bootstrap_test_rmse(y_test_log, pred_log, B = 1000, seed = seed)
    mae_usd  <- mean(abs(y_test_usd - pred_usd))
    rmse_usd <- sqrt(mean((y_test_usd - pred_usd)^2))
    data.frame(
      Model = name,
      Fitur = n_feat,
      Test_RMSE_Log = round(rmse_log, 4),
      CI95_Low = round(ci_rmse[1], 4),
      CI95_High = round(ci_rmse[2], 4),
      Test_MAE_Log = round(mae_log, 4),
      Test_R2 = round(r2_log, 4),
      Test_MAE_USD = round(mae_usd, 2),
      Test_RMSE_USD = round(rmse_usd, 2),
      stringsAsFactors = FALSE
    )
  }

  comp_tbl <- rbind(
    eval_one("Single Decision Tree (6 Fitur)", 6, p_tree_log, p_tree_usd),
    eval_one("Random Forest Default (6 Fitur)", 6, p_rf6_log, p_rf6_usd),
    eval_one("Random Forest Tuned & Pruned (5 Fitur)", 5, p_rf5_log, p_rf5_usd)
  )
  write.csv(comp_tbl, tbl_path, row.names = FALSE)

  # Visualisasi Perbandingan Test RMSE (dengan 95% Bootstrap Error Bar) & Test R2
  comp_tbl$Label <- factor(
    c("Single Tree\n(6 Fitur)", "RF Default\n(6 Fitur)", "RF Tuned\n(5 Fitur)"),
    levels = c("Single Tree\n(6 Fitur)", "RF Default\n(6 Fitur)", "RF Tuned\n(5 Fitur)")
  )

  p1 <- ggplot(comp_tbl, aes(x = Label, y = Test_RMSE_Log, fill = Label)) +
    geom_col(width = 0.55, show.legend = FALSE, alpha = 0.9) +
    geom_errorbar(aes(ymin = CI95_Low, ymax = CI95_High), width = 0.16, linewidth = 0.8, color = "#0F172A") +
    geom_text(aes(y = CI95_High, label = sprintf("%.4f", Test_RMSE_Log)), vjust = -0.6, size = 3.5, fontface = "bold") +
    scale_fill_manual(values = c("#94A3B8", "#2563EB", "#0D9488")) +
    ylim(0, max(comp_tbl$CI95_High) * 1.18) +
    labs(title = "Hold-Out Test RMSE (95% Bootstrap CI)",
         subtitle = sprintf("Lebih rendah lebih baik (n_test = %d)", nrow(test_data)),
         x = NULL, y = "Test RMSE (skala log)") +
    theme_minimal(base_size = 11)

  p2 <- ggplot(comp_tbl, aes(x = Label, y = Test_R2, fill = Label)) +
    geom_col(width = 0.55, show.legend = FALSE, alpha = 0.9) +
    geom_text(aes(label = sprintf("%.4f", Test_R2)), vjust = -0.5, size = 3.5, fontface = "bold") +
    scale_fill_manual(values = c("#94A3B8", "#2563EB", "#0D9488")) +
    ylim(0, 1.0) +
    labs(title = "Hold-Out Test R-Squared",
         subtitle = sprintf("Lebih tinggi lebih baik (n_test = %d)", nrow(test_data)),
         x = NULL, y = "Test R-Squared") +
    theme_minimal(base_size = 11)

  g_comp <- arrangeGrob(p1, p2, ncol = 2)
  ggsave(fig_path, g_comp, width = 9.6, height = 4.3, dpi = 300)
  return(comp_tbl)
}
