source("R/01_wrangling_eda.R")
source("R/02_rf_oop.R")
source("R/03_jackknife_mcmc.R")

cat("========================================================================\n")
cat("  PIPELINE STA2561 (SOTA): RF REGRESI, LOCO, JACKKNIFE, & 3-CHAIN MCMC\n")
cat("========================================================================\n\n")

# --- TAHAP 1: Audit, Wrangling, EDA, & Stratified 80/20 Split ---
cat("[1/4] Audit data, EDA, & Stratified Train/Test Split (80/20)...\n")
df <- load_and_clean_insurance("data/insurance.csv")
audit <- attr(df, "audit")
cat(sprintf("      Data bersih: %d | Skewness charges: %.3f -> log(charges): %.3f\n",
            audit$n_clean, audit$skew_charges, audit$skew_log_charges))

generate_eda_tables(df)
generate_eda_plots(df)

splits <- stratified_train_test_split(df, prop_train = 0.80, strata_col = "smoker", seed = 2026)
train_df <- splits$train
test_df  <- splits$test
cat(sprintf("      Train: %d polis (%.1f%% perokok) | Test: %d polis (%.1f%% perokok)\n",
            nrow(train_df), mean(train_df$smoker == "yes") * 100,
            nrow(test_df), mean(test_df$smoker == "yes") * 100))

# --- TAHAP 2: LOCO Feature Selection & Mini Grid Tuning (Hanya di 80% Train) ---
cat("\n[2/4] Evaluasi fitur LOCO & Tuning parameter (mtry x min.node) di 80% Train...\n")
form_full <- log_charges ~ age + sex + bmi + children + smoker + region
rf_full <- fit_rf_risk_model(form_full, data = train_df, num_trees = 1000, seed = 2026)
summary(rf_full)

cat("\n      Hasil LOCO (Leave-One-Covariate-Out) di Train OOB:\n")
loco_tbl <- evaluate_features_loco_oob(rf_full, train_data = train_df)
print(loco_tbl, row.names = FALSE)

# Seleksi fitur: lepas 'sex' (Delta RMSE <= 0) -> tuning grid 5 fitur di Train OOB
form_pruned <- log_charges ~ age + bmi + children + smoker + region
tune_tbl <- tune_rf_grid(form_pruned, train_data = train_df, seed = 2026)
best_mtry <- tune_tbl$mtry[1]
best_node <- tune_tbl$min_node_size[1]
cat(sprintf("\n      Top 3 Konfigurasi Tuning (Train OOB, 5 Fitur):\n"))
print(head(tune_tbl, 3), row.names = FALSE)

rf_final <- fit_rf_risk_model(
  form_pruned, data = train_df, num_trees = 1000,
  mtry = best_mtry, min_node_size = best_node, seed = 2026
)
plot(rf_final, save_path = "output/figures/02b_diagnostik_rf_final.png")

# --- TAHAP 3: Evaluasi Hold-Out Test Set (20%) dengan 95% Bootstrap CI ---
cat("\n[3/4] Perbandingan 3 Model pada Hold-Out Test Set (n = 267, 95% Boot CI):\n")
comp_tbl <- compare_models_on_test(train_df, test_df, rf_full, rf_final, seed = 2026)
print(comp_tbl, row.names = FALSE)

# --- TAHAP 4: Jackknife-after-Bootstrap & 3-Chain MCMC + Residual Bootstrap PPC ---
cat("\n[4/4] Jackknife-after-Bootstrap (Test Set) & 3-Chain MCMC vs Residual Bootstrap:\n")
jk_res <- evaluate_jackknife_stability(rf_final, test_data = test_df)
print(jk_res$summary, row.names = FALSE)

cat("\n      Ringkasan 3-Chain MCMC (R-hat, ESS) & Posterior Predictive Check (Test Set):\n")
risk_res <- run_mcmc_and_bootstrap_risk(rf_final, test_data = test_df,
                                        n_iter = 4000, burn_in = 1000, n_chains = 3, seed = 2026)
print(risk_res$summary, row.names = FALSE)

cat("\n========================================================================\n")
cat("  SELESAI! Seluruh tabel & grafik SOTA tersimpan di output/\n")
cat("========================================================================\n")
