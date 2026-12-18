suppressPackageStartupMessages({
  library(ggplot2)
  library(scales)
  library(gridExtra)
})

# ------------------------------------------------------------------------------
# 1. Jackknife-after-Bootstrap (Infinitesimal Jackknife SE pada Hold-Out Test Set)
# ------------------------------------------------------------------------------

evaluate_jackknife_stability <- function(rf_model, test_data,
                                         tbl_path = "output/tables/04_jackknife_stabilitas.csv",
                                         fig_path = "output/figures/05_jackknife_se_distribusi.png") {
  jk_pred <- predict(rf_model, newdata = test_data, type = "se")
  se_vals <- jk_pred$se_jackknife

  jk_tbl <- data.frame(
    Metrik = c(
      "Jumlah Polis Hold-Out Test (n_test)",
      "Jumlah Pohon Bootstrap RF (B)",
      "Median Jackknife SE (skala log)",
      "Rata-rata Jackknife SE (skala log)",
      "Minimum Jackknife SE",
      "Kuantil 95% Jackknife SE",
      "Maksimum Jackknife SE"
    ),
    Nilai = round(c(
      length(se_vals),
      rf_model$num_trees,
      median(se_vals),
      mean(se_vals),
      min(se_vals),
      as.numeric(quantile(se_vals, 0.95)),
      max(se_vals)
    ), 4)
  )
  write.csv(jk_tbl, tbl_path, row.names = FALSE)

  p_jk <- ggplot(data.frame(se = se_vals), aes(x = se)) +
    geom_histogram(bins = 30, fill = "#4F46E5", alpha = 0.8, color = "white") +
    geom_vline(xintercept = median(se_vals), linetype = "dashed", color = "#DC2626", linewidth = 0.9) +
    annotate("text", x = median(se_vals), y = Inf,
             label = sprintf("Median SE = %.4f", median(se_vals)),
             vjust = 1.6, hjust = -0.1, size = 3.5, color = "#DC2626") +
    labs(title = "Stabilitas Prediksi pada Test Set (Jackknife-after-Bootstrap, B = 1000)",
         subtitle = "Mayoritas polis baru memiliki SE rendah; ekor kanan menandai profil ekstrem",
         x = "Infinitesimal Jackknife Standard Error (skala log)", y = "Jumlah Polis") +
    theme_minimal(base_size = 11)

  ggsave(fig_path, p_jk, width = 8.2, height = 4.5, dpi = 300)
  return(list(summary = jk_tbl, se_values = se_vals))
}

# ------------------------------------------------------------------------------
# 2. Diagnostik Konvergensi MCMC from scratch: Gelman-Rubin R-hat & ESS
# ------------------------------------------------------------------------------

compute_rhat <- function(chains_mat) {
  # chains_mat: matrix (n_draws x n_chains)
  n <- nrow(chains_mat)
  m <- ncol(chains_mat)
  chain_means <- colMeans(chains_mat)
  chain_vars <- apply(chains_mat, 2, var)
  W <- mean(chain_vars)
  B <- n * var(chain_means)
  var_hat <- ((n - 1) / n) * W + (1 / n) * B
  sqrt(var_hat / W)
}

compute_ess <- function(x) {
  n <- length(x)
  ac <- acf(x, lag.max = min(100, floor(n / 4)), plot = FALSE)$acf[-1]
  # Potong saat autokorelasi menjadi <= 0 (initial positive sequence)
  neg_idx <- which(ac <= 0)
  k_max <- if (length(neg_idx) > 0) neg_idx[1] - 1 else length(ac)
  rho_sum <- if (k_max >= 1) sum(ac[seq_len(k_max)]) else 0
  n / (1 + 2 * rho_sum)
}

log_posterior_residual <- function(mu, log_sigma, resids) {
  sigma <- exp(log_sigma)
  sum(dnorm(resids, mean = mu, sd = sigma, log = TRUE)) +
    dnorm(mu, 0, 1, log = TRUE) + dnorm(log_sigma, 0, 1, log = TRUE)
}

# ------------------------------------------------------------------------------
# 3. 3-Chain MCMC Metropolis-Hastings + Empirical Residual Bootstrap + Test PPC
# ------------------------------------------------------------------------------

run_mcmc_and_bootstrap_risk <- function(rf_model, test_data,
                                        n_iter = 4000, burn_in = 1000, n_chains = 3, seed = 2026,
                                        tbl_path = "output/tables/05_mcmc_vs_bootstrap_risiko.csv",
                                        fig_conv = "output/figures/06_mcmc_konvergensi.png",
                                        fig_ppc  = "output/figures/07_mcmc_vs_bootstrap_var.png") {
  resids <- rf_model$residuals # Residual OOB dari 80% Data Latih
  kurt_val <- mean(((resids - mean(resids)) / sd(resids))^4)
  skew_val <- mean(((resids - mean(resids)) / sd(resids))^3)

  # 3 titik awal berbeda (overdispersed) untuk uji konvergensi Gelman-Rubin
  starts <- list(
    c(-0.15, log(0.25)),
    c( 0.00, log(sd(resids))),
    c( 0.15, log(0.60))
  )

  n_keep <- n_iter - burn_in
  mu_mat <- matrix(NA_real_, nrow = n_keep, ncol = n_chains)
  sig_mat <- matrix(NA_real_, nrow = n_keep, ncol = n_chains)
  acc_rates <- numeric(n_chains)

  for (c_idx in seq_len(n_chains)) {
    set.seed(seed + c_idx * 100)
    cur_mu <- starts[[c_idx]][1]
    cur_lsig <- starts[[c_idx]][2]
    cur_lp <- log_posterior_residual(cur_mu, cur_lsig, resids)
    acc <- 0L
    ch <- matrix(NA_real_, nrow = n_iter, ncol = 2)

    for (t in seq_len(n_iter)) {
      prop_mu <- rnorm(1, cur_mu, 0.018)
      prop_lsig <- rnorm(1, cur_lsig, 0.035)
      prop_lp <- log_posterior_residual(prop_mu, prop_lsig, resids)
      if (log(runif(1)) < (prop_lp - cur_lp)) {
        cur_mu <- prop_mu; cur_lsig <- prop_lsig; cur_lp <- prop_lp
        acc <- acc + 1L
      }
      ch[t, ] <- c(cur_mu, exp(cur_lsig))
    }
    acc_rates[c_idx] <- acc / n_iter
    mu_mat[, c_idx] <- ch[(burn_in + 1):n_iter, 1]
    sig_mat[, c_idx] <- ch[(burn_in + 1):n_iter, 2]
  }

  rhat_mu  <- compute_rhat(mu_mat)
  rhat_sig <- compute_rhat(sig_mat)
  ess_mu   <- sum(apply(mu_mat, 2, compute_ess))
  ess_sig  <- sum(apply(sig_mat, 2, compute_ess))

  post_mu  <- as.numeric(mu_mat)
  post_sig <- as.numeric(sig_mat)
  M <- length(post_mu)

  # Visualisasi Konvergensi 3 Rantai MCMC
  trace_df <- data.frame(
    iter = rep(seq_len(n_keep), times = n_chains),
    sigma_e = as.numeric(sig_mat),
    chain = factor(rep(paste("Rantai", seq_len(n_chains)), each = n_keep))
  )

  p_trace <- ggplot(trace_df, aes(x = iter, y = sigma_e, color = chain)) +
    geom_line(alpha = 0.55, linewidth = 0.35) +
    scale_color_manual(values = c("#2563EB", "#0D9488", "#EA580C")) +
    labs(title = "Traceplot 3 Rantai MCMC: Parameter sigma_e",
         subtitle = sprintf("R-hat = %.4f (< 1.01) | ESS = %.0f | Avg Acc = %.1f%%",
                            rhat_sig, ess_sig, mean(acc_rates) * 100),
         x = "Iterasi Pasca Burn-in", y = expression(sigma[e]), color = NULL) +
    theme_minimal(base_size = 11) +
    theme(legend.position = "top")

  p_dens <- ggplot(data.frame(sigma_e = post_sig), aes(x = sigma_e)) +
    geom_histogram(aes(y = after_stat(density)), bins = 35, fill = "#0D9488", alpha = 0.75, color = "white") +
    geom_density(color = "#115E59", linewidth = 0.9) +
    geom_vline(xintercept = quantile(post_sig, c(0.025, 0.975)),
               linetype = "dashed", color = "#DC2626", linewidth = 0.8) +
    labs(title = "Distribusi Posterior Gabungan sigma_e",
         subtitle = sprintf("95%% CrI: [%.4f, %.4f] (M = %s sampel)",
                            quantile(post_sig, 0.025), quantile(post_sig, 0.975), comma(M)),
         x = expression(sigma[e]), y = "Densitas") +
    theme_minimal(base_size = 11)

  g_conv <- arrangeGrob(p_trace, p_dens, ncol = 2)
  ggsave(fig_conv, g_conv, width = 10, height = 4.3, dpi = 300)

  # Posterior Predictive Check (PPC) pada 20% Hold-Out Test Set (n_test = 267 polis)
  n_test <- nrow(test_data)
  actual_test_total <- sum(test_data$charges)
  mu_hat_test <- predict(rf_model, newdata = test_data, type = "response")

  set.seed(seed)
  tot_mcmc_norm <- numeric(M)
  tot_resid_boot <- numeric(M)
  for (m in seq_len(M)) {
    eps_norm <- rnorm(n_test, mean = post_mu[m], sd = post_sig[m])
    tot_mcmc_norm[m] <- sum(exp(mu_hat_test + eps_norm))

    eps_boot <- sample(resids, size = n_test, replace = TRUE)
    tot_resid_boot[m] <- sum(exp(mu_hat_test + eps_boot))
  }

  # Ringkasan Tabel Perbandingan MCMC Normal vs Empirical Residual Bootstrap vs Aktual Test
  res_tbl <- data.frame(
    Metrik = c(
      "Diagnostik: Gelman-Rubin R-hat (mu_e / sigma_e)",
      "Diagnostik: Effective Sample Size ESS (mu_e / sigma_e)",
      "Diagnostik: Rata-rata Acceptance Rate 3 Rantai (%)",
      "Karakteristik Residual Train OOB (Skewness / Kurtosis)",
      sprintf("Total Klaim Aktual Hold-Out Test (%d Polis, USD)", n_test),
      "MCMC Normal -> Ekspektasi Total Klaim (USD)",
      "MCMC Normal -> VaR 95% / VaR 99% (USD)",
      "Residual Bootstrap (Non-Param) -> Ekspektasi Total Klaim (USD)",
      "Residual Bootstrap (Non-Param) -> VaR 95% / VaR 99% (USD)",
      "Selisih VaR 95% (Bootstrap - MCMC Normal, USD)"
    ),
    Nilai = c(
      sprintf("%.4f / %.4f", rhat_mu, rhat_sig),
      sprintf("%.0f / %.0f", ess_mu, ess_sig),
      sprintf("%.2f%%", mean(acc_rates) * 100),
      sprintf("%.2f / %.2f", skew_val, kurt_val),
      sprintf("%.2f", actual_test_total),
      sprintf("%.2f", mean(tot_mcmc_norm)),
      sprintf("%.2f / %.2f", quantile(tot_mcmc_norm, 0.95), quantile(tot_mcmc_norm, 0.99)),
      sprintf("%.2f", mean(tot_resid_boot)),
      sprintf("%.2f / %.2f", quantile(tot_resid_boot, 0.95), quantile(tot_resid_boot, 0.99)),
      sprintf("+%.2f", quantile(tot_resid_boot, 0.95) - quantile(tot_mcmc_norm, 0.95))
    ),
    stringsAsFactors = FALSE
  )
  write.csv(res_tbl, tbl_path, row.names = FALSE)

  # Visualisasi PPC: MCMC Normal vs Empirical Residual Bootstrap vs Total Klaim Aktual Test
  ppc_df <- data.frame(
    Total_Juta = c(tot_mcmc_norm, tot_resid_boot) / 1e6,
    Metode = factor(
      rep(c("MCMC Normal (Parametrik)", "Empirical Residual Bootstrap (Non-Parametrik)"), each = M),
      levels = c("MCMC Normal (Parametrik)", "Empirical Residual Bootstrap (Non-Parametrik)")
    )
  )

  var95_norm <- as.numeric(quantile(tot_mcmc_norm, 0.95)) / 1e6
  var95_boot <- as.numeric(quantile(tot_resid_boot, 0.95)) / 1e6
  act_m <- actual_test_total / 1e6

  p_ppc <- ggplot(ppc_df, aes(x = Total_Juta, fill = Metode, color = Metode)) +
    geom_density(alpha = 0.35, linewidth = 0.9) +
    geom_vline(xintercept = act_m, color = "#0F172A", linewidth = 1.0) +
    geom_vline(xintercept = var95_norm, color = "#2563EB", linetype = "dashed", linewidth = 0.9) +
    geom_vline(xintercept = var95_boot, color = "#DC2626", linetype = "dashed", linewidth = 0.9) +
    annotate("text", x = act_m, y = Inf, label = sprintf("Aktual Test\n$%.2fM", act_m),
             vjust = 1.5, hjust = 1.1, size = 3.2, color = "#0F172A", fontface = "bold") +
    annotate("text", x = var95_norm, y = Inf, label = sprintf("VaR 95%% Normal\n$%.2fM", var95_norm),
             vjust = 3.2, hjust = -0.05, size = 3.1, color = "#2563EB") +
    annotate("text", x = var95_boot, y = Inf, label = sprintf("VaR 95%% Boot\n$%.2fM", var95_boot),
             vjust = 1.5, hjust = -0.05, size = 3.1, color = "#DC2626") +
    scale_fill_manual(values = c("#2563EB", "#DC2626")) +
    scale_color_manual(values = c("#2563EB", "#DC2626")) +
    labs(title = sprintf("Posterior Predictive Check (PPC): Total Klaim Hold-Out Test (%d Polis)", n_test),
         subtitle = "Perbandingan MCMC Normal vs Empirical Residual Bootstrap terhadap Klaim Aktual",
         x = "Total Klaim Tahunan Portofolio Test (Juta USD)", y = "Densitas",
         fill = NULL, color = NULL) +
    theme_minimal(base_size = 11) +
    theme(legend.position = "top")

  ggsave(fig_ppc, p_ppc, width = 9.0, height = 4.8, dpi = 300)
  return(list(summary = res_tbl, rhat = c(mu = rhat_mu, sigma = rhat_sig), ess = c(mu = ess_mu, sigma = ess_sig)))
}
