suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(scales)
  library(gridExtra)
})

#' Memuat, mengaudit, dan membersihkan dataset asuransi kesehatan
load_and_clean_insurance <- function(filepath = "data/insurance.csv") {
  if (!file.exists(filepath)) stop("File dataset tidak ditemukan: ", filepath)

  raw_df <- read.csv(filepath, stringsAsFactors = FALSE)
  n_raw <- nrow(raw_df)
  n_na <- sum(is.na(raw_df))
  n_dup <- sum(duplicated(raw_df))

  clean_df <- raw_df %>%
    distinct() %>%
    mutate(
      sex = factor(sex, levels = c("female", "male")),
      smoker = factor(smoker, levels = c("no", "yes")),
      region = factor(region, levels = c("northeast", "northwest", "southeast", "southwest")),
      log_charges = log(charges),
      bmi_category = cut(
        bmi,
        breaks = c(-Inf, 18.5, 25, 30, Inf),
        labels = c("Underweight", "Normal", "Overweight", "Obese")
      )
    )

  skew_fn <- function(x) mean(((x - mean(x)) / sd(x))^3)
  attr(clean_df, "audit") <- list(
    n_raw = n_raw,
    n_na = n_na,
    n_dup_removed = n_dup,
    n_clean = nrow(clean_df),
    skew_charges = round(skew_fn(clean_df$charges), 3),
    skew_log_charges = round(skew_fn(clean_df$log_charges), 3)
  )
  return(clean_df)
}

#' Stratified Train/Test Split (80/20) agar proporsi perokok seimbang & bebas data leakage
stratified_train_test_split <- function(df, prop_train = 0.80, strata_col = "smoker", seed = 2026) {
  set.seed(seed)
  strata_vals <- unique(df[[strata_col]])
  train_idx <- integer(0)

  for (s in strata_vals) {
    idx_s <- which(df[[strata_col]] == s)
    n_tr <- round(length(idx_s) * prop_train)
    train_idx <- c(train_idx, sample(idx_s, size = n_tr, replace = FALSE))
  }
  train_idx <- sort(train_idx)

  list(
    train = df[train_idx, , drop = FALSE],
    test  = df[-train_idx, , drop = FALSE],
    train_idx = train_idx
  )
}

#' Membuat tabel ringkasan deskriptif biaya medis per status perokok & kategori BMI
generate_eda_tables <- function(df, out_path = "output/tables/01_ringkasan_eda.csv") {
  dir.create(dirname(out_path), showWarnings = FALSE, recursive = TRUE)
  summary_tbl <- df %>%
    group_by(smoker, bmi_category) %>%
    summarise(
      n = n(),
      mean_charges = round(mean(charges), 2),
      median_charges = round(median(charges), 2),
      sd_charges = round(sd(charges), 2),
      .groups = "drop"
    )
  write.csv(summary_tbl, out_path, row.names = FALSE)
  return(summary_tbl)
}

#' Membuat dan menyimpan 2 grafik inti EDA
generate_eda_plots <- function(df, fig_dir = "output/figures") {
  dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

  p1 <- ggplot(df, aes(x = charges)) +
    geom_histogram(aes(y = after_stat(density)), bins = 35, fill = "#2563EB", alpha = 0.75, color = "white") +
    geom_density(color = "#1E3A8A", linewidth = 0.9) +
    scale_x_continuous(labels = dollar_format()) +
    labs(title = "Distribusi Biaya Medis (Asli)", subtitle = "Miring kanan (skewness = 1.51)",
         x = "Biaya Medis (USD)", y = "Densitas") +
    theme_minimal(base_size = 11)

  p2 <- ggplot(df, aes(x = log_charges)) +
    geom_histogram(aes(y = after_stat(density)), bins = 35, fill = "#0D9488", alpha = 0.75, color = "white") +
    geom_density(color = "#115E59", linewidth = 0.9) +
    labs(title = "Distribusi Log(Biaya Medis)", subtitle = "Mendekati simetris (skewness = -0.09)",
         x = "ln(Biaya Medis)", y = "Densitas") +
    theme_minimal(base_size = 11)

  g_dist <- arrangeGrob(p1, p2, ncol = 2)
  ggsave(file.path(fig_dir, "01_distribusi_charges.png"), g_dist, width = 10, height = 4.2, dpi = 300)

  p_nonlin <- ggplot(df, aes(x = bmi, y = charges, color = smoker)) +
    geom_point(alpha = 0.55, size = 1.8) +
    geom_smooth(method = "loess", se = TRUE, linewidth = 1.1) +
    geom_vline(xintercept = 30, linetype = "dashed", color = "#475569") +
    annotate("text", x = 30.8, y = 60000, label = "Batas Obesitas\n(BMI >= 30)",
             hjust = 0, size = 3.3, color = "#334155") +
    scale_y_continuous(labels = dollar_format()) +
    scale_color_manual(values = c("no" = "#0284C7", "yes" = "#DC2626"),
                       labels = c("Bukan Perokok", "Perokok")) +
    labs(title = "Pola Non-Linear Status Perokok dan BMI terhadap Biaya Medis",
         subtitle = "Lonjakan biaya tajam pada Perokok dengan BMI >= 30 memotivasi Random Forest",
         x = "Body Mass Index (BMI)", y = "Biaya Medis Tahunan (USD)", color = "Status") +
    theme_minimal(base_size = 11) +
    theme(legend.position = "top")

  ggsave(file.path(fig_dir, "02_pola_nonlinear_smoker_bmi.png"), p_nonlin, width = 8.5, height = 5, dpi = 300)
  invisible(list(dist_plot = g_dist, nonlin_plot = p_nonlin))
}
