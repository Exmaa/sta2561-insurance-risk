suppressPackageStartupMessages(library(ggplot2))

nodes <- data.frame(
  id = 1:7,
  x = c(0, 0, 0, 0, -2.3, 2.3, 0),
  y = c(6.6, 5.4, 4.2, 3.0, 1.6, 1.6, 0.2),
  w = c(5.8, 5.8, 5.8, 5.8, 4.0, 4.0, 5.8),
  h = c(0.78, 0.78, 0.78, 0.78, 1.05, 1.05, 0.82),
  fill = c("#EFF6FF", "#EFF6FF", "#ECFDF5", "#ECFDF5", "#EEF2FF", "#FEF2F2", "#F8FAFC"),
  border = c("#2563EB", "#2563EB", "#059669", "#059669", "#4F46E5", "#DC2626", "#334155"),
  label = c(
    "1. Audit & Prapemrosesan Data\nHapus 1 duplikat (n = 1.337), transformasi ln(charges), Stratified Split 80/20",
    "2. Eksplorasi Data (EDA)\nIdentifikasi kemencengan target dan lonjakan biaya perokok obesitas (BMI >= 30)",
    "3. Pemodelan Random Forest (OOP S3) & Evaluasi Fitur LOCO\nSeleksi fitur pada 80% data latih OOB (lepas 'sex') + tuning grid (mtry, min.node)",
    "4. Evaluasi Hold-Out Test Set (20%, n = 268)\nPerbandingan Single Tree vs RF 6 Fitur vs RF Tuned 5 Fitur (95% Bootstrap CI)",
    "5A. Stabilitas Prediksi\nInfinitesimal Jackknife\n(B = 1.000 pohon pada data uji)",
    "5B. Simulasi Risiko Portofolio\n3-Chain MCMC (R-hat, ESS) vs\nEmpirical Residual Bootstrap",
    "6. Sintesis & Rekomendasi Risiko\nFaktor penentu premi (smoker, age) dan cadangan klaim aman (VaR 95%)"
  ),
  stringsAsFactors = FALSE
)

edges <- data.frame(
  x    = c(0,    0,    0,    -1.2,  1.2,  -2.3,  2.3),
  y    = c(6.21, 5.01, 3.81,  2.61, 2.61,  1.07, 1.07),
  xend = c(0,    0,    0,    -2.3,  2.3,  -1.0,  1.0),
  yend = c(5.79, 4.59, 3.39,  2.13, 2.13,  0.61, 0.61)
)

p_flow <- ggplot() +
  geom_segment(
    data = edges,
    aes(x = x, y = y, xend = xend, yend = yend),
    arrow = arrow(length = unit(0.20, "cm"), type = "closed"),
    color = "#475569", linewidth = 0.7
  ) +
  geom_rect(
    data = nodes,
    aes(xmin = x - w / 2, xmax = x + w / 2, ymin = y - h / 2, ymax = y + h / 2,
        fill = fill, color = border),
    linewidth = 0.8
  ) +
  geom_text(
    data = nodes,
    aes(x = x, y = y, label = label),
    size = 3.1, lineheight = 1.18, color = "#0F172A", fontface = "plain"
  ) +
  scale_fill_identity() +
  scale_color_identity() +
  coord_cartesian(xlim = c(-4.8, 4.8), ylim = c(-0.4, 7.25), expand = FALSE) +
  labs(title = "Diagram Alir Analisis Pemodelan dan Simulasi Risiko Biaya Asuransi Kesehatan") +
  theme_void(base_size = 11) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 12, color = "#0F172A",
                              margin = margin(t = 8, b = 8)),
    plot.background = element_rect(fill = "white", color = NA)
  )

dir.create("output/figures", showWarnings = FALSE, recursive = TRUE)
ggsave("output/figures/00_flowchart_analisis.png", p_flow, width = 9.0, height = 7.4, dpi = 300)
cat("Flowchart tersimpan di output/figures/00_flowchart_analisis.png\n")
