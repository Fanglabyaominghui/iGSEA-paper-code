# ==========================================================
# Figure 1b (ES+ / ES- schematic CDFs) & Figure 1c (Output barplot & table)
# Reproducible plotting script (7pt Arial, pure black, unbolded)
# ==========================================================
suppressPackageStartupMessages({
  library(ggplot2)
})

outdir <- "E:/deskup/igsea/results/figures/figure1"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

if (.Platform$OS.type == "windows") {
  windowsFonts(Arial = windowsFont("Arial"))
}
pdf_dev <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf

theme_7pt_base <- theme_classic(base_size = 7, base_family = "Arial") +
  theme(
    text              = element_text(family = "Arial", size = 7, color = "black", face = "plain"),
    plot.title        = element_text(family = "Arial", size = 7, color = "black", face = "plain", hjust = 0.5),
    axis.title        = element_text(family = "Arial", size = 7, color = "black", face = "plain"),
    axis.text         = element_text(family = "Arial", size = 7, color = "black", face = "plain"),
    axis.line         = element_line(colour = "black", linewidth = 0.3), # 线条按比例微调
    axis.ticks        = element_line(colour = "black", linewidth = 0.25),
    legend.title      = element_blank(),
    legend.text       = element_text(family = "Arial", size = 7, color = "black", face = "plain"),
    legend.background = element_rect(fill = "transparent", color = NA),
    legend.key        = element_rect(fill = "transparent", color = NA),
    plot.margin       = ggplot2::margin(3, 4, 3, 3) # 边距按比例微调
  )

# ==========================================================
# 1. Figure 1b: Positive (ES+) & Negative (ES-) weighted CDF schematics
# ==========================================================
x    <- seq(0, 1, length.out = 300)
aw_x <- 0.025  # arrowhead half-width along x
aw_y <- 0.035  # arrowhead height along y

# --- 1a. Positive enrichment (ES+) ---
bg_pos      <- pbeta(x, 1.5, 1.5)
path_pos    <- pbeta(x, 1.2, 8.0)
diff_pos    <- path_pos - bg_pos
max_idx_pos <- which.max(diff_pos)
x_max_pos   <- x[max_idx_pos]
y_path_pos  <- path_pos[max_idx_pos]
y_bg_pos    <- bg_pos[max_idx_pos]

df_pos <- data.frame(
  x     = rep(x, 2),
  y     = c(path_pos, bg_pos),
  Group = factor(rep(c("Pathway genes", "Background genes"), each = length(x)),
                 levels = c("Pathway genes", "Background genes"))
)

p1 <- ggplot(df_pos, aes(x = x, y = y, color = Group)) +
  geom_line(linewidth = 1.0) + # 线段按比例微调，避免过粗
  scale_color_manual(values = c("Pathway genes" = "#C8161E", "Background genes" = "#F7BCBC")) +
  # Manual double-headed vector arrow for ES+ (pathway above background)
  annotate("segment", x = x_max_pos, xend = x_max_pos, y = y_bg_pos, yend = y_path_pos,
           color = "black", linewidth = 0.4) +
  annotate("segment", x = x_max_pos, xend = x_max_pos - aw_x, y = y_path_pos, yend = y_path_pos - aw_y,
           color = "black", linewidth = 0.4) +
  annotate("segment", x = x_max_pos, xend = x_max_pos + aw_x, y = y_path_pos, yend = y_path_pos - aw_y,
           color = "black", linewidth = 0.4) +
  annotate("segment", x = x_max_pos, xend = x_max_pos - aw_x, y = y_bg_pos, yend = y_bg_pos + aw_y,
           color = "black", linewidth = 0.4) +
  annotate("segment", x = x_max_pos, xend = x_max_pos + aw_x, y = y_bg_pos, yend = y_bg_pos + aw_y,
           color = "black", linewidth = 0.4) +
  annotate("text", x = x_max_pos + 0.12, y = (y_bg_pos + y_path_pos) / 2,
           label = "ES+", family = "Arial", size = 7 / .pt, color = "black", fontface = "plain") +
  labs(title = "Positive enrichment (ES+)", x = "Ranked positive scores", y = "CDF") +
  scale_x_continuous(expand = c(0, 0), breaks = NULL) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 1.05), breaks = NULL) +
  theme_7pt_base +
  theme(
    panel.background = element_rect(fill = "#FFF5F5", color = NA),
    plot.background  = element_rect(fill = "#FFF5F5", color = NA),
    legend.position  = "none"
  )

# --- 1b. Negative enrichment (ES-) ---
bg_neg      <- pbeta(x, 1.5, 1.5)
path_neg    <- pbeta(x, 8.0, 1.2)
diff_neg    <- bg_neg - path_neg
max_idx_neg <- which.max(diff_neg)
x_max_neg   <- x[max_idx_neg]
y_path_neg  <- path_neg[max_idx_neg]
y_bg_neg    <- bg_neg[max_idx_neg]

df_neg <- data.frame(
  x     = rep(x, 2),
  y     = c(path_neg, bg_neg),
  Group = factor(rep(c("Pathway genes", "Background genes"), each = length(x)),
                 levels = c("Pathway genes", "Background genes"))
)

p2 <- ggplot(df_neg, aes(x = x, y = y, color = Group)) +
  geom_line(linewidth = 1.0) +
  scale_color_manual(values = c("Pathway genes" = "#1A56A6", "Background genes" = "#99CCFF")) +
  # Manual double-headed vector arrow for ES- (background above pathway)
  annotate("segment", x = x_max_neg, xend = x_max_neg, y = y_path_neg, yend = y_bg_neg,
           color = "black", linewidth = 0.4) +
  annotate("segment", x = x_max_neg, xend = x_max_neg - aw_x, y = y_bg_neg, yend = y_bg_neg - aw_y,
           color = "black", linewidth = 0.4) +
  annotate("segment", x = x_max_neg, xend = x_max_neg + aw_x, y = y_bg_neg, yend = y_bg_neg - aw_y,
           color = "black", linewidth = 0.4) +
  annotate("segment", x = x_max_neg, xend = x_max_neg - aw_x, y = y_path_neg, yend = y_path_neg + aw_y,
           color = "black", linewidth = 0.4) +
  annotate("segment", x = x_max_neg, xend = x_max_neg + aw_x, y = y_path_neg, yend = y_path_neg + aw_y,
           color = "black", linewidth = 0.4) +
  annotate("text", x = x_max_neg - 0.12, y = (y_bg_neg + y_path_neg) / 2,
           label = "ES-", family = "Arial", size = 7 / .pt, color = "black", fontface = "plain") +
  labs(title = "Negative enrichment (ES-)", x = "Ranked negative scores", y = "CDF") +
  scale_x_continuous(expand = c(0, 0), breaks = NULL) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 1.05), breaks = NULL) +
  theme_7pt_base +
  theme(
    panel.background = element_rect(fill = "#F0F8FF", color = NA),
    plot.background  = element_rect(fill = "#F0F8FF", color = NA),
    legend.position  = "none"
  )

ggsave(file.path(outdir, "Fig1b_Positive_Enrichment.pdf"), p1, width = 4, height = 4, device = pdf_dev)
ggsave(file.path(outdir, "Fig1b_Negative_Enrichment.pdf"), p2, width = 4, height = 4, device = pdf_dev)

# ==========================================================
# 2. Figure 1c: Enrichment results barplot & formula-consistent table
# ==========================================================
# Exact iGSEA analytical formulas:
#   ES_norm(n_eff) = (sqrt(pi/2) * erf(sqrt(2 * n_eff))) / (2 * sqrt(n_eff)) - exp(-2 * n_eff)
#   NES = ES / ES_norm(n_eff)
#   P   = exp(-2 * n_eff * ES^2)
# Note: in R, erf(z) = 2 * pnorm(z * sqrt(2)) - 1, so erf(sqrt(2*n)) = 2 * pnorm(2 * sqrt(n)) - 1.
calc_es_norm <- function(n_eff) {
  (sqrt(pi / 2) * (2 * pnorm(2 * sqrt(n_eff)) - 1)) / (2 * sqrt(n_eff)) - exp(-2 * n_eff)
}

n_eff_demo <- 50
es_norm_val <- calc_es_norm(n_eff_demo)

# Schematic NES values matching Fig. 1c layout (-4 to +4)
nes_demo <- c(4.00, 2.84, 1.70, 0.50, -0.50, -1.70, -2.84, -4.00)
es_demo  <- nes_demo * es_norm_val
p_demo   <- exp(-2 * n_eff_demo * (es_demo ^ 2))

df_1c <- data.frame(
  Pathway    = c("Pathway 1", "Pathway 2", "Pathway 3", "Pathway 4",
                 "Pathway 5", "Pathway 6", "Pathway 7", "Pathway 8"),
  Label      = c("Pathway 1", "Pathway 2", "Pathway 3", "", "", "", "", ""),
  Direction  = ifelse(nes_demo >= 0, "Positive", "Negative"),
  n_eff      = n_eff_demo,
  ES         = es_demo,
  ES_norm    = es_norm_val,
  NES        = nes_demo,
  P_value    = p_demo,
  neg_log10P = -log10(p_demo),
  stringsAsFactors = FALSE
)
df_1c$Pathway <- factor(df_1c$Pathway, levels = rev(df_1c$Pathway))

# Save exact formula-consistent table for Fig. 1c
df_table_1c <- data.frame(
  Pathway   = as.character(df_1c$Pathway),
  NES       = sprintf("%.2f", df_1c$NES),
  P_value   = sprintf("%.2e", df_1c$P_value),
  Direction = df_1c$Direction,
  stringsAsFactors = FALSE
)
write.csv(df_table_1c, file.path(outdir, "Fig1c_Example_Table.csv"), row.names = FALSE)

p3 <- ggplot(df_1c, aes(x = NES, y = Pathway, fill = neg_log10P)) +
  geom_col(width = 0.72, color = NA) +
  geom_vline(xintercept = 0, color = "black", linewidth = 0.4) +
  scale_x_continuous(limits = c(-4.2, 4.2), breaks = c(-4, -2, 0, 2, 4)) +
  scale_y_discrete(labels = rev(df_1c$Label)) +
  scale_fill_distiller(
    palette   = "Spectral",
    direction = -1,
    limits    = c(0, 6),
    breaks    = c(0, 2, 4, 6),
    name      = expression(-log[10](p))
  ) +
  labs(title = "Enrichment results", x = NULL, y = NULL) +
  theme_7pt_base +
  theme(
    axis.line.y     = element_blank(),
    axis.ticks.y    = element_blank(),
    legend.position = c(0.84, 0.32),
    legend.title    = element_text(family = "Arial", size = 7, color = "black", face = "plain")
  ) +
  guides(fill = guide_colorbar(
    title.position = "top",
    barwidth       = grid::unit(0.3, "cm"), # 按比例缩小图例色条尺寸
    barheight      = grid::unit(1.5, "cm"),
    ticks          = FALSE
  ))

ggsave(file.path(outdir, "Fig1c_Enrichment_Barplot.pdf"), p3, width = 4.6, height = 3.8, device = pdf_dev)

cat("\n=== Figure 1c Formula-Consistent Values (n_eff = 50) ===\n")
print(df_table_1c, row.names = FALSE)
cat("\nDone! Outputs saved to:", outdir, "\n")