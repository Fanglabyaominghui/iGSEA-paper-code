suppressPackageStartupMessages({
  library(SPARK)
  library(Seurat)
  library(UCell)
  library(Matrix)
  library(dplyr)
  library(data.table)
  library(ggplot2)
  library(grid)
})

# =======================================================
# 0. 全局配置与 7pt 排版规范
# =======================================================
data_root      <- "/home/user/Fanglab1/ymh/aaa_lung_cancer/data/"
spark_save_dir <- "/home/user/Fanglab1/ymh/aaa_lung_cancer/SPARK_Results/"
igsea_save_dir <- "/home/user/Fanglab1/ymh/aaa_lung_cancer/iGSEA_Spatial_Results/"
plot_save_dir  <- "/home/user/Fanglab1/ymh/dk/iGSEA_Spatial_Plots_Subset/"
dir.create(spark_save_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(igsea_save_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(plot_save_dir,  showWarnings = FALSE, recursive = TRUE)

load("/home/user/Fanglab1/ymh/aaa_lung_cancer/markers.Rdata")
if (!exists("hallmark_list")) {
  load("/home/user/Fanglab1/ymh/aaa_lung_cancer/data/hallmark.Rdata")
}

num_cores          <- 128
TOP_N              <- 6
min_cells_expr     <- 3
num_gene_keep      <- 2000
force_rerun_sparkx <- FALSE  # 已有缓存时设为 FALSE，避免重复跑 SPARK-X

samples <- list(
  "2431" = list(dir = "AXB-2431-A1-20241204", name = "AXB_2431_008um"),
  "6976" = list(dir = "AXB-6976-A1-20241205", name = "AXB_6976_008um"),
  "6123" = list(dir = "AXB-6123-A1-20241204", name = "AXB_6123_008um"),
  "0040" = list(dir = "AXB-0040-D1-20241123", name = "AXB_0040_008um")
)

if (.Platform$OS.type == "windows") windowsFonts(Arial = windowsFont("Arial"))
pdf_dev <- if (capabilities("cairo")) cairo_pdf else pdf

theme_7pt <- theme(
  text              = element_text(family = "Arial", size = 7, color = "black", face = "plain"),
  plot.title        = element_text(family = "Arial", size = 7, color = "black", face = "plain", hjust = 0.5),
  axis.text         = element_text(family = "Arial", size = 7, color = "black", face = "plain"),
  axis.title        = element_text(family = "Arial", size = 7, color = "black", face = "plain"),
  axis.line         = element_line(colour = "black", linewidth = 0.3),
  axis.ticks        = element_line(colour = "black", linewidth = 0.3),
  legend.title      = element_text(family = "Arial", size = 7, color = "black", face = "plain"),
  legend.text       = element_text(family = "Arial", size = 7, color = "black", face = "plain"),
  legend.background = element_rect(fill = "transparent", colour = NA)
)

all_sig_pathways <- list()
all_top_pathways <- list()
sample_stats     <- list()

# =======================================================
# 1. 主循环：UCell + SPARK-X + iGSEA
# =======================================================
for (sid in names(samples)) {
  info        <- samples[[sid]]
  sample_name <- info$name
  data_dir    <- file.path(data_root, info$dir, "square_008um")
  if (!dir.exists(data_dir)) next
  
  # 1.1 读取 8um counts 与坐标
  seurat_obj <- Load10X_Spatial(data.dir = data_dir)
  sp_counts  <- LayerData(seurat_obj, assay = DefaultAssay(seurat_obj), layer = "counts")
  coords     <- GetTissueCoordinates(seurat_obj)
  if ("cell" %in% colnames(coords)) rownames(coords) <- coords$cell
  locs <- as.data.frame(coords[, intersect(c("x", "y", "imagerow", "imagecol"), colnames(coords))[1:2]])
  colnames(locs) <- c("x", "y")
  
  common_cells <- intersect(colnames(sp_counts), rownames(locs))
  sp_counts <- sp_counts[, common_cells]
  locs      <- locs[common_cells, , drop = FALSE]
  rm(seurat_obj); gc()
  
  # 1.2 ADC / SCC UCell 打分
  marker_sets <- list(ADC = intersect(adc_genes, rownames(sp_counts)),
                      SCC = intersect(scc_genes, rownames(sp_counts)))
  marker_sets <- marker_sets[sapply(marker_sets, length) >= 5]
  if (length(marker_sets) > 0) {
    df_marker <- as.data.frame(ScoreSignatures_UCell(sp_counts, features = marker_sets, ncores = num_cores, name = ""))
    df_marker <- cbind(Barcode = rownames(df_marker), x = locs[rownames(df_marker), "x"], y = locs[rownames(df_marker), "y"], df_marker)
    fwrite(df_marker, file.path(igsea_save_dir, paste0(sample_name, "_ADC_SCC_UCell_Scores.csv")))
  }
  
  # 1.3 去线粒体 + SPARK-X
  sp_counts <- sp_counts[!grepl("^MT-", rownames(sp_counts)), , drop = FALSE]
  sp_counts <- sp_counts[Matrix::rowSums(sp_counts > 0) >= min_cells_expr, , drop = FALSE]
  spark_file <- file.path(spark_save_dir, paste0(sample_name, "_SPARKX_All_and_Top500.Rdata"))
  
  need_rerun <- TRUE
  if (!force_rerun_sparkx && file.exists(spark_file)) {
    load(spark_file)
    if (!any(grepl("^MT-", rownames(res))) && nrow(res) > 0 && "combinedPval" %in% colnames(res)) need_rerun <- FALSE
  }
  if (need_rerun) {
    res <- sparkx(count = sp_counts, loc = as.matrix(locs), numCores = num_cores, option = "mixture")$res_mtest
    if (is.null(rownames(res)) || any(rownames(res) == "")) rownames(res) <- rownames(sp_counts)
    res <- res[order(res$combinedPval, decreasing = FALSE), , drop = FALSE]
    top500 <- head(rownames(res), num_gene_keep)
    save(res, top500, sp_counts, locs, file = spark_file, compress = "xz")
  }
  
  # 1.4 基于 SPARK-X 排序运行 iGSEA
  min_nz <- min(res$combinedPval[res$combinedPval > 0], na.rm = TRUE)
  safe_p <- ifelse(res$combinedPval == 0, min_nz * 0.1, res$combinedPval)
  ranks  <- sort(na.omit(setNames(-log10(safe_p), rownames(res))), decreasing = TRUE)
  gene_ranks_signed <- sort(setNames(as.numeric(scale(ranks)), names(ranks)), decreasing = TRUE)
  
  igsea_res <- iGSEA_preranked(gene_ranks_signed, hallmark_list, method = "twoweight", reverse.sign = FALSE)
  rep1 <- igsea_res$report1
  if (is.null(rep1) || nrow(rep1) == 0) next
  
  rep1$FDR <- p.adjust(rep1$p.vals, method = "BH")
  df_path <- rep1 %>%
    dplyr::filter(!is.na(p.vals) & p.vals < 0.05) %>%
    dplyr::mutate(
      NES      = abs(pos.ES / pos.ES.norm),
      Clean_GS = gsub("HALLMARK_", "", GS),
      logP     = -log10(p.vals + 1e-10)
    ) %>%
    dplyr::arrange(dplyr::desc(NES))
  
  if (nrow(df_path) == 0) next
  df_top <- head(df_path, TOP_N)
  
  all_sig_pathways[[sample_name]] <- data.frame(
    Sample  = sample_name,
    Rank    = seq_len(nrow(df_path)),
    Pathway = df_path$GS,
    NES     = df_path$NES,
    P_value = df_path$p.vals,
    FDR     = df_path$FDR,
    stringsAsFactors = FALSE
  )
  all_top_pathways[[sample_name]] <- data.frame(
    sample  = sample_name,
    rank    = seq_len(nrow(df_top)),
    pathway = df_top$Clean_GS,
    NES     = df_top$NES,
    pval    = df_top$p.vals,
    stringsAsFactors = FALSE
  )
  sample_stats[[sample_name]] <- data.frame(
    Sample        = sample_name,
    Spots         = ncol(sp_counts),
    Genes_Tested  = nrow(sp_counts),
    Sig_SVGs_adjP = sum(res$adjustedPval < 0.05, na.rm = TRUE),
    Sig_Pathways  = nrow(df_path)
  )
  
  save(gene_ranks_signed, igsea_res, df_path, df_top,
       file = file.path(igsea_save_dir, paste0(sample_name, "_iGSEA_Top", TOP_N, "_Pathways.Rdata")))
  
  # 1.5 Top6 通路 UCell 打分
  feat_list <- lapply(setNames(hallmark_list[df_top$GS], df_top$Clean_GS), function(g) intersect(g, rownames(sp_counts)))
  feat_list <- feat_list[sapply(feat_list, length) >= 5]
  if (length(feat_list) > 0) {
    df_ucell <- as.data.frame(ScoreSignatures_UCell(sp_counts, features = feat_list, ncores = num_cores, name = ""))
    df_ucell <- cbind(Barcode = rownames(df_ucell), x = locs[rownames(df_ucell), "x"], y = locs[rownames(df_ucell), "y"], df_ucell)
    fwrite(df_ucell, file.path(igsea_save_dir, paste0(sample_name, "_iGSEA_Top", TOP_N, "_UCell_Scores.csv")))
  }
}

# =======================================================
# 2. 导出 TableS3.csv（全部显著通路）与 Top6 汇总表
# =======================================================
df_table_s3 <- dplyr::bind_rows(all_sig_pathways)
fwrite(df_table_s3, file.path(igsea_save_dir, "TableS3.csv"))

df_all_top <- dplyr::bind_rows(all_top_pathways)
fwrite(df_all_top, file.path(igsea_save_dir, paste0("AllSamples_iGSEA_Top", TOP_N, "_Pathways_Summary.csv")))

# =======================================================
# 3. 绘图：4 个样本 Top6 柱状图 (10:8) + 竖向带刻度色条
# =======================================================
target_samples <- c("AXB_0040_008um", "AXB_2431_008um", "AXB_6123_008um", "AXB_6976_008um")
df_plot <- df_all_top %>%
  dplyr::filter(sample %in% target_samples) %>%
  dplyr::mutate(logP = -log10(pval + 1e-10))

max_nes  <- max(df_plot$NES, na.rm = TRUE) * 1.05
min_nes  <- min(c(0, df_plot$NES), na.rm = TRUE)
min_logp <- min(df_plot$logP, na.rm = TRUE)
max_logp <- min(max(df_plot$logP, na.rm = TRUE), 10)

for (s in target_samples) {
  df_sub <- df_plot %>% dplyr::filter(sample == s) %>% dplyr::arrange(NES)
  df_sub$pathway <- factor(df_sub$pathway, levels = unique(df_sub$pathway))
  short_title <- gsub("AXB_|_008um", "", s)
  
  p_bar <- ggplot(df_sub, aes(x = NES, y = pathway, fill = logP)) +
    geom_col(width = 0.75, color = "black", linewidth = 0.3) +
    geom_vline(xintercept = 0, color = "black", linewidth = 0.6) +
    scale_fill_distiller(palette = "Spectral", direction = -1, limits = c(min_logp, max_logp), oob = scales::squish) +
    scale_x_continuous(limits = c(min_nes, max_nes)) +
    labs(x = "Normalized Enrichment Score (NES)", y = NULL, title = short_title) +
    theme_classic(base_size = 7) + theme_7pt +
    theme(legend.position = "none", plot.margin = margin(5, 10, 5, 5))
  
  ggsave(file.path(plot_save_dir, paste0("Figure_Top6_Barplot_", short_title, "_7pt.pdf")),
         p_bar, width = 3, height = 2.4, dpi = 600, device = pdf_dev)
}

p_leg <- ggplot(df_plot, aes(x = NES, y = pathway, fill = logP)) +
  geom_col() +
  scale_fill_distiller(
    palette = "Spectral", direction = -1, limits = c(min_logp, max_logp), oob = scales::squish,
    name = expression(-log[10](p)),
    guide = guide_colorbar(direction = "vertical", title.position = "top", title.hjust = 0.5,
                           barwidth = unit(4, "mm"), barheight = unit(25, "mm"))
  ) +
  theme_classic(base_size = 7) + theme_7pt + theme(legend.position = "right")

tmp <- ggplot_gtable(ggplot_build(p_leg))
leg_grob <- tmp$grobs[[which(sapply(tmp$grobs, function(x) x$name) == "guide-box")]]
pdf_dev(file.path(plot_save_dir, "Figure_Top6_Colorbar_Vertical_Annotated_7pt.pdf"), width = 5, height = 4)
grid.newpage(); grid.draw(leg_grob); dev.off()

# =======================================================
# 4. 打印 3.4 节 Results 所需全部数值
# =======================================================
cat("\n=== 1. Sample Summary (Spots, Genes, SVGs, Sig Pathways) ===\n")
print(dplyr::bind_rows(sample_stats))

cat("\n=== 2. EMT Pathway Rank, NES & P-value per Sample ===\n")
print(df_table_s3 %>% dplyr::filter(Pathway == "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"))

cat("\n=== 3. Top 6 Pathways per Sample ===\n")
print(df_all_top)

