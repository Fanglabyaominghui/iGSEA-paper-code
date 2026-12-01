# ==========================================================
# 0. 载入 R 包与全局排版规范
# ==========================================================
suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggrastr)
  library(edgeR)
  library(UCell)
  library(patchwork)
  library(slingshot)
  library(viridis)
  library(ComplexHeatmap)
  library(circlize)
  library(scales)
  library(grid)
  library(iGSEA)
})

setwd("E:/deskup/igsea/data/sc/")
outdir <- "E:/deskup/igsea/data/sc/"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

if (.Platform$OS.type == "windows") {
  windowsFonts(Arial = windowsFont("Arial"))
}

pdf_dev <- if (capabilities("cairo")) cairo_pdf else pdf
blue_grey_red_cols <- c("#2166AC", "#F7F7F7", "#B2182B")

theme_7pt <- theme(
  text              = element_text(family = "Arial", size = 7, color = "black", face = "plain"),
  plot.title        = element_text(family = "Arial", size = 7, color = "black", face = "plain", hjust = 0.5),
  axis.text         = element_text(family = "Arial", size = 7, color = "black", face = "plain"),
  axis.line         = element_line(colour = "black", linewidth = 0.3),
  axis.ticks        = element_line(colour = "black", linewidth = 0.3),
  legend.title      = element_text(family = "Arial", size = 7, color = "black", face = "plain"),
  legend.text       = element_text(family = "Arial", size = 7, color = "black", face = "plain"),
  legend.key.size   = unit(3, "mm"),
  legend.background = element_rect(fill = "transparent", colour = NA),
  panel.background  = element_rect(fill = "white", colour = NA)
)

theme_14pt <- theme(
  text              = element_text(family = "Arial", size = 14, color = "black", face = "plain"),
  plot.title        = element_text(family = "Arial", size = 14, color = "black", face = "plain", hjust = 0.5),
  axis.title        = element_text(family = "Arial", size = 14, color = "black", face = "plain"),
  axis.text         = element_text(family = "Arial", size = 14, color = "black", face = "plain"),
  axis.line         = element_line(colour = "black", linewidth = 0.5),
  axis.ticks        = element_line(colour = "black", linewidth = 0.5),
  legend.text       = element_text(family = "Arial", size = 14, color = "black", face = "plain"),
  legend.title      = element_text(family = "Arial", size = 14, color = "black", face = "plain"),
  legend.background = element_rect(fill = scales::alpha("white", 0.75), color = NA),
  plot.margin       = ggplot2::margin(5, 5, 5, 5)
)

# ==========================================================
# 1. 数据读取、质控、降采样与标准化
# ==========================================================
h5_files <- c(
  "PT"   = "GSM5705299_2214004_JCC287_PC9_MOCK2_GEX.filtered_feature_bc_matrix.h5",
  "PS1D" = "GSM5705300_2214005_JCC287_PC9_1d_rel_GEX.filtered_feature_bc_matrix.h5",
  "PS3D" = "GSM5705301_2214006_JCC287_PC9_3d_rel_GEX.filtered_feature_bc_matrix.h5",
  "PS7D" = "GSM5705302_2214007_JCC287_PC9_1w_rel_GEX.filtered_feature_bc_matrix.h5"
)

seurat_list <- lapply(names(h5_files), function(grp) {
  obj <- CreateSeuratObject(counts = Read10X_h5(h5_files[[grp]]), project = grp)
  obj$mitoRatio <- PercentageFeatureSet(obj, pattern = "^MT-")
  obj$riboRatio <- PercentageFeatureSet(obj, pattern = "^RP[SL]")
  subset(obj, subset = nFeature_RNA >= 200 & nFeature_RNA <= 8000 & mitoRatio < 20 & riboRatio > 5)
})
names(seurat_list) <- names(h5_files)

sc_merged <- merge(x = seurat_list[[1]], y = seurat_list[2:4], add.cell.ids = names(seurat_list))
sc_merged$Group <- factor(sc_merged$orig.ident, levels = c("PT", "PS1D", "PS3D", "PS7D"))
sc_merged[["RNA"]] <- JoinLayers(sc_merged[["RNA"]])

counts_merged <- GetAssayData(sc_merged, layer = "counts")
genes_to_keep <- rownames(counts_merged)[rowSums(counts_merged > 0) > ncol(sc_merged) * 0.0015]
genes_to_drop <- c(grep("^MT-|^RP[SL]", genes_to_keep, value = TRUE), "FTH1", "FTL", "MALAT1")
sc_merged <- subset(sc_merged, features = setdiff(genes_to_keep, genes_to_drop))

Idents(sc_merged) <- "Group"
set.seed(123)
sc_merged <- subset(sc_merged, downsample = sum(sc_merged$Group == "PT"))

sc_merged <- NormalizeData(sc_merged)
sc_merged <- CellCycleScoring(sc_merged, s.features = cc.genes$s.genes, g2m.features = cc.genes$g2m.genes)
sc_merged <- FindVariableFeatures(sc_merged, selection.method = "vst", nfeatures = 2000)
sc_merged <- ScaleData(sc_merged, vars.to.regress = c("nFeature_RNA", "mitoRatio", "S.Score", "G2M.Score"))
sc_merged <- RunPCA(sc_merged, npcs = 50)
sc_merged <- RunTSNE(sc_merged, dims = 1:20)
sc_merged <- FindNeighbors(sc_merged, dims = 1:20)
sc_merged <- FindClusters(sc_merged, resolution = 0.5)

hallmark_list <- readRDS("E:/deskup/igsea/data/hallmark_list.rds")

# ==========================================================
# 2. Figure 4a–c: t-SNE 与细胞比例
# ==========================================================
p_tsne_group <- DimPlot(sc_merged, reduction = "tsne", group.by = "Group", pt.size = 0.1, raster = FALSE) +
  labs(title = "Treatment Groups", x = "tSNE_1", y = "tSNE_2") +
  theme_classic(base_size = 7) + theme_7pt
ggsave(file.path(outdir, "Figure_4a_tSNE_Group.pdf"),
       rasterise(p_tsne_group, layers = "Point", dpi = 600),
       width = 3.15, height = 2.5, device = pdf_dev)

p_tsne_cluster <- DimPlot(sc_merged, reduction = "tsne", group.by = "seurat_clusters",
                          label = TRUE, label.size = 2.5, pt.size = 0.1, raster = FALSE) +
  labs(title = "Clusters", x = "tSNE_1", y = "tSNE_2") +
  theme_classic(base_size = 7) + theme_7pt + theme(legend.position = "right")
ggsave(file.path(outdir, "Figure_4b_tSNE_Cluster.pdf"),
       rasterise(p_tsne_cluster, layers = "Point", dpi = 600),
       width = 3, height = 2.5, device = pdf_dev)

ratio_df <- sc_merged@meta.data %>%
  dplyr::group_by(seurat_clusters, Group) %>%
  dplyr::summarise(Count = dplyr::n(), .groups = "drop") %>%
  dplyr::group_by(seurat_clusters) %>%
  dplyr::mutate(Proportion = Count / sum(Count))

p_ratio <- ggplot(ratio_df, aes(x = seurat_clusters, y = Proportion, fill = Group)) +
  geom_col(width = 0.8) + scale_y_continuous(expand = c(0, 0)) +
  labs(x = "Clusters", y = "Fraction of cells", fill = "Treatment Group") +
  theme_classic(base_size = 7) + theme_7pt
ggsave(file.path(outdir, "Figure_4c_CellRatio.pdf"), p_ratio,
       width = 3, height = 2.25, device = pdf_dev)

# ==========================================================
# 3. Figure 4d–e: Slingshot 全局拟时序
# ==========================================================
df_tsne <- data.frame(
  tSNE_1 = Embeddings(sc_merged, "tsne")[, 1],
  tSNE_2 = Embeddings(sc_merged, "tsne")[, 2],
  Group  = as.character(sc_merged$Group),
  row.names = colnames(sc_merged)
)
set.seed(888)
sling_out <- slingshot(data = as.matrix(df_tsne[, 1:2]), clusterLabels = df_tsne$Group,
                       start.clus = "PS1D", extend = "n")
curve_data <- setNames(as.data.frame(slingCurves(sling_out)[[1]]$s), c("tSNE_1", "tSNE_2"))
pt_values <- setNames(slingPseudotime(sling_out)[, 1], rownames(df_tsne))
df_tsne$Pseudotime <- pt_values

df_tsne_plot <- df_tsne[order(df_tsne$Pseudotime, na.last = FALSE), ]
p_traj <- ggplot(df_tsne_plot, aes(x = tSNE_1, y = tSNE_2)) +
  ggrastr::rasterise(geom_point(aes(color = Pseudotime), size = 0.5, alpha = 0.7), dpi = 600) +
  geom_path(data = curve_data, aes(x = tSNE_1, y = tSNE_2), color = "black", linewidth = 0.8,
            arrow = arrow(type = "closed", length = unit(0.08, "inches"))) +
  scale_color_viridis_c(option = "plasma", name = "Pseudotime", na.value = "gray85") +
  labs(title = "", x = "tSNE_1", y = "tSNE_2") + theme_classic(base_size = 7) + theme_7pt
ggsave(file.path(outdir, "Figure_4d_Trajectory.pdf"), p_traj,
       width = 3, height = 2.5, device = pdf_dev)

df_pt <- data.frame(Cell = rownames(df_tsne), Cluster = sc_merged$seurat_clusters, Pseudotime = pt_values) %>%
  dplyr::filter(is.finite(Pseudotime))
cluster_order <- df_pt %>%
  dplyr::group_by(Cluster) %>%
  dplyr::summarise(Median_PT = median(Pseudotime), .groups = "drop") %>%
  dplyr::arrange(Median_PT) %>%
  dplyr::pull(Cluster)
df_pt$Cluster <- factor(df_pt$Cluster, levels = cluster_order)

p_pt_vln <- ggplot(df_pt, aes(x = Cluster, y = Pseudotime, fill = Cluster)) +
  geom_violin(scale = "width", linewidth = 0.3, alpha = 0.8, color = "black", trim = TRUE, adjust = 2) +
  geom_boxplot(width = 0.15, outlier.shape = NA, color = "black", linewidth = 0.3, fill = "white") +
  labs(title = "Pseudotime Density across Clusters", x = "", y = "Inferred Pseudotime") +
  theme_classic(base_size = 7) + theme_7pt + theme(legend.position = "none")
ggsave(file.path(outdir, "Figure_4e_Violin.pdf"), p_pt_vln,
       width = 5, height = 2.5, device = pdf_dev)

# ==========================================================
# 4. Figure 4f–g: 差异分析 + iGSEA + BarDot（封装复用）
# ==========================================================
iGSEA_preranked <- function(gene_list, geneset, Param = 1, method = "twoweight",
                            gs.size.threshold.min = 5, gs.size.threshold.max = 1000,
                            cor.size.threshold = 2, reverse.sign = FALSE, droptie = FALSE) {
  gene_list <- gene_list[!duplicated(names(gene_list))]
  cor <- as.numeric(gene_list); gene.labels <- names(gene_list)
  keep <- is.finite(cor) & !is.na(gene.labels)
  cor <- cor[keep]; gene.labels <- gene.labels[keep]
  if (reverse.sign) cor <- -cor
  
  gs <- lapply(geneset, function(x) intersect(unique(unlist(strsplit(x, "\\t"))), gene.labels))
  gs_len <- vapply(gs, length, integer(1))
  gs <- gs[gs_len >= gs.size.threshold.min & gs_len <= gs.size.threshold.max]
  
  Ng <- length(gs); gs.names <- names(gs)
  pos.cor <- cor[cor > 0]; neg.cor <- cor[cor < 0]
  label.pos <- gene.labels[cor > 0]; label.neg <- gene.labels[cor < 0]
  
  pos.p <- neg.p <- pos.ES <- neg.ES <- pos.ES.norm <- neg.ES.norm <- rep(NA_real_, Ng)
  for (i in seq_len(Ng)) {
    idx_all <- unique(na.omit(match(gs[[i]], gene.labels)))
    gcor <- cor[idx_all]
    
    pos.sub <- gcor[gcor > 0]
    if (length(pos.sub) >= cor.size.threshold) {
      idx <- na.omit(match(gene.labels[idx_all][gcor > 0], label.pos))
      res <- ks.test.weight.effective(pos.sub, pos.cor[-idx], method = method, Param = Param, alternative = "greater", droptie = droptie)
      pos.p[i] <- res$p.value; pos.ES[i] <- res$ES; pos.ES.norm[i] <- res$ES.norm
    }
    neg.sub <- gcor[gcor < 0]
    if (length(neg.sub) >= cor.size.threshold) {
      idx <- na.omit(match(gene.labels[idx_all][gcor < 0], label.neg))
      res <- ks.test.weight.effective(neg.sub, neg.cor[-idx], method = method, Param = Param, alternative = "less", droptie = droptie)
      neg.p[i] <- res$p.value; neg.ES[i] <- res$ES; neg.ES.norm[i] <- res$ES.norm
    }
  }
  
  report.pos <- data.frame(GS = gs.names, pos.ES = pos.ES, p.vals = pos.p, pos.ES.norm = pos.ES.norm)
  report.neg <- data.frame(GS = gs.names, neg.ES = neg.ES, p.vals = neg.p, neg.ES.norm = neg.ES.norm)
  sign.p <- ifelse(is.na(pos.p) & is.na(neg.p), NA,
                   ifelse(is.na(pos.p), -1, ifelse(is.na(neg.p), 1, ifelse(pos.p < neg.p, 1, -1))))
  
  r1 <- report.pos[which(sign.p == 1), ]; r2 <- report.neg[which(sign.p == -1), ]
  list(report1 = r1[order(r1$p.vals), ], report2 = r2[order(r2$p.vals), ])
}

run_contrast_bardot <- function(seurat_obj, cells_keep, target_flag, title_bar,
                                out_pdf, out_height, assay_name) {
  sub_obj <- subset(seurat_obj, cells = cells_keep)
  sub_obj$Contrast_Group <- ifelse(target_flag, "Target", "Control")
  set.seed(123)
  sub_obj$PseudoRep <- paste0(sub_obj$Contrast_Group, ".Rep", sample(1:3, ncol(sub_obj), replace = TRUE))
  Idents(sub_obj) <- "PseudoRep"
  
  pb_counts <- as.matrix(AggregateExpression(sub_obj, assays = "RNA", return.seurat = FALSE)$RNA)
  pb_meta <- data.frame(Sample = colnames(pb_counts),
                        Group = factor(gsub("\\.Rep.*", "", colnames(pb_counts)), levels = c("Control", "Target")))
  design <- model.matrix(~ Group, data = pb_meta)
  fit <- glmFit(estimateDisp(calcNormFactors(DGEList(counts = pb_counts, samples = pb_meta)), design), design)
  de <- topTags(glmLRT(fit, coef = "GroupTarget"), n = Inf)$table
  ranks <- sort(setNames(-log10(pmax(de$PValue, 1e-300)) * sign(de$logFC), rownames(de)), decreasing = TRUE)
  igsea_res <- iGSEA_preranked(ranks, hallmark_list, method = "twoweight")
  
  df_plot <- data.frame()
  if (nrow(igsea_res$report1) > 0) {
    r1 <- igsea_res$report1[igsea_res$report1$p.vals < 0.05, ]
    if (nrow(r1) > 0) {
      r1$NES <- abs(r1$pos.ES / r1$pos.ES.norm)
      df_plot <- rbind(df_plot, head(r1[order(-r1$NES), c("GS", "NES", "p.vals")], 5))
    }
  }
  if (nrow(igsea_res$report2) > 0) {
    r2 <- igsea_res$report2[igsea_res$report2$p.vals < 0.05, ]
    if (nrow(r2) > 0) {
      r2$NES <- -abs(r2$neg.ES / r2$neg.ES.norm)
      df_plot <- rbind(df_plot, head(r2[order(r2$NES), c("GS", "NES", "p.vals")], 5))
    }
  }
  
  df_plot <- df_plot[order(df_plot$NES), ]
  df_plot$Clean_GS <- factor(gsub("HALLMARK_", "", df_plot$GS), levels = unique(gsub("HALLMARK_", "", df_plot$GS)))
  df_plot$logP <- -log10(df_plot$p.vals + 1e-10)
  
  gs_sel <- setNames(hallmark_list[df_plot$GS], df_plot$Clean_GS)
  DefaultAssay(seurat_obj) <- "RNA"
  seurat_obj <- AddModuleScore_UCell(seurat_obj, features = gs_sel, name = paste0("_", assay_name), ncores = 8)
  z_mat <- t(scale(seurat_obj@meta.data[, paste0(names(gs_sel), "_", assay_name)]))
  rownames(z_mat) <- gsub("_", "-", names(gs_sel))
  seurat_obj[[assay_name]] <- CreateAssayObject(data = z_mat)
  Idents(seurat_obj) <- factor(seurat_obj$Group, levels = c("PT", "PS1D", "PS3D", "PS7D"))
  
  p_bar <- ggplot(df_plot, aes(x = NES, y = Clean_GS, fill = logP)) +
    geom_col(width = 0.75, color = "black", linewidth = 0.3) +
    geom_vline(xintercept = 0, color = "black", linewidth = 0.6) +
    scale_fill_distiller(palette = "Spectral", direction = -1, name = expression(-log[10](p))) +
    labs(x = "Normalized Enrichment Score (NES)", y = NULL, title = title_bar) +
    theme_classic(base_size = 7) + theme_7pt + theme(legend.position = "right")
  
  df_dot <- DotPlot(seurat_obj, features = rownames(z_mat), assay = assay_name, scale = FALSE)$data
  df_dot$Clean_GS <- factor(setNames(as.character(df_plot$Clean_GS), rownames(z_mat))[as.character(df_dot$features.plot)],
                            levels = levels(df_plot$Clean_GS))
  p_dot <- ggplot(df_dot, aes(x = id, y = Clean_GS)) +
    geom_point(aes(size = pct.exp, color = avg.exp.scaled)) +
    scale_color_gradientn(colors = blue_grey_red_cols, limits = c(-1.5, 1.5), breaks = c(-1, 0, 1), oob = scales::squish) +
    scale_size_continuous(limits = c(0, 100), breaks = c(25, 50, 75), range = c(0, 5)) +
    labs(x = NULL, y = "Time Points", title = "Pathway Dynamics across Time",
         size = "Percent Expressed", color = "Average Expression") +
    theme_classic(base_size = 7) + theme_7pt + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
  
  ggsave(file.path(outdir, out_pdf), p_bar + p_dot + plot_layout(widths = c(1, 1.2)),
         width = 8, height = out_height, device = pdf_dev)
  list(df_plot = df_plot, igsea_res = igsea_res)
}

md <- sc_merged@meta.data
md$CellID <- rownames(md)

# 图 4f: Cluster 6 vs Cluster 4
cells_f <- md$CellID[md$seurat_clusters %in% c(4, 6)]
res_f <- run_contrast_bardot(
  sc_merged, cells_f, md[cells_f, "seurat_clusters"] == 6,
  "Evolutionary Extremes\n(Cluster 6 vs Cluster 4)",
  "Figure_4f_BarDot.pdf", 3.0, "UCellZD"
)

# 图 4g: Cluster 2 (PS3D) vs Cluster 9 (PS7D)
cells_g <- md$CellID[(md$seurat_clusters == 2 & md$Group == "PS3D") | (md$seurat_clusters == 9 & md$Group == "PS7D")]
res_g <- run_contrast_bardot(
  sc_merged, cells_g, md[cells_g, "seurat_clusters"] == 2,
  "(Cluster 2 PS3D vs Cluster 9 PS7D)",
  "Figure_4g_BarDot.pdf", 2.5, "UCellZH"
)

# ==========================================================
# 5. 全局 UCell Z-score 与全局拟时序平滑热图 (Figure 4f–g)
# ==========================================================
valid_cells <- intersect(names(pt_values)[is.finite(pt_values)], colnames(sc_merged))
pt_global <- pt_values[valid_cells]
pt_global <- (pt_global - min(pt_global)) / (max(pt_global) - min(pt_global))

pathways_f <- na.omit(unique(as.character(res_f$df_plot$Clean_GS)))
pathways_g <- na.omit(unique(as.character(res_g$df_plot$Clean_GS)))
all_pathways <- unique(c(pathways_f, pathways_g))

gs_list_all <- setNames(hallmark_list[paste0("HALLMARK_", all_pathways)], all_pathways)
gs_list_all <- gs_list_all[!vapply(gs_list_all, is.null, logical(1))]
all_pathways <- names(gs_list_all)

DefaultAssay(sc_merged) <- "RNA"
sc_merged <- AddModuleScore_UCell(sc_merged, features = gs_list_all, name = "_UCell_Global", ncores = 8)

pt_grid <- seq(0, 1, length.out = 100)
smooth_matrix <- matrix(NA_real_, nrow = length(all_pathways), ncol = 100, dimnames = list(all_pathways, NULL))

for (pw in all_pathways) {
  z_col <- paste0(pw, "_UCell_Z")
  sc_merged@meta.data[[z_col]] <- as.numeric(scale(sc_merged@meta.data[[paste0(pw, "_UCell_Global")]]))
  df_s <- data.frame(Pseudotime = pt_global, Score = sc_merged@meta.data[names(pt_global), z_col])
  df_s <- df_s[is.finite(df_s$Pseudotime) & is.finite(df_s$Score), ]
  fit <- loess(Score ~ Pseudotime, data = df_s, span = 0.75, degree = 1, control = loess.control(surface = "direct"))
  smooth_matrix[pw, ] <- predict(fit, newdata = data.frame(Pseudotime = pt_grid))
}
smooth_matrix[] <- pmax(-1, pmin(1, smooth_matrix))

plot_global_heatmap <- function(pathways, filename, width = 3.5, height = 3.5) {
  pathways <- rev(pathways[pathways %in% rownames(smooth_matrix)])
  ht <- Heatmap(
    smooth_matrix[pathways, , drop = FALSE],
    name = "UCell Z-score",
    col = colorRamp2(c(-1, 0, 1), blue_grey_red_cols),
    use_raster = TRUE, raster_quality = 5, raster_resize_mat = FALSE,
    rect_gp = gpar(col = NA), cluster_rows = FALSE, cluster_columns = FALSE,
    show_row_dend = FALSE, show_column_dend = FALSE,
    show_row_names = FALSE, show_column_names = FALSE,
    column_title = NULL, row_title = NULL, border = FALSE,
    show_heatmap_legend = TRUE,
    heatmap_legend_param = list(
      title = NULL, at = c(-1, 0, 1), labels = c("-1", "0", "1"),
      labels_gp = gpar(fontsize = 7, fontfamily = "Arial", col = "black"),
      legend_height = unit(2, "cm")
    )
  )
  pdf_dev(file.path(outdir, filename), width = width, height = height, family = "Arial")
  draw(ht)
  dev.off()
}

plot_global_heatmap(pathways_f, "Figure_4f_Global_Pseudotime.pdf")
plot_global_heatmap(pathways_g, "Figure_4g_Global_Pseudotime.pdf")

# ==========================================================
# 6. 补充图 S1 (QC) & S2A (横向 Marker 热图)
# ==========================================================
p_qc <- VlnPlot(sc_merged, features = c("nFeature_RNA", "nCount_RNA", "mitoRatio"),
                group.by = "Group", pt.size = 0, ncol = 3,
                col = c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3")) &
  theme_classic(base_size = 7) & theme_7pt &
  theme(axis.title.x = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(outdir, "Figure_S1_QC_VlnPlot_7pt.pdf"), p_qc, width = 6, height = 2.5, device = pdf_dev)

Idents(sc_merged) <- "seurat_clusters"
all_markers <- FindAllMarkers(sc_merged, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
top5_markers <- all_markers %>%
  dplyr::group_by(cluster) %>%
  dplyr::slice_max(avg_log2FC, n = 5, with_ties = FALSE) %>%
  dplyr::distinct(gene, .keep_all = TRUE)

Idents(sc_merged) <- "Group"
set.seed(123)
sc_hm <- subset(sc_merged, downsample = 150)
sc_hm <- ScaleData(sc_hm, features = top5_markers$gene)
mat_t <- t(GetAssayData(sc_hm, assay = "RNA", layer = "scale.data")[top5_markers$gene, ])

cell_groups <- factor(sc_hm$Group, levels = c("PT", "PS1D", "PS3D", "PS7D"))
gene_clusters <- factor(paste0("Cluster ", top5_markers$cluster),
                        levels = paste0("Cluster ", sort(unique(as.numeric(as.character(top5_markers$cluster))))))
font_7pt <- gpar(fontsize = 7, fontfamily = "Arial", col = "black")
cluster_colors <- setNames(hue_pal()(length(levels(gene_clusters))), levels(gene_clusters))

ht_s2 <- Heatmap(
  mat_t, name = "Scaled\nExpr", col = colorRamp2(c(-2, 0, 2), c("#2166AC", "white", "#B2182B")),
  row_split = cell_groups, cluster_rows = FALSE, show_row_names = FALSE,
  row_title_rot = 0, row_title_gp = font_7pt,
  column_split = gene_clusters, cluster_columns = FALSE, show_column_names = TRUE,
  column_names_gp = gpar(fontsize = 5, fontfamily = "Arial", fontface = "italic", col = "black"),
  column_names_rot = 90, column_title_gp = font_7pt,
  bottom_annotation = HeatmapAnnotation(
    Marker_For = gene_clusters, col = list(Marker_For = cluster_colors),
    show_annotation_name = FALSE,
    annotation_legend_param = list(title = "Gene Marker For", title_gp = font_7pt, labels_gp = font_7pt,
                                   grid_width = unit(2, "mm"), grid_height = unit(2, "mm"))
  ),
  use_raster = TRUE, raster_quality = 5,
  heatmap_legend_param = list(title_gp = font_7pt, labels_gp = font_7pt, legend_height = unit(2, "cm"), grid_width = unit(2, "mm"))
)
pdf_dev(file.path(outdir, "Figure_S2A_Transposed_Heatmap_7pt.pdf"), width = 8.5, height = 4, family = "Arial")
draw(ht_s2)
dev.off()

# ==========================================================
# 7. 13 个通路 t-SNE FeaturePlot（14pt 纯黑不加粗 + 栅格化散点）
# ==========================================================
for (pw in all_pathways) {
  z_col <- paste0(pw, "_UCell_Z")
  p <- FeaturePlot(
    sc_merged, features = z_col, reduction = "tsne",
    order = TRUE, pt.size = 0.6, stroke = 0, raster = FALSE
  ) +
    scale_color_gradientn(
      colors = blue_grey_red_cols,
      limits = c(-1, 1), oob = scales::squish, na.value = "lightgrey"
    ) +
    labs(title = pw, x = "tSNE_1", y = "tSNE_2", color = "Z-score") +
    guides(colour = guide_colorbar(
      title.position = "top",
      barheight = grid::unit(2.5, "cm"),
      barwidth  = grid::unit(0.4, "cm"),
      ticks = FALSE
    )) +
    theme_classic(base_size = 7, base_family = "Arial") +
    theme_14pt
  
  ggsave(
    file.path(outdir, paste0("FeaturePlot_tSNE_", pw, ".pdf")),
    rasterise(p, layers = "Point", dpi = 600),
    width = 4.5, height = 4.0, device = pdf_dev
  )
}

cat("✅ 精简版全流程脚本运行完毕。\n")








# 1. 总基因数与细胞数
cat("=== 1. Dataset Dimensions ===\n")
cat("Genes:", nrow(sc_merged), "| Cells:", ncol(sc_merged), "\n\n")

# 2. 关键簇 (6, 4, 2, 9) 的细胞数与各组占比
cat("=== 2. Key Cluster Compositions ===\n")
key_clusters <- c("6", "4", "2", "9")
comp_tbl <- sc_merged@meta.data %>%
  dplyr::filter(as.character(seurat_clusters) %in% key_clusters) %>%
  dplyr::count(seurat_clusters, Group, name = "Count") %>%
  dplyr::group_by(seurat_clusters) %>%
  dplyr::mutate(Total = sum(Count), Pct = round(100 * Count / Total, 1)) %>%
  dplyr::ungroup()
print(as.data.frame(comp_tbl))
cat("\n")

# 3. 关键簇的拟时序中位数
cat("=== 3. Median Pseudotime ===\n")
pt_summary <- data.frame(
  Cluster = as.character(sc_merged$seurat_clusters),
  PT = pt_values[colnames(sc_merged)]
) %>%
  dplyr::filter(Cluster %in% key_clusters, is.finite(PT)) %>%
  dplyr::group_by(Cluster) %>%
  dplyr::summarise(Median_PT = round(median(PT), 2), IQR_PT = round(IQR(PT), 2), .groups = "drop")
print(as.data.frame(pt_summary))
cat("\n")

# 4 & 5. 提取两组对比的显著通路数及 NES / P 值
print_igsea_summary <- function(igsea_obj, label) {
  cat(sprintf("=== %s ===\n", label))
  r1 <- igsea_obj$report1 %>% dplyr::filter(!is.na(p.vals) & p.vals < 0.05) %>%
    dplyr::mutate(NES = abs(pos.ES / pos.ES.norm), Dir = "Pos") %>%
    dplyr::arrange(dplyr::desc(NES)) %>% dplyr::select(GS, Dir, NES, p.vals)
  r2 <- igsea_obj$report2 %>% dplyr::filter(!is.na(p.vals) & p.vals < 0.05) %>%
    dplyr::mutate(NES = -abs(neg.ES / neg.ES.norm), Dir = "Neg") %>%
    dplyr::arrange(NES) %>% dplyr::select(GS, Dir, NES, p.vals)
  cat(sprintf("Total sig (P < 0.05): %d Pos, %d Neg\n", nrow(r1), nrow(r2)))
  print(rbind(head(r1, 5), head(r2, 5)))
  cat("\n")
}

ig_f <- if (exists("res_f")) res_f$igsea_res else igsea_res_D
ig_g <- if (exists("res_g")) res_g$igsea_res else igsea_res_H

print_igsea_summary(ig_f, "4. SupData1: Cluster 6 vs Cluster 4")
print_igsea_summary(ig_g, "5. SupData2: Cluster 2 (PS3D) vs Cluster 9 (PS7D)")













export_sig_table <- function(igsea_obj, out_csv, p_cutoff = 0.05) {
  r1 <- igsea_obj$report1 %>%
    dplyr::mutate(
      Direction = "Positive",
      ES        = pos.ES,
      ES_norm   = pos.ES.norm,
      NES       = abs(pos.ES / pos.ES.norm)
    ) %>%
    dplyr::select(Pathway = GS, Direction, ES, ES_norm, NES, P_value = p.vals)
  
  r2 <- igsea_obj$report2 %>%
    dplyr::mutate(
      Direction = "Negative",
      ES        = -abs(neg.ES),
      ES_norm   = neg.ES.norm,
      NES       = -abs(neg.ES / neg.ES.norm)
    ) %>%
    dplyr::select(Pathway = GS, Direction, ES, ES_norm, NES, P_value = p.vals)
  
  df_sig <- dplyr::bind_rows(r1, r2) %>%
    dplyr::mutate(FDR = p.adjust(P_value, method = "BH")) %>%
    dplyr::filter(!is.na(P_value) & P_value < p_cutoff) %>%
    dplyr::arrange(dplyr::desc(NES))
  
  write.csv(df_sig, file = out_csv, row.names = FALSE)
  cat(sprintf("已导出 %s（%d 条显著通路）\n", out_csv, nrow(df_sig)))
}

ig_f <- if (exists("res_f")) res_f$igsea_res else igsea_res_D
ig_g <- if (exists("res_g")) res_g$igsea_res else igsea_res_H

export_sig_table(ig_f, "TableS1.csv")
export_sig_table(ig_g, "TableS2.csv")


