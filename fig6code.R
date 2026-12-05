
# ==========================================================
# Figure 6 (a-i) & Supplementary Figure S2 (a-c)
# Reproducible analysis & plotting script (v2)
# ==========================================================
suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggpubr)
  library(ggrepel)
  library(ggrastr)
  library(edgeR)
  library(UCell)
  library(msigdbr)
  library(randomForest)
  library(iGSEA)
})

# ==========================================================
# 0. Paths, iGSEA_preranked fallback, data & 14pt theme
# ==========================================================
rds_path <- "E:/deskup/igsea/data/tp53/GSE282725_RAW/results_author_like/03_integrated_no17_annotated_final.rds"
outdir   <- "E:/deskup/igsea/results/figures/figure6"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

if (.Platform$OS.type == "windows") windowsFonts(Arial = windowsFont("Arial"))
pdf_dev <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf

theme_14pt <- theme_classic(base_size = 14, base_family = "Arial") +
  theme(
    text              = element_text(family = "Arial", size = 14, color = "black", face = "plain"),
    plot.title        = element_text(family = "Arial", size = 14, color = "black", face = "plain", hjust = 0.5),
    axis.title        = element_text(family = "Arial", size = 14, color = "black", face = "plain"),
    axis.text         = element_text(family = "Arial", size = 14, color = "black", face = "plain"),
    axis.line         = element_line(colour = "black", linewidth = 0.5),
    axis.ticks        = element_line(colour = "black", linewidth = 0.5),
    legend.title      = element_text(family = "Arial", size = 14, color = "black", face = "plain"),
    legend.text       = element_text(family = "Arial", size = 14, color = "black", face = "plain"),
    legend.background = element_rect(fill = scales::alpha("white", 0.75), color = NA),
    plot.margin       = ggplot2::margin(5, 5, 5, 5)
  )

# Standalone fallback in case iGSEA_preranked is not already loaded in workspace
if (!exists("iGSEA_preranked")) {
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
        res <- ks.test.weight.effective(pos.sub, pos.cor[-idx], method = method, Param = Param,
                                        alternative = "greater", droptie = droptie)
        pos.p[i] <- res$p.value; pos.ES[i] <- res$ES; pos.ES.norm[i] <- res$ES.norm
      }
      neg.sub <- gcor[gcor < 0]
      if (length(neg.sub) >= cor.size.threshold) {
        idx <- na.omit(match(gene.labels[idx_all][gcor < 0], label.neg))
        res <- ks.test.weight.effective(neg.sub, neg.cor[-idx], method = method, Param = Param,
                                        alternative = "less", droptie = droptie)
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
}

# Load Seurat object
seurat_obj <- readRDS(rds_path)
DefaultAssay(seurat_obj) <- "RNA"

# Reuse existing hallmark_list in workspace if present (matching fig6.R behavior);
# otherwise load mouse Hallmark gene sets via msigdbr
if (!exists("hallmark_list")) {
  m_df <- msigdbr(species = "Mus musculus", category = "H")
  hallmark_list <- lapply(split(m_df$gene_symbol, m_df$gs_name), unique)
  message("[Info] Loaded hallmark_list via msigdbr (species='Mus musculus', category='H'): ",
          length(hallmark_list), " pathways")
} else {
  message("[Info] Reusing existing hallmark_list from workspace: ",
          length(hallmark_list), " pathways")
}

celltype_levels <- c("Luminal", "Basal", "SV", "Stroma", "Monocytes", "Macrophage", "B cells", "T/NK cells")
seurat_obj$celltype_manual <- factor(seurat_obj$celltype_manual, levels = celltype_levels)

sample_cols <- c(P12 = "#8491B4", PF12 = "#3C5488", P18 = "#F39B7F", PF18 = "#E64B35", XP = "#91D1C2", XPF = "#00A087")
cell_cols   <- c("Luminal" = "#E64B35", "Basal" = "#4DBBD5", "SV" = "#00A087", "Stroma" = "#3C5488",
                 "Monocytes" = "#F39B7F", "Macrophage" = "#8491B4", "B cells" = "#91D1C2", "T/NK cells" = "#DC0000")

# ==========================================================
# 1. Figure 6a-c: Global UMAP & paired cell composition
# Note: DimPlot(shuffle = TRUE) internally calls set.seed(1) in Seurat,
# so downstream stochastic steps explicitly reset their own seed.
# ==========================================================
p_a <- DimPlot(seurat_obj, reduction = "umap_no17", group.by = "celltype_manual",
               pt.size = 0.35, stroke = 0, shuffle = TRUE) +
  scale_color_manual(values = cell_cols) +
  labs(title = "Cell Types", x = "UMAP_1", y = "UMAP_2") + theme_14pt
ggsave(file.path(outdir, "Figure6A_UMAP_CellType.pdf"),
       rasterise(p_a, layers = "Point", dpi = 600), width = 5.5, height = 4.5, device = pdf_dev)

p_b <- DimPlot(seurat_obj, reduction = "umap_no17", group.by = "sample",
               pt.size = 0.35, stroke = 0, shuffle = TRUE) +
  scale_color_manual(values = sample_cols) +
  labs(title = "Samples", x = "UMAP_1", y = "UMAP_2") + theme_14pt
ggsave(file.path(outdir, "Figure6B_UMAP_Sample.pdf"),
       rasterise(p_b, layers = "Point", dpi = 600), width = 5.2, height = 4.5, device = pdf_dev)

x_pos_map <- c("P12" = 1.0, "PF12" = 2.0, "P18" = 3.35, "PF18" = 4.35, "XP" = 5.7, "XPF" = 6.7)
bar_w <- 0.65

ratio_df <- seurat_obj@meta.data %>%
  dplyr::count(sample, celltype_manual, name = "Count") %>%
  dplyr::group_by(sample) %>%
  dplyr::mutate(Proportion = Count / sum(Count)) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(sample = factor(sample, levels = names(sample_cols)),
                x = x_pos_map[as.character(sample)]) %>%
  dplyr::arrange(sample, celltype_manual) %>%
  dplyr::group_by(sample) %>%
  dplyr::mutate(ymax = 1 - cumsum(dplyr::lag(Proportion, default = 0)), ymin = ymax - Proportion) %>%
  dplyr::ungroup()

link_base <- data.frame(from = c("P12", "P18", "XP"), to = c("PF12", "PF18", "XPF")) %>%
  tidyr::crossing(celltype_manual = factor(c("Luminal", "Basal"), levels = celltype_levels)) %>%
  dplyr::left_join(dplyr::select(ratio_df, sample, celltype_manual, x_from = x, ymin_from = ymin, ymax_from = ymax),
                   by = c("from" = "sample", "celltype_manual")) %>%
  dplyr::left_join(dplyr::select(ratio_df, sample, celltype_manual, x_to = x, ymin_to = ymin, ymax_to = ymax),
                   by = c("to" = "sample", "celltype_manual")) %>%
  dplyr::mutate(x_left = x_from + bar_w / 2, x_right = x_to - bar_w / 2,
                pair_id = paste(from, to, celltype_manual, sep = "_"))

ribbon_df <- dplyr::bind_rows(
  dplyr::transmute(link_base, pair_id, celltype_manual, x = x_left,  y = ymin_from, pt = 1),
  dplyr::transmute(link_base, pair_id, celltype_manual, x = x_right, y = ymin_to,   pt = 2),
  dplyr::transmute(link_base, pair_id, celltype_manual, x = x_right, y = ymax_to,   pt = 3),
  dplyr::transmute(link_base, pair_id, celltype_manual, x = x_left,  y = ymax_from, pt = 4)
) %>% dplyr::arrange(pair_id, pt)

line_df <- dplyr::bind_rows(
  dplyr::transmute(link_base, x = x_left, xend = x_right, y = ymax_from, yend = ymax_to),
  dplyr::transmute(link_base, x = x_left, xend = x_right, y = ymin_from, yend = ymin_to)
) %>% dplyr::distinct()

p_c <- ggplot() +
  geom_polygon(data = ribbon_df, aes(x, y, group = pair_id, fill = celltype_manual),
               alpha = 0.22, color = NA, show.legend = FALSE) +
  geom_segment(data = line_df, aes(x = x, xend = xend, y = y, yend = yend),
               color = "black", linetype = "dashed", linewidth = 0.45) +
  geom_rect(data = ratio_df, aes(xmin = x - bar_w / 2, xmax = x + bar_w / 2,
                                 ymin = ymin, ymax = ymax, fill = celltype_manual),
            color = "black", linewidth = 0.35) +
  scale_fill_manual(values = cell_cols, name = "Cell Type") +
  scale_x_continuous(breaks = unname(x_pos_map), labels = names(x_pos_map), expand = expansion(add = 0.45)) +
  scale_y_continuous(breaks = seq(0, 1, 0.25), labels = sprintf("%.2f", seq(0, 1, 0.25)), expand = c(0, 0)) +
  labs(x = NULL, y = "Fraction of cells") + theme_14pt +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(outdir, "Figure6C_CellRatio_paired.pdf"), p_c, width = 6.5, height = 4.5, device = pdf_dev)

# ==========================================================
# 2. Supplementary Figure S2a: Canonical marker DotPlot
# ==========================================================
marker_genes <- c("Epcam", "Krt8", "Krt5", "Trp63", "Krt6a", "Pate4",
                  "Lum", "S100a8", "Lyz2", "Ms4a1", "Cd3e", "Nkg7")
rna_genes <- rownames(seurat_obj[["RNA"]])
markers   <- rna_genes[match(toupper(marker_genes), toupper(rna_genes), nomatch = 0)]

p_dot <- DotPlot(seurat_obj, features = markers, group.by = "celltype_manual",
                 assay = "RNA", scale = TRUE, dot.scale = 6) +
  scale_color_gradientn(colors = c("#2166AC", "#F7F7F7", "#B2182B"), name = "Average\nExpression") +
  scale_size(range = c(0, 6), name = "Percent\nExpressed") +
  labs(x = NULL, y = NULL) + theme_14pt +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
ggsave(file.path(outdir, "FigureS_a_CellType_Marker_DotPlot.pdf"), p_dot, width = 9.5, height = 5.0, device = pdf_dev)

# ==========================================================
# 3. Luminal/Basal subset (excluding XP) & Figure 6d (iGSEA)
# ==========================================================
epi_obj <- subset(seurat_obj, subset = celltype_manual %in% c("Luminal", "Basal") & !grepl("XP", sample))
DefaultAssay(epi_obj) <- "RNA"

run_epi_igsea <- function(obj, gs_list, seed_val) {
  set.seed(seed_val)
  obj$Contrast_Group <- ifelse(obj$celltype_manual == "Basal", "Target", "Control")
  obj$PseudoRep <- paste0(obj$Contrast_Group, ".Rep", sample(1:3, ncol(obj), replace = TRUE))
  Idents(obj) <- "PseudoRep"
  
  pb_counts <- AggregateExpression(obj, assays = "RNA", return.seurat = FALSE)$RNA
  pb_meta   <- data.frame(
    Sample = colnames(pb_counts),
    Group  = factor(sub("\\.Rep.*", "", colnames(pb_counts)), levels = c("Control", "Target"))
  )
  design <- model.matrix(~ Group, data = pb_meta)
  fit    <- glmFit(estimateDisp(calcNormFactors(DGEList(counts = pb_counts, samples = pb_meta)), design), design)
  de     <- topTags(glmLRT(fit, coef = "GroupTarget"), n = Inf)$table
  
  gene_ranks <- sort(setNames(-log10(pmax(de$PValue, 1e-300)) * sign(de$logFC), rownames(de)), decreasing = TRUE)
  igsea_res  <- iGSEA_preranked(gene_ranks, gs_list, method = "twoweight", reverse.sign = FALSE)
  
  r1 <- if (!is.null(igsea_res$report1) && nrow(igsea_res$report1)) {
    dplyr::transmute(igsea_res$report1, Pathway = GS, Direction = "Positive",
                     ES = pos.ES, ES_norm = pos.ES.norm, NES = abs(pos.ES / pos.ES.norm), P_value = p.vals)
  } else NULL
  r2 <- if (!is.null(igsea_res$report2) && nrow(igsea_res$report2)) {
    dplyr::transmute(igsea_res$report2, Pathway = GS, Direction = "Negative",
                     ES = -abs(neg.ES), ES_norm = neg.ES.norm, NES = -abs(neg.ES / neg.ES.norm), P_value = p.vals)
  } else NULL
  
  df_all <- dplyr::bind_rows(r1, r2) %>% dplyr::mutate(FDR = p.adjust(P_value, method = "BH"))
  list(gene_ranks = gene_ranks, igsea_res = igsea_res, df_all = df_all)
}

# Explicit set.seed(123) right before PseudoRep sampling (prevents DimPlot(shuffle=TRUE) from overwriting seed)
epi_igsea <- run_epi_igsea(epi_obj, hallmark_list, seed_val = 123)
gene_ranks   <- epi_igsea$gene_ranks
igsea_res    <- epi_igsea$igsea_res
df_igsea_all <- epi_igsea$df_all

df_table_s4 <- df_igsea_all %>%
  dplyr::filter(!is.na(P_value) & P_value < 0.05) %>%
  dplyr::arrange(dplyr::desc(NES))
write.csv(df_table_s4, file.path(outdir, "TableS4.csv"), row.names = FALSE)

path_df <- dplyr::bind_rows(
  df_table_s4 %>% dplyr::filter(Direction == "Positive") %>% head(5),
  df_table_s4 %>% dplyr::filter(Direction == "Negative") %>% tail(5)
) %>% dplyr::mutate(Pathway_Clean = factor(sub("HALLMARK_", "", Pathway),
                                           levels = sub("HALLMARK_", "", Pathway[order(NES)])))

p_d <- ggplot(path_df, aes(NES, Pathway_Clean, fill = -log10(P_value))) +
  geom_col(width = 0.75, color = "black", linewidth = 0.3) +
  geom_vline(xintercept = 0, linewidth = 0.5) +
  scale_fill_distiller(palette = "Spectral", direction = -1, name = expression(-log[10](p))) +
  labs(title = "Basal vs Luminal", x = "Normalized Enrichment Score (NES)", y = NULL) + theme_14pt
ggsave(file.path(outdir, "Figure6D_iGSEA_Pathways.pdf"), p_d, width = 7.5, height = 5.0, device = pdf_dev)

# ==========================================================
# 4. Figure 6e (UCell violins) & Supplementary Figure S2b
# ==========================================================
gene_sets <- list(
  Luminal_Classic = c("Foxa1", "Ar", "Krt8", "Krt18", "Cd24a"),
  Basal_Classic   = c("Trp63", "Krt5", "Krt14", "Lgals7"),
  EMT_Pathway     = hallmark_list[["HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"]]
)
epi_obj <- AddModuleScore_UCell(epi_obj, features = gene_sets, name = "_UCell", ncores = 8)

group_cols  <- c(Luminal_P = "#D95F0E", Luminal_PF = "#CB181D", Basal_P = "#2B8CBE", Basal_PF = "#4A1486")
comparisons <- list(c("Luminal_P", "Luminal_PF"), c("Basal_P", "Basal_PF"))

df_vln <- data.frame(
  Foxa1   = as.numeric(scale(FetchData(epi_obj, vars = "Foxa1", layer = "data")[, 1])),
  Luminal = as.numeric(scale(epi_obj$Luminal_Classic_UCell)),
  Basal   = as.numeric(scale(epi_obj$Basal_Classic_UCell)),
  EMT     = as.numeric(scale(epi_obj$EMT_Pathway_UCell)),
  Group   = factor(paste(epi_obj$celltype_manual, ifelse(grepl("PF", epi_obj$sample), "PF", "P"), sep = "_"),
                   levels = names(group_cols))
)

for (feat in c("Foxa1", "Luminal", "Basal", "EMT")) {
  p_e <- ggplot(df_vln, aes(Group, .data[[feat]], fill = Group)) +
    geom_violin(trim = TRUE, scale = "width", alpha = 0.9, color = NA) +
    geom_boxplot(width = 0.08, fill = "white", outlier.shape = NA, linewidth = 0.3) +
    stat_compare_means(comparisons = comparisons, method = "wilcox.test", label = "p.signif", size = 4.5) +
    scale_fill_manual(values = group_cols) +
    labs(x = NULL, y = paste0(feat, " Score")) + theme_14pt +
    theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave(file.path(outdir, paste0("Figure6E_", feat, "_Violin.pdf")), p_e, width = 5.0, height = 3.8, device = pdf_dev)
}

plot_high_contrast_fp <- function(obj, feature, title, color_lab, out_pdf) {
  p <- FeaturePlot(obj, features = feature, reduction = "umap_no17",
                   order = TRUE, pt.size = 0.6, stroke = 0, raster = FALSE) +
    scale_color_gradientn(colors = c("lightgrey", "#FCAE91", "#FB6A4A", "#DE2D26", "#A50F15"), na.value = "lightgrey") +
    labs(title = title, x = "UMAP_1", y = "UMAP_2", color = color_lab) +
    guides(colour = guide_colorbar(title.position = "top", barheight = grid::unit(2.5, "cm"),
                                   barwidth = grid::unit(0.4, "cm"), ticks = FALSE)) + theme_14pt
  ggsave(out_pdf, rasterise(p, layers = "Point", dpi = 600), width = 4.5, height = 4.0, device = pdf_dev)
}

supp_b_feats <- c("Foxa1" = "Foxa1 Expression", "Luminal_Classic_UCell" = "Luminal Score",
                  "Basal_Classic_UCell" = "Basal Score", "EMT_Pathway_UCell" = "EMT Score")
supp_b_labs  <- c("Foxa1" = "Expr", "Luminal_Classic_UCell" = "Score",
                  "Basal_Classic_UCell" = "Score", "EMT_Pathway_UCell" = "Score")
for (f in names(supp_b_feats)) {
  plot_high_contrast_fp(epi_obj, f, supp_b_feats[[f]], supp_b_labs[[f]],
                        file.path(outdir, paste0("FigureS_b_FeaturePlot_", f, ".pdf")))
}

# ==========================================================
# 5. Figure 6f: iGSEA EMT running enrichment curve (Top 10)
# ==========================================================
emt_name  <- "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"
emt_genes <- unique(hallmark_list[[emt_name]])
emt_row   <- df_igsea_all %>% dplyr::filter(Pathway == emt_name) %>% head(1)

ranks <- gene_ranks[!duplicated(names(gene_ranks))]
ranks <- ranks[is.finite(ranks) & nzchar(names(ranks)) & ranks > 0]
x <- sort(ranks[names(ranks) %in% emt_genes], decreasing = TRUE)
y <- sort(ranks[!names(ranks) %in% emt_genes], decreasing = TRUE)
w <- c(x, y); ord <- order(w, decreasing = TRUE); hit <- ord <= length(x)
inc <- numeric(length(w)); inc[hit] <- abs(x) / sum(abs(x)); inc[!hit] <- -abs(y) / sum(abs(y))
res <- cumsum(inc)

curve_df <- data.frame(Rank = seq_along(res), RES = res, Gene = names(w)[ord], Is_EMT = hit, Score = as.numeric(w[ord]))
peak     <- which.max(res)
label_df <- curve_df %>% dplyr::filter(Rank <= peak, Is_EMT) %>% dplyr::arrange(dplyr::desc(abs(Score))) %>% head(10)

p_f <- ggplot(curve_df, aes(Rank, RES)) +
  geom_area(fill = "#D73027", alpha = 0.12) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey60", linewidth = 0.4) +
  geom_line(color = "#D73027", linewidth = 0.8) +
  geom_rug(data = dplyr::filter(curve_df, Is_EMT), sides = "b", color = "#D73027", alpha = 0.55, linewidth = 0.25) +
  geom_vline(xintercept = peak, linetype = "dashed", color = "grey40", linewidth = 0.4) +
  geom_point(data = label_df, color = "#D73027", size = 2.0) +
  geom_text_repel(data = label_df, aes(label = Gene), size = 4.5, family = "Arial", color = "black", max.overlaps = Inf, seed = 123) +
  annotate("label", x = Inf, y = Inf, label = sprintf("iGSEA NES = %.2f\nP-value = %.2e", emt_row$NES, emt_row$P_value),
           hjust = 1.05, vjust = 1.1, size = 4.5, family = "Arial", fill = "white", linewidth = 0.3) +
  labs(title = "Epithelial-Mesenchymal Transition", x = "Rank within positively scored genes",
       y = "iGSEA weighted running score (RES)") + theme_14pt
ggsave(file.path(outdir, "Figure6F_iGSEA_EMT_Curve.pdf"), p_f, width = 6.0, height = 4.8, device = pdf_dev)

# ==========================================================
# 6. Figure 6g-h: Random forest EMT gene importance & correlation
# ==========================================================
if (!"Transition_Score" %in% colnames(epi_obj@meta.data)) {
  epi_obj$Transition_Score <- as.numeric(scale(epi_obj$Basal_Classic_UCell)) -
    as.numeric(scale(epi_obj$Luminal_Classic_UCell))
}
md <- epi_obj@meta.data

expr <- GetAssayData(epi_obj, assay = "RNA", layer = "data")
emt_features <- unique(rownames(expr)[na.omit(match(toupper(emt_genes), toupper(rownames(expr))))])

if (!exists("luminal_genes") || !exists("basal_genes")) {
  Idents(seurat_obj) <- "celltype_manual"
  top50 <- FindAllMarkers(seurat_obj, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25) %>%
    dplyr::group_by(cluster) %>% dplyr::slice_max(avg_log2FC, n = 50, with_ties = FALSE)
  luminal_genes <- dplyr::filter(top50, cluster == "Luminal") %>% dplyr::pull(gene)
  basal_genes   <- dplyr::filter(top50, cluster == "Basal") %>% dplyr::pull(gene)
}
emt_features <- setdiff(emt_features, c(luminal_genes, basal_genes))

X <- as.data.frame(t(as.matrix(expr[emt_features, rownames(md), drop = FALSE])), check.names = FALSE)
y <- md$Transition_Score; sid <- as.character(md$sample)
keep <- is.finite(y) & !is.na(sid) & complete.cases(X)
X <- X[keep, , drop = FALSE]; y <- y[keep]; sid <- sid[keep]

center_sample <- function(z, grp) z - ave(z, grp, FUN = function(v) mean(v, na.rm = TRUE))
Xc <- as.data.frame(lapply(X, center_sample, grp = sid), check.names = FALSE)
yc <- center_sample(y, sid)

set.seed(123)
rf_fit <- randomForest(x = Xc, y = yc, ntree = 1500, mtry = max(1, floor(sqrt(ncol(Xc)))), nodesize = 5, importance = TRUE)
imp    <- importance(rf_fit, type = 1, scale = FALSE)
rf_top10 <- data.frame(Gene = rownames(imp), RF_Importance = as.numeric(imp[, 1])) %>%
  dplyr::arrange(dplyr::desc(RF_Importance)) %>% head(10) %>%
  dplyr::mutate(Pearson_r = vapply(Gene, function(g) cor(Xc[[g]], yc, use = "complete.obs"), numeric(1)))

p_g <- ggplot(rf_top10, aes(reorder(Gene, RF_Importance), RF_Importance, fill = Pearson_r)) +
  geom_col(width = 0.72, color = "black", linewidth = 0.3) + coord_flip() +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-1, 1), name = "Pearson r") +
  labs(title = "EMT Gene Importance", x = NULL, y = "%IncMSE") + theme_14pt
ggsave(file.path(outdir, "Figure6G_EMT_RF_Importance.pdf"), p_g, width = 5.0, height = 4.5, device = pdf_dev)

common_genes <- intersect(label_df$Gene, rf_top10$Gene)

df_h <- data.frame(Transition = epi_obj$Transition_Score, EMT = epi_obj$EMT_Pathway_UCell,
                   CellType = epi_obj$celltype_manual) %>% dplyr::filter(is.finite(Transition), is.finite(EMT))
cor_h <- cor.test(df_h$Transition, df_h$EMT, method = "pearson")

p_h <- ggplot(df_h, aes(Transition, EMT, color = CellType)) +
  ggrastr::geom_point_rast(size = 0.5, alpha = 0.45, raster.dpi = 600) +
  geom_smooth(method = "lm", se = FALSE, color = "black", linewidth = 0.9) +
  scale_color_manual(values = c(Luminal = "#4DBBD5", Basal = "#E64B35"), name = NULL) +
  annotate("label", x = Inf, y = Inf,
           label = sprintf("Pearson r = %.3f\n%s", cor_h$estimate, ifelse(cor_h$p.value < 0.001, "P < 0.001", sprintf("P = %.3g", cor_h$p.value))),
           hjust = 1.05, vjust = 1.1, size = 4.5, family = "Arial", fill = "white", linewidth = 0.3) +
  labs(title = "EMT Activity Along Luminal-to-Basal Transition",
       x = "Luminal-to-Basal Transition Score", y = "EMT Activity (UCell)") + theme_14pt
ggsave(file.path(outdir, "Figure6H_Transition_vs_EMT.pdf"), p_h, width = 5.5, height = 4.5, device = pdf_dev)

# ==========================================================
# 7. Figure 6i (4 core EMT genes) & Supplementary Figure S2c
# ==========================================================
target_genes <- c("Tpm2", "Sparc", "Htra1", "Matn2")
valid_genes  <- rownames(epi_obj[["RNA"]])[match(toupper(target_genes), toupper(rownames(epi_obj[["RNA"]])), nomatch = 0)]

for (g in valid_genes) {
  plot_high_contrast_fp(epi_obj, g, g, "Expr", file.path(outdir, paste0("Figure6I_FeaturePlot_", g, ".pdf")))
}

expr_4 <- FetchData(epi_obj, vars = valid_genes, layer = "data")
df_vln_4 <- cbind(expr_4, Group = df_vln$Group)

for (g in valid_genes) {
  y_max <- max(df_vln_4[[g]], na.rm = TRUE)
  p_sc <- ggplot(df_vln_4, aes(Group, .data[[g]], fill = Group)) +
    geom_violin(trim = TRUE, scale = "width", alpha = 0.9, color = NA) +
    geom_boxplot(width = 0.08, fill = "white", outlier.shape = NA, linewidth = 0.3) +
    stat_compare_means(comparisons = comparisons, method = "wilcox.test", label = "p.signif", size = 4.5) +
    scale_fill_manual(values = group_cols) +
    coord_cartesian(clip = "off") + ylim(0, y_max * 1.25) +
    labs(x = NULL, y = paste0(g, " Expression")) + theme_14pt +
    theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave(file.path(outdir, paste0("FigureS_c_Gene_Violin_", g, ".pdf")), p_sc, width = 5.0, height = 3.6, device = pdf_dev)
}

# ==========================================================
# 8. Print numerical summary & verify against Fig. 6d / 6f
# ==========================================================
cat("\n=== 1. Global Dataset Dimensions & Luminal/Basal Proportions ===\n")
cat("Total Genes:", nrow(seurat_obj), "| Total Cells:", ncol(seurat_obj), "\n")
print(ratio_df %>% dplyr::filter(celltype_manual %in% c("Luminal", "Basal")) %>%
        dplyr::mutate(Pct = round(100 * Proportion, 1)) %>%
        dplyr::select(sample, celltype_manual, Count, Pct) %>% as.data.frame())

cat("\n=== 2. Epi Subset & iGSEA Summary (TableS4, seed=123 right before PseudoRep) ===\n")
print(table(epi_obj$celltype_manual, ifelse(grepl("PF", epi_obj$sample), "PF", "P")))
cat(sprintf("Total sig (P < 0.05): %d Pos, %d Neg\n",
            sum(df_table_s4$Direction == "Positive"), sum(df_table_s4$Direction == "Negative")))
print(path_df %>% dplyr::select(Pathway, Direction, NES, P_value, FDR) %>% as.data.frame())

cat("\n=== 3. EMT Verification vs Original Fig. 6f (NES = 3.83, P = 1.01e-05) ===\n")
cat(sprintf("Current run (seed=123): EMT NES = %.2f | P = %.2e\n", emt_row$NES, emt_row$P_value))
cat("Leading-edge Top10:", paste(label_df$Gene, collapse = ", "), "\n")
cat("Overlap with RF Top10:", paste(common_genes, collapse = ", "), "\n")
print(rf_top10)

# Read-only diagnostic check if seed=123 did not match 3.83 (e.g. if original fig6.R used seed=1212 or MH collection)
if (abs(emt_row$NES - 3.83) > 0.02) {
  cat("\n--- [Diagnostic] Testing alternate seed (1212) and msigdbr MH collection (read-only) ---\n")
  alt_1212 <- run_epi_igsea(epi_obj, hallmark_list, seed_val = 1212)$df_all
  e1212 <- alt_1212 %>% dplyr::filter(Pathway == emt_name) %>% head(1)
  cat(sprintf("Alt seed=1212 (H):  EMT NES = %.2f | P = %.2e\n", e1212$NES, e1212$P_value))
  
  mh_list <- tryCatch({
    mh_df <- msigdbr(species = "Mus musculus", collection = "MH")
    lapply(split(mh_df$gene_symbol, mh_df$gs_name), unique)
  }, error = function(e) NULL)
  if (!is.null(mh_list) && length(mh_list) > 0) {
    alt_mh <- run_epi_igsea(epi_obj, mh_list, seed_val = 123)$df_all
    emh <- alt_mh %>% dplyr::filter(Pathway == emt_name) %>% head(1)
    cat(sprintf("Alt seed=123  (MH): EMT NES = %.2f | P = %.2e\n", emh$NES, emh$P_value))
  }
}

cat("\n=== 4. Panel E Wilcoxon Tests ===\n")
for (feat in c("Foxa1", "Luminal", "Basal", "EMT")) {
  for (cmp in comparisons) {
    w_res <- wilcox.test(df_vln[[feat]][df_vln$Group == cmp[1]], df_vln[[feat]][df_vln$Group == cmp[2]])
    cat(sprintf("%-8s | %-10s vs %-10s | P = %.2e\n", feat, cmp[1], cmp[2], w_res$p.value))
  }
}

cat("\n=== 5. Panel H: Transition_Score vs EMT Correlation ===\n")
cat(sprintf("n = %d | Pearson r = %.4f | P = %.2e\n", nrow(df_h), cor_h$estimate, cor_h$p.value))

cat("\n=== 6. Supp Fig S2c: 4 Core EMT Genes Wilcoxon Tests ===\n")
for (g in valid_genes) {
  for (cmp in comparisons) {
    w_res <- wilcox.test(df_vln_4[[g]][df_vln_4$Group == cmp[1]], df_vln_4[[g]][df_vln_4$Group == cmp[2]])
    cat(sprintf("%-6s | %-10s vs %-10s | P = %.2e\n", g, cmp[1], cmp[2], w_res$p.value))
  }
}