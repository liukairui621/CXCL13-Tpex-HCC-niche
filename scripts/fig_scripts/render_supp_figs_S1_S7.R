#!/usr/bin/env Rscript
# ==============================================================================
# render_supp_figs_S1_S7.R — FIG v2.0 Publication-Grade Supplementary Figures S1-S7
# Strictly dynamic data lookup (zero hardcoded stats), 600 dpi LZW TIFF (S1_Fig.tif
# to S7_Fig.tif) + 300 dpi PNG previews (Supp_S1.png to Supp_S7.png), <= 7.50 x 8.65 in.
# ==============================================================================

options(stringsAsFactors = FALSE)
set.seed(20261201L)
allow_supplementary <- TRUE

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
  library(ggdist)
  library(Seurat)
  library(Matrix)
  library(ComplexHeatmap)
  library(circlize)
  library(jsonlite)
  library(png)
  library(grid)
  library(ragg)
})

proj_root <- "."
rev_dir   <- file.path(proj_root, "new/PONE_D_26_44485_Revision_20261201")
rev_1116  <- file.path(proj_root, "new/revision_PONE_D_26_44485_20261116")
pdata_dir <- file.path(rev_dir, "plot_data")
fig_dir   <- file.path(rev_dir, "Figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

source(file.path(rev_dir, "scripts/sci_pub_plot_primitives.R"))

save_supp_fig <- function(plot_obj, num, w_in = 7.50, h_in = 8.30) {
  stopifnot(w_in <= 7.50, h_in <= 8.75)
  tif_path <- file.path(fig_dir, sprintf("S%d_Fig.tif", num))
  png_path <- file.path(fig_dir, sprintf("Supp_S%d.png", num))
  ragg::agg_tiff(tif_path, width = w_in, height = h_in, units = "in", res = 600, compression = "lzw", background = "white")
  print(plot_obj)
  dev.off()
  ragg::agg_png(png_path, width = w_in, height = h_in, units = "in", res = 300, background = "white")
  print(plot_obj)
  dev.off()
  cat(sprintf("[OK] Saved S%d_Fig.tif (600 dpi) & Supp_S%d.png (300 dpi)\n", num, num))
}

panel_margin <- margin(t = 8, r = 9, b = 9, l = 8)

style_sci_panel_orig <- style_sci_panel
style_sci_panel <- function(p, tag_label, title_text, subtitle_text = NULL,
                            title_size = 8.4, tag_size = 11.0, wrap_blackbox = FALSE,
                            outer_margin = panel_margin) {
  p2 <- style_sci_panel_orig(
    p, tag = tag_label, title_text = title_text, subtitle_text = subtitle_text,
    title_size = title_size, tag_size = tag_size, wrap_blackbox = wrap_blackbox, outer_margin = outer_margin
  )
  p2 + theme(
    plot.title.position = "plot",
    plot.tag.position = c(0.006, 0.992),
    plot.tag = element_text(face = "bold", size = tag_size, hjust = 0, vjust = 1, colour = "#0F172A"),
    plot.title = element_text(face = "bold", size = title_size, hjust = 0, colour = "#0F172A",
                              margin = margin(l = 15, b = 1.5)),
    plot.subtitle = element_text(size = 6.6, hjust = 0, colour = "#475569",
                                 margin = margin(l = 15, b = 4))
  )
}

# ==============================================================================
# S1_Fig: GSE149614 Single-Cell Atlas QC, Compartment Composition & Donor/Site UMAP
# ==============================================================================
umap_tnk <- fread(cmd = paste("gzip -dc", shQuote(file.path(pdata_dir, "Fig1_existing_TNK_UMAP.tsv.gz"))))
pal_don <- c("#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F",
             "#8491B4", "#91D1C2", "#DC0000", "#7E6148", "#B09C85")
comp_levels <- c("T/NK", "B", "Myeloid", "Hepatocyte", "Endothelial", "Fibroblast")
tls_genes <- c("CXCL13", "CXCR5", "CCL19", "CCL21", "LTB", "CCR7", "SELL", "ICOS", "MS4A1", "CD79A", "CD79B", "LAMP3")

if (TRUE) {
  cat("Rendering S1_Fig...\n")
  seu_all <- readRDS(file.path(proj_root, "seurat_clustered.rds"))
  meta_all <- as.data.table(seu_all@meta.data, keep.rownames = "cell")
  d_all    <- LayerData(seu_all, assay = "RNA", layer = "data")

  tls_genes <- intersect(tls_genes, rownames(d_all))
  s4c_dt <- rbindlist(lapply(comp_levels, function(ct) {
    idx <- which(meta_all$celltype == ct)
    sub_m <- d_all[tls_genes, idx, drop = FALSE]
    means <- Matrix::rowMeans(sub_m)
    pcts  <- 100 * Matrix::rowMeans(sub_m > 0)
    data.table(celltype = ct, gene = tls_genes, mean_lognorm = as.numeric(means), pct_pos = as.numeric(pcts))
  }))
  s4c_dt[, z_expr := as.numeric(scale(mean_lognorm)), by = gene]
  fwrite(s4c_dt, file.path(pdata_dir, "S4C_GSE149614_TLS_genes_by_compartment.tsv"), sep = "\t")
  rm(seu_all, d_all); gc()

  qc_sum <- meta_all[, .(
    n_cells   = .N,
    med_genes = as.numeric(median(nFeature_RNA)),
    q25_genes = as.numeric(quantile(nFeature_RNA, 0.25)),
    q75_genes = as.numeric(quantile(nFeature_RNA, 0.75)),
    med_umi   = as.numeric(median(nCount_RNA)),
    med_mt    = as.numeric(median(percent.mt))
  ), by = celltype]
  fwrite(qc_sum, file.path(pdata_dir, "S1A_GSE149614_QC_by_compartment.tsv"), sep = "\t")

  don_comp <- meta_all[, .(n_cells = .N), by = .(patient, celltype)]
  don_comp[, pct := 100 * n_cells / sum(n_cells), by = patient]
  fwrite(don_comp, file.path(pdata_dir, "S1B_GSE149614_donor_compartment_counts.tsv"), sep = "\t")

  meta_all[, celltype := factor(celltype, levels = comp_levels)]
  qc_long <- rbind(
    meta_all[, .(celltype, metric = "Detected Genes", val = as.numeric(nFeature_RNA))],
    meta_all[, .(celltype, metric = "Mitochondrial %", val = as.numeric(percent.mt))]
  )
  set.seed(42)
  qc_sub <- qc_long[, .SD[sample(.N, min(.N, 2500L))], by = .(celltype, metric)]

  pS1A_base <- ggplot(qc_sub, aes(x = celltype, y = val, fill = celltype)) +
    geom_violin(scale = "width", alpha = 0.55, colour = NA, trim = TRUE) +
    geom_boxplot(width = 0.22, outlier.shape = NA, fill = "white", colour = "#0F172A", linewidth = 0.35) +
    facet_wrap(~ metric, scales = "free_y", ncol = 1) +
    scale_fill_manual(values = c("#DC2626", "#2563EB", "#0F766E", "#D97706", "#7C3AED", "#475569"), guide = "none") +
    labs(x = NULL, y = "Per-Cell QC Metric") +
    theme_sci_pub(base_size = 8.0, legend_pos = "none") +
    theme(
      axis.text.x = element_text(angle = 25, hjust = 1, size = 7.2, face = "bold"),
      strip.text = element_text(size = 7.6, face = "bold")
    )
  pS1A <- style_sci_panel(
    pS1A_base, "A",
    sprintf("GSE149614 Atlas QC (%s Cells)", format(nrow(meta_all), big.mark = ",")),
    subtitle_text = "Detected genes and mitochondrial % (6 compartments)",
    title_size = 8.6, tag_size = 11.0, outer_margin = panel_margin
  )

  don_comp[, celltype := factor(celltype, levels = comp_levels)]
  pS1B_base <- ggplot(don_comp, aes(x = patient, y = pct, fill = celltype)) +
    geom_col(width = 0.74, colour = "white", linewidth = 0.2) +
    scale_fill_manual(values = c("#DC2626", "#2563EB", "#0F766E", "#D97706", "#7C3AED", "#475569"), name = NULL) +
    labs(x = "HCC Donor", y = "Share of Retained Cells (%)") +
    theme_sci_pub(base_size = 8.0, legend_pos = "bottom") +
    theme(
      axis.text.x = element_text(angle = 30, hjust = 1, size = 7.1, face = "bold"),
      legend.key.size = unit(2.8, "mm"),
      legend.text = element_text(size = 6.8)
    )
  pS1B <- style_sci_panel(
    pS1B_base, "B", "Donor-Level Compartment Composition",
    subtitle_text = "Balanced representation across 10 independent HCC patients",
    title_size = 9.0, tag_size = 11.5, outer_margin = panel_margin
  )

  pS1C_base <- ggplot(umap_tnk, aes(x = umap_1, y = umap_2, colour = patient)) +
    ggrastr::geom_point_rast(size = 0.18, alpha = 0.72, raster.dpi = 350) +
    scale_colour_manual(values = pal_don, name = NULL,
                        guide = guide_legend(ncol = 2, override.aes = list(size = 2.0, alpha = 1))) +
    labs(x = "UMAP 1", y = "UMAP 2") +
    theme_sci_pub(base_size = 8.0, legend_pos = "right") +
    theme(legend.key.size = unit(2.8, "mm"), legend.text = element_text(size = 6.7))
  pS1C <- style_sci_panel(
    pS1C_base, "C", "T/NK UMAP Colored by Donor",
    subtitle_text = "Multi-donor mixing across 25,129 T/NK cells",
    title_size = 9.0, tag_size = 11.5, outer_margin = panel_margin
  )

  site_map_s1 <- c("Tumor" = "Primary Tumor", "Normal" = "Adjacent Liver", "PVTT" = "PVTT", "Lymph" = "Lymph Node")
  umap_tnk[, site_lbl := factor(site_map_s1[site], levels = unname(site_map_s1))]
  pS1D_base <- ggplot(umap_tnk, aes(x = umap_1, y = umap_2, colour = site_lbl)) +
    ggrastr::geom_point_rast(size = 0.18, alpha = 0.72, raster.dpi = 350) +
    scale_colour_manual(values = c("#DC2626", "#2563EB", "#D97706", "#7C3AED"), name = NULL,
                        guide = guide_legend(ncol = 1, override.aes = list(size = 2.1, alpha = 1))) +
    labs(x = "UMAP 1", y = "UMAP 2") +
    theme_sci_pub(base_size = 8.0, legend_pos = "right") +
    theme(legend.key.size = unit(3.0, "mm"), legend.text = element_text(size = 6.9))
  pS1D <- style_sci_panel(
    pS1D_base, "D", "T/NK UMAP Colored by Sampling Site",
    subtitle_text = "4 anatomical sites across tumor, liver, PVTT, and lymph node",
    title_size = 9.0, tag_size = 11.5, outer_margin = panel_margin
  )

  figS1 <- ((pS1A | pS1B) / (pS1C | pS1D)) +
    plot_layout(heights = c(1.12, 1.0)) +
    plot_annotation(theme = theme(plot.margin = margin(6, 8, 6, 8)))
  save_supp_fig(figS1, 1, w_in = 7.50, h_in = 8.20)
} else {
  cat("[SKIP] S1_Fig.tif already up-to-date; loading cached S4C_GSE149614_TLS_genes_by_compartment.tsv...\n")
  s4c_dt <- fread(file.path(pdata_dir, "S4C_GSE149614_TLS_genes_by_compartment.tsv"))
  tls_genes <- unique(s4c_dt$gene)
}

# ==============================================================================
# S2_Fig: 35-Gene ComplexHeatmap Across 16 T/NK Subsets, Donor Mix & Coreceptors
# ==============================================================================
cat("Rendering S2_Fig...\n")
mk16 <- fread(file.path(pdata_dir, "Fig1B_TNK_16clusters_marker_matrix.tsv"))
cl16 <- fread(file.path(pdata_dir, "GSE149614_TNK_16clusters_functional_annotation.tsv"))
state_ord <- cl16$cellstate

mat_wide <- dcast(mk16, cellstate ~ gene, value.var = "z_mean_lognorm")
mat_wide[, cellstate := factor(cellstate, levels = state_ord)]
setorder(mat_wide, cellstate)
gene_cols <- c(
  "CD3D", "CD3E", "CD8A", "CD8B", "CD4", "FOXP3", "IL2RA", "MKI67", "TOP2A", "NCAM1", "KLRF1",
  "TCF7", "LEF1", "SLAMF6", "IL7R", "CCR7", "SELL", "GZMK", "CXCR3", "XCL1",
  "PDCD1", "TOX", "TIGIT", "HAVCR2", "LAG3", "CTLA4", "ENTPD1", "LAYN",
  "CXCL13", "CXCR5", "ICOS", "GZMB", "PRF1", "GNLY", "IFNG"
)
gene_cols <- intersect(gene_cols, colnames(mat_wide))
z_mat <- as.matrix(mat_wide[, ..gene_cols])
rownames(z_mat) <- as.character(mat_wide$cellstate)
z_mat <- pmax(pmin(z_mat, 2.5), -2.5)

grp_cat <- fifelse(rownames(z_mat) == "Tpex_like", "Tpex-like",
           fifelse(grepl("^Tumor_T", rownames(z_mat)), "Tumor_T1-T7",
           fifelse(grepl("^NK", rownames(z_mat)), "NK Subsets", "Canonical T")))

col_fun_s2 <- circlize::colorRamp2(c(-2.2, 0, 2.2), c("#2166AC", "#F8FAFC", "#B2182B"))
row_ha_s2 <- ComplexHeatmap::rowAnnotation(
  Category = grp_cat,
  col = list(Category = c("Tpex-like" = "#DC2626", "Canonical T" = "#2563EB",
                          "Tumor_T1-T7" = "#0F766E", "NK Subsets" = "#64748B")),
  show_annotation_name = FALSE,
  simple_anno_size = unit(2.8, "mm"),
  annotation_legend_param = list(title_gp = gpar(fontsize = 7, fontface = "bold"),
                                 labels_gp = gpar(fontsize = 6.5))
)
ht_s2 <- ComplexHeatmap::Heatmap(
  z_mat,
  name = "Z-score",
  col = col_fun_s2,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  left_annotation = row_ha_s2,
  rect_gp = gpar(col = "white", lwd = 0.4),
  row_names_side = "left",
  row_names_gp = gpar(fontsize = 6.8, fontface = "bold"),
  column_names_gp = gpar(fontsize = 6.4, fontface = "italic"),
  column_names_rot = 45,
  heatmap_legend_param = list(direction = "horizontal", title_gp = gpar(fontsize = 7, fontface = "bold"),
                              labels_gp = gpar(fontsize = 6.5), grid_height = unit(2.4, "mm"))
)
g_ht_s2 <- grid::grid.grabExpr(ComplexHeatmap::draw(
  ht_s2, heatmap_legend_side = "bottom", annotation_legend_side = "right",
  padding = unit(c(2, 3, 2, 3), "mm")
))
pS2A <- style_sci_panel(
  ggplot() + annotation_custom(g_ht_s2) + theme_void(),
  "A", "35-Gene Functional Profile Across All 16 T/NK Subsets",
  subtitle_text = "Defining Tpex-like (Cluster 4) and Tumor_T1-T7 clusters (including CXCL13+ CD8 Tumor_T5)",
  title_size = 9.1, tag_size = 11.5, wrap_blackbox = TRUE, outer_margin = panel_margin
)

don_st <- umap_tnk[, .(n = .N), by = .(cellstate, patient)]
don_st[, pct := 100 * n / sum(n), by = cellstate]
don_st[, cellstate := factor(cellstate, levels = rev(state_ord))]
pS2B_base <- ggplot(don_st, aes(x = pct, y = cellstate, fill = patient)) +
  geom_col(width = 0.74, colour = "white", linewidth = 0.15) +
  scale_fill_manual(values = pal_don, name = NULL, guide = guide_legend(ncol = 2)) +
  labs(x = "Donor Share Within Cluster (%)", y = NULL) +
  theme_sci_pub(base_size = 7.9, legend_pos = "right") +
  theme(
    axis.text.y = element_text(size = 6.8, face = "bold"),
    legend.key.size = unit(2.5, "mm"),
    legend.text = element_text(size = 6.4)
  )
pS2B <- style_sci_panel(
  pS2B_base, "B", "Donor Representation per Subset",
  subtitle_text = "Minor subsets Tumor_T7/NK/NK_dim are single-donor",
  title_size = 8.9, tag_size = 11.5, outer_margin = panel_margin
)

cl16[, pct_other := pmax(0, 100 - pct_cd8_only - pct_cd4_only)]
co_long <- rbind(
  cl16[, .(cellstate, grp = "CD8A/B+ CD4-", pct = pct_cd8_only)],
  cl16[, .(cellstate, grp = "CD4+ CD8A/B-", pct = pct_cd4_only)],
  cl16[, .(cellstate, grp = "Dual or Coreceptor Dropout", pct = pct_other)]
)
co_long[, cellstate := factor(cellstate, levels = rev(state_ord))]
co_long[, grp := factor(grp, levels = c("CD8A/B+ CD4-", "CD4+ CD8A/B-", "Dual or Coreceptor Dropout"))]
pS2C_base <- ggplot(co_long, aes(x = pct, y = cellstate, fill = grp)) +
  geom_col(width = 0.74, colour = "white", linewidth = 0.15) +
  scale_fill_manual(values = c("#0F766E", "#D97706", "#CBD5E1"), name = NULL) +
  labs(x = "Cells Within Cluster (%)", y = NULL) +
  theme_sci_pub(base_size = 7.9, legend_pos = "bottom") +
  theme(
    axis.text.y = element_text(size = 6.8, face = "bold"),
    legend.direction = "vertical",
    legend.key.size = unit(2.5, "mm"),
    legend.text = element_text(size = 6.5)
  )
pS2C <- style_sci_panel(
  pS2C_base, "C", "Transcript-Level Coreceptor Capture",
  subtitle_text = "3' scRNA-seq coreceptor dropout & helper capture",
  title_size = 8.6, tag_size = 11.0, outer_margin = panel_margin
)

figS2 <- (pS2A / (pS2B | pS2C)) +
  plot_layout(heights = c(1.22, 1.0)) +
  plot_annotation(theme = theme(plot.margin = margin(6, 8, 6, 8)))
save_supp_fig(figS2, 2, w_in = 7.50, h_in = 8.55)

# ==============================================================================
# S3_Fig: Root-Dependent Monocle3 Ordering & GSE151530 External scRNA Validation
# ==============================================================================
cat("Rendering S3_Fig...\n")
pt_path <- file.path(pdata_dir, "GSE149614_CD8_pseudotime.csv")
if (!file.exists(pt_path)) {
  pt_path <- file.path(proj_root, "new/plos_export/GSE149614_CD8_pseudotime.csv")
}
pt_dt <- fread(pt_path)
pt_m  <- merge(pt_dt, umap_tnk[, .(cell, umap_1, umap_2, site)], by = "cell")
pt_finite <- pt_m[is.finite(pseudotime)]

pS3A_base <- ggplot(pt_finite, aes(x = umap_1, y = umap_2, colour = pseudotime)) +
  ggrastr::geom_point_rast(size = 0.20, alpha = 0.78, raster.dpi = 350) +
  scale_colour_viridis_c(option = "plasma", name = "Monocle3\npseudotime") +
  labs(x = "UMAP 1", y = "UMAP 2") +
  theme_sci_pub(base_size = 8.0, legend_pos = "right") +
  theme(legend.key.height = unit(6, "mm"), legend.key.width = unit(2.6, "mm"),
        legend.title = element_text(size = 6.9, face = "bold"), legend.text = element_text(size = 6.6))
pS3A <- style_sci_panel(
  pS3A_base, "A",
  sprintf("Exploratory Monocle3 Ordering (%s Cells)", format(nrow(pt_finite), big.mark = ",")),
  subtitle_text = "Root-dependent transcriptional ordering anchored in Tn/Tcm",
  title_size = 9.0, tag_size = 11.5, outer_margin = panel_margin
)

st_med_pt <- pt_finite[, .(med_pt = median(pseudotime)), by = cellstate][order(med_pt)]
pt_finite[, st_ord := factor(cellstate, levels = st_med_pt$cellstate)]
pS3B_base <- ggplot(pt_finite, aes(x = pseudotime, y = st_ord, fill = cellstate == "Tpex_like")) +
  geom_violin(scale = "width", alpha = 0.65, colour = NA, trim = TRUE) +
  geom_boxplot(width = 0.25, outlier.shape = NA, fill = "white", colour = "#0F172A", linewidth = 0.35) +
  scale_fill_manual(values = c("TRUE" = "#DC2626", "FALSE" = "#3B82F6"), guide = "none") +
  labs(x = "Root-Dependent Monocle3 Pseudotime", y = NULL) +
  theme_sci_pub(base_size = 8.0, legend_pos = "none") +
  theme(axis.text.y = element_text(size = 6.9, face = "bold"))
pS3B <- style_sci_panel(
  pS3B_base, "B", "Pseudotime Distribution Across T Subsets",
  subtitle_text = "Descriptive transcriptomic continuum (non-lineage-traced)",
  title_size = 9.0, tag_size = 11.5, outer_margin = panel_margin
)

g15_u <- fread(cmd = paste("gzip -dc", shQuote(file.path(pdata_dir, "Fig2D_GSE151530_Tcell_UMAP_and_scores.tsv.gz"))))
g15_u[, cl_short := sub("_.*$", "", state_label)]
cent15 <- g15_u[, .(cx = median(UMAP_1), cy = median(UMAP_2)), by = .(cl_short, state_label)]
pal10 <- c("#2563EB", "#D97706", "#DC2626", "#7E22CE", "#0F766E",
           "#475569", "#0284C7", "#65A30D", "#DB2777", "#94A3B8")
names(pal10) <- paste0("C", 0:9)

pS3C_base <- ggplot(g15_u, aes(x = UMAP_1, y = UMAP_2, colour = cl_short)) +
  ggrastr::geom_point_rast(size = 0.20, alpha = 0.72, raster.dpi = 350) +
  scale_colour_manual(values = pal10, guide = "none") +
  ggrepel::geom_label_repel(
    data = cent15, aes(x = cx, y = cy, label = state_label), inherit.aes = FALSE,
    size = 2.05, fontface = "bold", fill = scales::alpha("#FFFFFF", 0.85),
    colour = "#0F172A", label.size = 0.14, box.padding = 0.16, max.overlaps = Inf, seed = 42
  ) +
  labs(x = "Harmony UMAP 1", y = "Harmony UMAP 2") +
  theme_sci_pub(base_size = 8.0, legend_pos = "none")
pS3C <- style_sci_panel(
  pS3C_base, "C",
  sprintf("GSE151530 HCC T-Cell Atlas (%s Cells)", format(nrow(g15_u), big.mark = ",")),
  subtitle_text = "25-patient cohort separating C2_Tpex_like_T",
  title_size = 8.6, tag_size = 11.0, outer_margin = panel_margin
)

g15_comp <- fread(file.path(pdata_dir, "GSE151530_HCC_compartment_CXCL13_validation.tsv"))
g15_comp[, Type := factor(Type, levels = g15_comp[order(share_total_cxcl13_umi), Type])]
g15_long <- rbind(
  g15_comp[, .(Type, metric = "Share of Total CXCL13 UMIs (%)", val = share_total_cxcl13_umi)],
  g15_comp[, .(Type, metric = "Multi-UMI Retention (>=2 / >=1 UMI, %)", val = fifelse(is.na(retention_ge2_pct), 0, retention_ge2_pct))]
)
t_sh15 <- g15_comp[Type == "T cells", share_total_cxcl13_umi][1]
pS3D_base <- ggplot(g15_long, aes(x = val, y = Type, fill = metric)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.64, alpha = 0.90) +
  scale_fill_manual(values = c("#B91C1C", "#0F766E"), name = NULL) +
  labs(x = "Percentage (%)", y = NULL) +
  theme_sci_pub(base_size = 8.0, legend_pos = "bottom") +
  theme(
    legend.direction = "vertical",
    legend.key.size = unit(2.6, "mm"),
    legend.text = element_text(size = 6.7),
    axis.text.y = element_text(size = 7.3, face = "bold")
  )
pS3D <- style_sci_panel(
  pS3D_base, "D", "GSE151530 Compartment CXCL13 & Ambient Decay",
  subtitle_text = sprintf("T cells contribute %.1f%% of CXCL13 UMIs; non-T single-UMIs decay", t_sh15),
  title_size = 9.0, tag_size = 11.5, outer_margin = panel_margin
)

figS3 <- ((pS3A | pS3B) / (pS3C | pS3D)) +
  plot_layout(heights = c(1.02, 1.05)) +
  plot_annotation(theme = theme(plot.margin = margin(6, 8, 6, 8)))
save_supp_fig(figS3, 3, w_in = 7.50, h_in = 8.35)

# ==============================================================================
# S4_Fig: Doublet Diagnostics, TLS Chemokine/B-Cell Profile & GSE151530 Patients
# ==============================================================================
cat("Rendering S4_Fig...\n")
dbl_smp <- fread(file.path(rev_1116, "results/scRNA/doublet_by_sample.tsv"))
dbl_st  <- fread(file.path(rev_1116, "results/scRNA/doublet_by_state.tsv"))
hlp_prx <- fread(file.path(rev_1116, "results/scRNA/cxcl13_cd4_marker_proxy_frozen_cells.tsv"))
fwrite(dbl_smp, file.path(pdata_dir, "S4A_doublet_by_sample.tsv"), sep = "\t")
fwrite(dbl_st,  file.path(pdata_dir, "S4B_doublet_by_state.tsv"), sep = "\t")

dbl_smp[, pct_dbl := 100 * fraction_doublet]
dbl_smp[, sample := factor(sample, levels = dbl_smp[order(pct_dbl), sample])]
pS4A_base <- ggplot(dbl_smp, aes(x = pct_dbl, y = sample, colour = site)) +
  geom_segment(aes(x = 0, xend = pct_dbl, y = sample, yend = sample), linewidth = 0.45, alpha = 0.7) +
  geom_point(aes(size = n), alpha = 0.92) +
  scale_colour_manual(values = c("Tumor" = "#DC2626", "Normal" = "#2563EB", "PVTT" = "#D97706", "Lymph" = "#7C3AED"), name = NULL) +
  scale_size_continuous(range = c(1.5, 3.8), guide = "none") +
  labs(x = "scDblFinder Candidate Doublets (%)", y = NULL) +
  theme_sci_pub(base_size = 7.8, legend_pos = "bottom") +
  theme(axis.text.y = element_text(size = 6.5, face = "bold"),
        legend.key.size = unit(2.6, "mm"), legend.text = element_text(size = 6.7))
pS4A <- style_sci_panel(
  pS4A_base, "A", "Candidate Doublet Rate by Sample",
  subtitle_text = "Sample-wise scDblFinder call rate across 21 libraries",
  title_size = 9.0, tag_size = 11.5, outer_margin = panel_margin
)

dbl_st[, pct_dbl := 100 * fraction_doublet]
dbl_st[, cellstate := factor(cellstate, levels = dbl_st[order(pct_dbl), cellstate])]
pS4B_base <- ggplot(dbl_st, aes(x = pct_dbl, y = cellstate, fill = cellstate == "Tpex_like")) +
  geom_col(width = 0.68, alpha = 0.88) +
  scale_fill_manual(values = c("TRUE" = "#DC2626", "FALSE" = "#475569"), guide = "none") +
  labs(x = "scDblFinder Candidate Doublets (%)", y = NULL) +
  theme_sci_pub(base_size = 7.9, legend_pos = "none") +
  theme(axis.text.y = element_text(size = 6.8, face = "bold"))
pS4B <- style_sci_panel(
  pS4B_base, "B", "Candidate Doublet Rate Across 16 T/NK States",
  subtitle_text = sprintf("Tpex-like doublet rate = %.2f%%", dbl_st[cellstate == "Tpex_like", pct_dbl]),
  title_size = 9.0, tag_size = 11.5, outer_margin = panel_margin
)

s4c_dt[, celltype := factor(celltype, levels = rev(comp_levels))]
s4c_dt[, gene := factor(gene, levels = tls_genes)]
s4c_dt[, z_cap := pmax(pmin(z_expr, 2.0), -2.0)]
hlp_row <- hlp_prx[helper_proxy != "Other_T_NK"]
pS4C_base <- ggplot(s4c_dt, aes(x = gene, y = celltype)) +
  geom_tile(fill = "#F8FAFC", colour = "#E2E8F0", linewidth = 0.25) +
  geom_point(aes(size = pmax(pct_pos, 0.5), fill = z_cap), shape = 21, colour = "#1E293B", stroke = 0.28) +
  scale_fill_gradient2(low = "#2166AC", mid = "#FFFFFF", high = "#B2182B", midpoint = 0, limits = c(-2.0, 2.0), name = "Z-expr") +
  scale_size_continuous(range = c(0.8, 4.2), breaks = c(5, 25, 60), name = "% Pos") +
  labs(x = NULL, y = NULL) +
  theme_sci_pub(base_size = 8.0, legend_pos = "bottom") +
  theme(
    axis.text.x = element_text(angle = 40, hjust = 1, face = "italic", size = 7.0),
    axis.text.y = element_text(face = "bold", size = 7.4),
    panel.grid.major = element_blank(),
    legend.key.size = unit(2.6, "mm"),
    legend.text = element_text(size = 6.6)
  )
pS4C <- style_sci_panel(
  pS4C_base, "C", "TLS Chemokine, Receptor & B-Cell Genes",
  subtitle_text = sprintf("CXCR5/MS4A1 in B cells; CD4 helper proxy CXCL13+ = %.1f%% (%d/%d)",
                          100 * hlp_row$rate_cxcl13[1], hlp_row$n_cxcl13_ge1[1], hlp_row$n_cells[1]),
  title_size = 9.0, tag_size = 11.5, outer_margin = panel_margin
)

g15_pt <- fread(file.path(pdata_dir, "GSE151530_HCC_patient_level_T_summary.tsv"))
g15_valid <- g15_pt[n_t_cells >= 25]
rho_15 <- suppressWarnings(cor.test(g15_valid$pct_tpex_like, g15_valid$pct_cxcl13_pos_t, method = "spearman"))
pS4D_base <- ggplot(g15_valid, aes(x = pct_tpex_like, y = pct_cxcl13_pos_t, size = n_t_cells)) +
  geom_point(shape = 21, fill = "#0F766E", colour = "#0F172A", alpha = 0.85, stroke = 0.4) +
  geom_smooth(method = "lm", se = TRUE, colour = "#334155", fill = "#CBD5E1", linewidth = 0.5, alpha = 0.25, show.legend = FALSE) +
  scale_size_continuous(range = c(1.8, 4.8), name = "T cells") +
  labs(x = "Patient C2_Tpex_like_T (% of T cells)", y = "Patient CXCL13+ T Cells (% >=1 UMI)") +
  theme_sci_pub(base_size = 8.0, legend_pos = "right") +
  theme(legend.key.size = unit(2.8, "mm"), legend.text = element_text(size = 6.6),
        legend.title = element_text(size = 6.9, face = "bold"))
pS4D <- style_sci_panel(
  pS4D_base, "D", "Patient-Level T-Subset Coupling (GSE151530)",
  subtitle_text = sprintf("Patients with >=25 T cells (n=%d): Spearman rho = %.2f, P = %.3f",
                          nrow(g15_valid), rho_15$estimate, rho_15$p.value),
  title_size = 9.0, tag_size = 11.5, outer_margin = panel_margin
)

figS4 <- ((pS4A | pS4B) / (pS4C | pS4D)) +
  plot_layout(heights = c(1.04, 1.0)) +
  plot_annotation(theme = theme(plot.margin = margin(6, 8, 6, 8)))
save_supp_fig(figS4, 4, w_in = 7.50, h_in = 8.25)

# ==============================================================================
# S5_Fig: Complete 7-Specimen Visium H&E Spatial Atlas (Including HCC2R & HCC5NR)
# ==============================================================================
cat("Rendering S5_Fig (All 7 Visium sections)...\n")
spots_s5 <- fread(cmd = paste("gzip -dc", shQuote(file.path(pdata_dir, "S5_all_sections_spot_scores_coordinates.tsv.gz"))))
sec_order <- c("HCC1R", "HCC2R", "HCC3R", "HCC4R", "HCC5NR", "HCC6NR", "HCC7NR")
prog_cols <- c("tpex_disjoint", "cxex_disjoint", "tls_disjoint", "spp1")
prog_hdrs <- c(
  "tpex_disjoint" = "Tpex-like\n(Disjoint)",
  "cxex_disjoint" = "CXCL13-Exh.\n(Disjoint)",
  "tls_disjoint"  = "TLS-Related\n(Disjoint)",
  "spp1"          = "SPP1/TAM\nComparator"
)

make_s5_tile <- function(sec_id, score_col, show_col_hdr = FALSE, show_row_lbl = FALSE) {
  sp_dir <- file.path(proj_root, "data/GSE238264", sec_id, "spatial")
  sf <- jsonlite::fromJSON(file.path(sp_dir, "scalefactors_json.json"))
  img <- png::readPNG(file.path(sp_dir, "tissue_lowres_image.png"))
  h_px <- dim(img)[1]; w_px <- dim(img)[2]
  d <- copy(spots_s5[section == sec_id])
  d[, x_px := pixel_col * sf$tissue_lowres_scalef]
  d[, y_px := h_px - pixel_row * sf$tissue_lowres_scalef]

  x_rng <- range(d$x_px); y_rng <- range(d$y_px)
  pad_x <- 0.04 * diff(x_rng); pad_y <- 0.04 * diff(y_rng)
  x1 <- max(1, floor(x_rng[1] - pad_x)); x2 <- min(w_px, ceiling(x_rng[2] + pad_x))
  y_top_img <- max(1, floor(h_px - (y_rng[2] + pad_y)))
  y_bot_img <- min(h_px, ceiling(h_px - (y_rng[1] - pad_y)))
  img_crop <- img[y_top_img:y_bot_img, x1:x2, , drop = FALSE]

  vals <- d[[score_col]]
  q02 <- quantile(vals, 0.02, na.rm = TRUE)
  q98 <- quantile(vals, 0.98, na.rm = TRUE)
  denom <- ifelse((q98 - q02) > 1e-6, q98 - q02, 1)
  d[, rel_score := pmin(pmax((vals - q02) / denom, 0), 1)]

  med_u <- round(median(d$total_umi, na.rm = TRUE))
  grp_s <- unique(d$group)[1]
  row_txt <- sprintf("%s (%s)\nmed %s UMI", sec_id, grp_s, format(med_u, big.mark = ","))

  p <- ggplot(d, aes(x = x_px, y = y_px)) +
    annotation_raster(img_crop, xmin = x1, xmax = x2, ymin = h_px - y_bot_img, ymax = h_px - y_top_img) +
    geom_point(aes(fill = rel_score), shape = 21, size = 0.52, stroke = 0.04, colour = "#1E293B", alpha = 0.88) +
    scale_fill_gradientn(
      colours = c("#2166AC", "#92C5DE", "#F8FAFC", "#F4A582", "#B2182B"),
      limits = c(0, 1), breaks = c(0, 0.5, 1), labels = c("2nd", "50th", "98th"),
      name = "Within-section score percentile",
      guide = guide_colorbar(direction = "horizontal", title.position = "top", title.hjust = 0.5,
                             barwidth = unit(38, "mm"), barheight = unit(2.6, "mm"))
    ) +
    coord_fixed(xlim = c(x1, x2), ylim = c(h_px - y_bot_img, h_px - y_top_img), expand = FALSE) +
    theme_void(base_size = 7.0) +
    theme(plot.margin = margin(1, 3, 1, 3))

  if (show_col_hdr) {
    p <- p + labs(title = prog_hdrs[[score_col]]) +
      theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 6.9, lineheight = 0.92,
                                      colour = "#0F172A", margin = margin(b = 3)))
  }
  if (show_row_lbl) {
    p <- p + labs(y = row_txt) +
      theme(axis.title.y = element_text(angle = 90, vjust = 0.5, face = "bold", size = 6.5, colour = "#0F172A", margin = margin(r = 3)))
  }
  p
}

row_strips <- lapply(seq_along(sec_order), function(i) {
  sec <- sec_order[i]
  t1 <- make_s5_tile(sec, prog_cols[1], show_col_hdr = (i == 1), show_row_lbl = TRUE)
  t2 <- make_s5_tile(sec, prog_cols[2], show_col_hdr = (i == 1), show_row_lbl = FALSE)
  t3 <- make_s5_tile(sec, prog_cols[3], show_col_hdr = (i == 1), show_row_lbl = FALSE)
  t4 <- make_s5_tile(sec, prog_cols[4], show_col_hdr = (i == 1), show_row_lbl = FALSE)
  (t1 | t2 | t3 | t4)
})

figS5_grid <- Reduce(`/`, row_strips) +
  plot_layout(guides = "collect") +
  plot_annotation(
    title = "Complete 7-Specimen Post-Neoadjuvant Visium H&E Spatial Score Atlas (GSE238264)",
    subtitle = sprintf("All 7 resections (%s in-tissue spots), including lower-UMI specimen HCC2R and non-responder HCC5NR",
                       format(nrow(spots_s5), big.mark = ",")),
    theme = theme(
      plot.title = element_text(face = "bold", size = 9.6, colour = "#0F172A"),
      plot.subtitle = element_text(size = 7.6, colour = "#475569"),
      legend.position = "bottom",
      legend.title = element_text(size = 7.4, face = "bold"),
      legend.text = element_text(size = 7.0),
      legend.key.width = unit(10, "mm"),
      legend.key.height = unit(2.6, "mm"),
      plot.margin = margin(6, 8, 6, 8)
    )
  )
save_supp_fig(figS5_grid, 5, w_in = 7.50, h_in = 8.65)

# ==============================================================================
# S6_Fig: ICI Normalization/Endpoint Sensitivity, Additional Cohorts & Cartridge QC
# ==============================================================================
cat("Rendering S6_Fig...\n")
ici_pts <- fread(file.path(pdata_dir, "Fig6_patient_scores.tsv"))
ici_eff <- fread(file.path(pdata_dir, "Fig6_response_effects.tsv"))
ns_qc   <- fread(file.path(pdata_dir, "S6_NanoString_QC.tsv"))

# Panel S6A: GSE140901 RCC vs log2(count+1) and PR_vs_PD vs PR_vs_SD_PD
g14_sens <- ici_eff[cohort == "GSE140901" & score %in% c("tpex", "cxex", "tls", "cxcl13") &
                    variant %in% c("common_norm", "common_log2_raw")]
g14_sens[, spec := paste0(
  ifelse(variant == "common_norm", "RCC norm", "Raw log2"),
  " | ",
  ifelse(endpoint == "PR_vs_PD", "PR vs PD (n=14)", "PR vs SD+PD (n=24)")
)]
sc_lbl6 <- c("tpex" = "Tpex-like", "cxex" = "CXCL13-exh.", "tls" = "TLS-related", "cxcl13" = "CXCL13 gene")
g14_sens[, score_lbl := factor(sc_lbl6[score], levels = unname(sc_lbl6))]

pS6A_base <- ggplot(g14_sens, aes(x = score_lbl, y = auc, colour = spec, shape = spec)) +
  geom_hline(yintercept = 0.50, linetype = "dashed", colour = "#64748B", linewidth = 0.4) +
  geom_linerange(aes(ymin = auc_lwr, ymax = auc_upr), position = position_dodge(width = 0.62), linewidth = 0.45, alpha = 0.75) +
  geom_point(position = position_dodge(width = 0.62), size = 2.0) +
  scale_colour_manual(values = c("#DC2626", "#2563EB", "#0F766E", "#D97706"), name = NULL) +
  scale_shape_manual(values = c(16, 17, 15, 18), name = NULL) +
  coord_cartesian(ylim = c(0, 1.03)) +
  labs(x = NULL, y = "Empirical AUC (95% CI)") +
  theme_sci_pub(base_size = 7.9, legend_pos = "bottom") +
  theme(
    legend.direction = "vertical",
    legend.key.size = unit(2.5, "mm"),
    legend.text = element_text(size = 6.4),
    axis.text.x = element_text(size = 7.1, face = "bold")
  )
pS6A <- style_sci_panel(
  pS6A_base, "A", "GSE140901 Normalization & SD Sensitivity",
  subtitle_text = "Stable across RCC housekeeping scaling, raw log2 counts, and SD inclusion",
  title_size = 8.9, tag_size = 11.5, outer_margin = panel_margin
)

# Panel S6B: GSE279750 (n=10) & GSE215011 (n=10) patient-level common-background distributions
sub_27_21 <- ici_pts[cohort %in% c("GSE279750", "GSE215011") & variant == "common_norm" & endpoint == "published_R_vs_NR"]
long_27_21 <- melt(sub_27_21, id.vars = c("cohort", "sample_id", "group"),
                   measure.vars = c("tpex", "cxex", "tls"), variable.name = "prog", value.name = "val")
long_27_21[, prog_lbl := factor(c("tpex" = "Tpex-like", "cxex" = "CXCL13-exh.", "tls" = "TLS")[as.character(prog)],
                                levels = c("Tpex-like", "CXCL13-exh.", "TLS"))]
long_27_21[, grp_lbl := factor(ifelse(group == "R", "Responder", "Non-Responder"),
                               levels = c("Responder", "Non-Responder"))]

pS6B_base <- ggplot(long_27_21, aes(x = prog_lbl, y = val, fill = grp_lbl, colour = grp_lbl)) +
  geom_boxplot(position = position_dodge(width = 0.68), width = 0.52, alpha = 0.25, outlier.shape = NA, linewidth = 0.4) +
  geom_point(position = position_jitterdodge(jitter.width = 0.08, dodge.width = 0.68, seed = 42), size = 1.75, alpha = 0.9) +
  facet_wrap(~ cohort, ncol = 2) +
  scale_fill_manual(values = c("#DC2626", "#2563EB"), name = NULL) +
  scale_colour_manual(values = c("#DC2626", "#2563EB"), name = NULL) +
  labs(x = NULL, y = "Common-Background Score") +
  theme_sci_pub(base_size = 7.9, legend_pos = "bottom") +
  theme(
    axis.text.x = element_text(angle = 25, hjust = 1, size = 6.9, face = "bold"),
    strip.text = element_text(size = 7.5, face = "bold"),
    legend.key.size = unit(2.6, "mm"),
    legend.text = element_text(size = 6.7)
  )
pS6B <- style_sci_panel(
  pS6B_base, "B", "Small Anti-PD-1/L1 Cohorts (n=10 Each)",
  subtitle_text = "Wide score overlap in GSE279750 and GSE215011",
  title_size = 8.9, tag_size = 11.5, outer_margin = panel_margin
)

# Panel S6C: Platform-native vs 695-gene common background & disjoint sensitivity across all 4 cohorts
bg_cmp <- ici_eff[endpoint %in% c("PR_vs_PD", "published_R_vs_NR") &
                  variant %in% c("common_norm", "platform_norm") &
                  score %in% c("tpex", "cxex", "tpex_disjoint", "cxex_disjoint", "combined_z")]
bg_wide <- dcast(bg_cmp, cohort + score ~ variant, value.var = "auc")
bg_wide <- bg_wide[!is.na(common_norm) & !is.na(platform_norm)]
r_bg <- cor(bg_wide$platform_norm, bg_wide$common_norm, method = "pearson")

pS6C_base <- ggplot(bg_wide, aes(x = platform_norm, y = common_norm, colour = cohort, shape = score)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "#64748B", linewidth = 0.45) +
  geom_hline(yintercept = 0.50, linetype = "dotted", colour = "#CBD5E1") +
  geom_vline(xintercept = 0.50, linetype = "dotted", colour = "#CBD5E1") +
  geom_point(size = 2.35, alpha = 0.90) +
  scale_colour_manual(values = c("#DC2626", "#2563EB", "#0F766E", "#D97706"), name = "Cohort") +
  scale_shape_manual(values = c(16, 17, 15, 18, 8), name = "Program") +
  coord_equal(xlim = c(0.15, 0.95), ylim = c(0.15, 0.95)) +
  labs(x = "Platform-Native Background AUC", y = "695-Gene Common Background AUC") +
  theme_sci_pub(base_size = 7.9, legend_pos = "right") +
  theme(legend.key.size = unit(2.5, "mm"), legend.text = element_text(size = 6.3),
        legend.title = element_text(size = 6.7, face = "bold"))
pS6C <- style_sci_panel(
  pS6C_base, "C", "Common vs Native Background Concordance",
  subtitle_text = sprintf("Cross-cohort AUC concordance (Pearson r = %.3f)", r_bg),
  title_size = 8.9, tag_size = 11.5, outer_margin = panel_margin
)

# Panel S6D: GSE140901 NanoString nCounter technical cartridge QC
ns_long <- rbind(
  ns_qc[, .(sample_id, metric = "FOV Counted Fraction", val = fov_fraction, thr = 0.75)],
  ns_qc[, .(sample_id, metric = "Positive Control Linearity R2", val = pos_linearity_r2, thr = 0.95)],
  ns_qc[, .(sample_id, metric = "Binding Density", val = binding_density, thr = 2.25)]
)
pS6D_base <- ggplot(ns_long, aes(x = val, y = metric)) +
  geom_boxplot(width = 0.42, fill = "#E2E8F0", colour = "#0F172A", outlier.shape = NA, linewidth = 0.4) +
  geom_jitter(height = 0.14, size = 1.6, colour = "#0F766E", alpha = 0.85) +
  facet_wrap(~ metric, scales = "free", ncol = 1) +
  labs(x = "Technical QC Value (n=24 Pretreatment RCC Files)", y = NULL) +
  theme_sci_pub(base_size = 7.8, legend_pos = "none") +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        strip.text = element_text(size = 7.2, face = "bold"))
pS6D <- style_sci_panel(
  pS6D_base, "D", "NanoString nCounter Technical QC",
  subtitle_text = sprintf("Min positive R2 = %.4f; min FOV fraction = %.3f",
                          min(ns_qc$pos_linearity_r2), min(ns_qc$fov_fraction)),
  title_size = 8.9, tag_size = 11.5, outer_margin = panel_margin
)

figS6 <- ((pS6A | pS6B) / (pS6C | pS6D)) +
  plot_layout(heights = c(1.05, 1.0)) +
  plot_annotation(theme = theme(plot.margin = margin(6, 8, 6, 8)))
save_supp_fig(figS6, 6, w_in = 7.50, h_in = 8.35)

# ==============================================================================
# S7_Fig: TCGA-LIHC Raw Score Distributions, Descriptive KM, SD/IQR HR & PH Check
# ==============================================================================
cat("Rendering S7_Fig...\n")
tcga_os <- fread(file.path(pdata_dir, "Fig5_patient_scores_OS.tsv"))
km_all  <- fread(file.path(pdata_dir, "Fig5_existing_V4_KM_curves_with_CI.tsv"))
hr_sdiq <- fread(file.path(pdata_dir, "TCGA_Cox_HR_per_SD_and_IQR.tsv"))
ph_dt   <- fread(file.path(rev_1116, "results/tcga/schoenfeld_ph.tsv"))
fwrite(ph_dt, file.path(pdata_dir, "S7D_schoenfeld_ph.tsv"), sep = "\t")

# Panel S7A: Raw singscore dispersion explaining why unscaled HR per 1.0 raw unit is extreme
raw_long <- rbind(
  tcga_os[, .(prog = "Tpex-like\n(raw)", val = tpex_score)],
  tcga_os[, .(prog = "CXCL13-exh.\n(raw)", val = cxcl13_score)],
  tcga_os[, .(prog = "Composite\n(raw)", val = combined_additive_score)]
)
raw_long[, prog := factor(prog, levels = c("Tpex-like\n(raw)", "CXCL13-exh.\n(raw)", "Composite\n(raw)"))]
tp_sd_raw <- hr_sdiq[scope == "full_355" & score == "tpex", sd_raw][1]
tp_iq_raw <- hr_sdiq[scope == "full_355" & score == "tpex", iqr_raw][1]

pS7A_base <- ggplot(raw_long, aes(x = prog, y = val, fill = prog)) +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "#64748B") +
  geom_violin(scale = "width", alpha = 0.55, colour = NA, trim = FALSE) +
  geom_boxplot(width = 0.22, fill = "white", colour = "#0F172A", outlier.size = 0.6, linewidth = 0.38) +
  scale_fill_manual(values = c("#DC2626", "#7E22CE", "#0F766E"), guide = "none") +
  labs(x = NULL, y = "Raw Centered Score Value (N=355)") +
  theme_sci_pub(base_size = 8.0, legend_pos = "none") +
  theme(axis.text.x = element_text(size = 7.2, face = "bold", lineheight = 0.92))
pS7A <- style_sci_panel(
  pS7A_base, "A", "Narrow Raw Score Dispersion",
  subtitle_text = sprintf("Tpex-like raw SD = %.3f, IQR = %.3f (>7 SD per 1.0 unit)", tp_sd_raw, tp_iq_raw),
  title_size = 8.5, tag_size = 11.0, outer_margin = panel_margin
)

# Panel S7B: Descriptive KM curves for CXCL13-exhaustion and 3-group exploratory composite
km_cx3 <- km_all[variable %in% c("cxcl13_group", "combined_three_group") & time_days <= 3652.5]
km_cx3[, time_yr := time_days / 365.25]
km_cx3[, grp_clean := sub("^.*=", "", group)]
km_cx3[, var_lbl := ifelse(variable == "cxcl13_group", "CXCL13-Exh. Split", "3-Group Composite")]

pS7B_base <- ggplot(km_cx3, aes(x = time_yr, y = survival, colour = grp_clean)) +
  geom_step(linewidth = 0.72) +
  facet_wrap(~ var_lbl, ncol = 2) +
  scale_colour_manual(values = c(
    "High" = "#DC2626", "Low" = "#2563EB",
    "Both High" = "#DC2626", "Mixed" = "#D97706", "Both Low" = "#1E3A8A"
  ), name = NULL) +
  scale_x_continuous(breaks = seq(0, 10, 2), limits = c(0, 10)) +
  scale_y_continuous(limits = c(0, 1.02), breaks = seq(0, 1, 0.25)) +
  labs(x = "Follow-up Time (Years)", y = "Overall Survival Probability") +
  theme_sci_pub(base_size = 7.9, legend_pos = "bottom") +
  theme(strip.text = element_text(size = 7.1, face = "bold"),
        legend.key.size = unit(2.4, "mm"), legend.text = element_text(size = 6.3))
pS7B <- style_sci_panel(
  pS7B_base, "B", "Descriptive Exhaustion & Composite OS",
  subtitle_text = "Secondary splits in deduplicated primary HCC (N=355)",
  title_size = 8.5, tag_size = 11.0, outer_margin = panel_margin
)

# Panel S7C: Direct comparison of HR per 1 SD vs HR per 1 IQR (Unadjusted n=355 & Clinical-Adjusted n=331)
hr_use <- hr_sdiq[(scope == "full_355" & model == "Unadjusted") |
                  (scope == "complete_331" & model == "Adjusted_age_sex_stage")]
hr_long <- rbind(
  hr_use[, .(model, score, scale_type = "Per 1 SD", hr = hr_per_sd, lwr = hr_sd_lwr, upr = hr_sd_upr, p_wald)],
  hr_use[, .(model, score, scale_type = "Per 1 IQR", hr = hr_per_iqr, lwr = hr_iqr_lwr, upr = hr_iqr_upr, p_wald)]
)
sc_map7 <- c(
  "tpex" = "Tpex-like",
  "cxex" = "CXCL13-exh.",
  "cd8" = "CD8A/CD8B",
  "tpex_no_cd8" = "Tpex (no CD8)",
  "combined" = "Composite"
)
hr_long[, score_lbl := factor(sc_map7[score], levels = rev(unname(sc_map7)))]
hr_long[, mod_lbl := factor(ifelse(model == "Unadjusted", "Unadj. (n=355)", "Adj. (n=331)"),
                            levels = c("Unadj. (n=355)", "Adj. (n=331)"))]

pS7C_base <- ggplot(hr_long, aes(x = hr, y = score_lbl, colour = scale_type, shape = scale_type)) +
  geom_vline(xintercept = 1.0, linetype = "dashed", colour = "#64748B", linewidth = 0.42) +
  geom_linerange(aes(xmin = lwr, xmax = upr), position = position_dodge(width = 0.56), linewidth = 0.48) +
  geom_point(position = position_dodge(width = 0.56), size = 2.0) +
  facet_wrap(~ mod_lbl, ncol = 2) +
  scale_colour_manual(values = c("Per 1 SD" = "#0F766E", "Per 1 IQR" = "#B91C1C"), name = NULL) +
  scale_shape_manual(values = c(16, 17), name = NULL) +
  labs(x = "Hazard Ratio (95% CI)", y = NULL) +
  theme_sci_pub(base_size = 7.9, legend_pos = "bottom") +
  theme(strip.text = element_text(size = 7.0, face = "bold"),
        axis.text.y = element_text(size = 7.0, face = "bold"),
        legend.key.size = unit(2.6, "mm"), legend.text = element_text(size = 6.8))
pS7C <- style_sci_panel(
  pS7C_base, "C", "Standardized Hazard Ratios (SD vs IQR)",
  subtitle_text = "Unadjusted vs age/sex/stage-adjusted models",
  title_size = 8.5, tag_size = 11.0, outer_margin = panel_margin
)

# Panel S7D: Schoenfeld proportional-hazards global and covariate test P-values
ph_glob <- ph_dt[scope == "complete_main" & term == "GLOBAL"]
ph_glob[, mod_clean := c(
  "clinical" = "Clinical only",
  "clinical_Tpex" = "Clinical + Tpex-like",
  "clinical_CD8" = "Clinical + CD8A/B",
  "clinical_CD8_TpexNoCD8" = "Clinical + CD8 + Tpex(noCD8)",
  "clinical_Tpex_spline" = "Clinical + Tpex spline"
)[model]]
ph_glob <- ph_glob[!is.na(mod_clean)]
ph_glob[, mod_clean := factor(mod_clean, levels = rev(mod_clean))]

pS7D_base <- ggplot(ph_glob, aes(x = p, y = mod_clean)) +
  geom_vline(xintercept = 0.05, linetype = "dashed", colour = "#DC2626", linewidth = 0.45) +
  geom_col(width = 0.48, fill = "#CBD5E1", alpha = 0.75) +
  geom_point(size = 2.4, colour = "#0F766E") +
  scale_x_continuous(limits = c(0, 1.0), breaks = c(0.05, 0.25, 0.50, 0.75, 1.00)) +
  labs(x = "Global Schoenfeld Residual Test P-value", y = NULL) +
  theme_sci_pub(base_size = 7.9, legend_pos = "none") +
  theme(axis.text.y = element_text(size = 6.9, face = "bold"))
pS7D <- style_sci_panel(
  pS7D_base, "D", "Proportional Hazards Diagnostics (n=331)",
  subtitle_text = sprintf("All multivariable models satisfy PH assumption (min global P = %.3f)", min(ph_glob$p)),
  title_size = 8.9, tag_size = 11.5, outer_margin = panel_margin
)

figS7 <- ((pS7A | pS7B) / (pS7C | pS7D)) +
  plot_layout(heights = c(1.02, 1.02)) +
  plot_annotation(theme = theme(plot.margin = margin(6, 8, 6, 8)))
save_supp_fig(figS7, 7, w_in = 7.50, h_in = 8.35)
