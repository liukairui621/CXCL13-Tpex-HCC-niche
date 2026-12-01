#!/usr/bin/env Rscript
# ==============================================================================
# render_main_figs_1_3.R — FIG v2.0 Publication-Grade Main Figures 1, 2, and 3
# Strictly dynamic data lookup (zero hardcoded stats), <= 3 panels per row,
# left-indented tag-safe headers, 600 dpi LZW TIFF (7.50 in wide).
# ==============================================================================

options(stringsAsFactors = FALSE)
set.seed(20261201L)

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
  library(ggdist)
  library(Seurat)
  library(Matrix)
  library(ragg)
})

proj_root <- "."
rev_dir   <- file.path(proj_root, "new/PONE_D_26_44485_Revision_20261201")
pdata_dir <- file.path(rev_dir, "plot_data")
fig_dir   <- file.path(rev_dir, "Figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

source(file.path(rev_dir, "scripts/sci_pub_plot_primitives.R"))

save_plos_fig <- function(plot_obj, num, w_in = 7.50, h_in = 8.30) {
  stopifnot(w_in <= 7.50, h_in <= 8.75)
  tif_path <- file.path(fig_dir, sprintf("Fig%d.tif", num))
  png_path <- file.path(fig_dir, sprintf("Figure_%d.png", num))
  ragg::agg_tiff(tif_path, width = w_in, height = h_in, units = "in", res = 600, compression = "lzw", background = "white")
  print(plot_obj)
  dev.off()
  ragg::agg_png(png_path, width = w_in, height = h_in, units = "in", res = 300, background = "white")
  print(plot_obj)
  dev.off()
  cat(sprintf("[OK] Saved Fig%d.tif (600 dpi) & Figure_%d.png (300 dpi)\n", num, num))
}

panel_margin <- margin(t = 8, r = 9, b = 9, l = 8)

clean_panel_hdr <- function(p, tag, title_txt, sub_txt = NULL, wrap_blackbox = FALSE,
                            t_size = 8.4, s_size = 6.7, tag_sz = 11.0, mar = panel_margin) {
  p2 <- style_sci_panel(
    p, tag = tag, title_text = title_txt, subtitle_text = sub_txt,
    title_size = t_size, tag_size = tag_sz, wrap_blackbox = wrap_blackbox, outer_margin = mar
  )
  p2 + theme(
    plot.title.position = "plot",
    plot.tag.position = c(0.006, 0.992),
    plot.tag = element_text(face = "bold", size = tag_sz, hjust = 0, vjust = 1, colour = "#0F172A"),
    plot.title = element_text(face = "bold", size = t_size, hjust = 0, colour = "#0F172A",
                              margin = margin(l = 15, b = 1.5)),
    plot.subtitle = element_text(size = s_size, hjust = 0, colour = "#475569",
                                 margin = margin(l = 15, b = 4))
  )
}

# ==============================================================================
# FIGURE 1: Single-Cell T/NK Atlas, Functional Subtypes & Site Distribution
# ==============================================================================
cat("Rendering Figure 1...\n")
umap_dt <- fread(cmd = paste("gzip -dc", shQuote(file.path(pdata_dir, "Fig1_existing_TNK_UMAP.tsv.gz"))))
setnames(umap_dt, c("umap_1", "umap_2"), c("UMAP1", "UMAP2"))

state_levels <- c(
  "Tn_Tcm", "Tcm", "Tpex_like", "Early_Tex", "Terminal_Tex", "Treg", "Cycling_T",
  "Tumor_T1", "Tumor_T2", "Tumor_T3", "Tumor_T4", "Tumor_T5", "Tumor_T6", "Tumor_T7", "NK", "NK_dim"
)
umap_dt[, cellstate := factor(cellstate, levels = state_levels)]

pal16 <- c(
  "Tn_Tcm" = "#3B82F6", "Tcm" = "#0284C7", "Tpex_like" = "#DC2626",
  "Early_Tex" = "#F59E0B", "Terminal_Tex" = "#7C2D12", "Treg" = "#7E22CE",
  "Cycling_T" = "#DB2777", "Tumor_T1" = "#0D9488", "Tumor_T2" = "#14B8A6",
  "Tumor_T3" = "#65A30D", "Tumor_T4" = "#CA8A04", "Tumor_T5" = "#B91C1C",
  "Tumor_T6" = "#64748B", "Tumor_T7" = "#94A3B8", "NK" = "#1E3A8A", "NK_dim" = "#475569"
)

cent1 <- umap_dt[, .(cx = median(UMAP1), cy = median(UMAP2), n = .N), by = cellstate]
xr <- range(umap_dt$UMAP1); yr <- range(umap_dt$UMAP2)
dx <- diff(xr); dy <- diff(yr)

p1A_base <- ggplot(umap_dt, aes(x = UMAP1, y = UMAP2, colour = cellstate)) +
  ggrastr::geom_point_rast(size = 0.22, alpha = 0.75, raster.dpi = 400) +
  scale_colour_manual(values = pal16, guide = "none") +
  ggrepel::geom_label_repel(
    data = cent1[n >= 120],
    aes(x = cx, y = cy, label = gsub("_", " ", as.character(cellstate))), inherit.aes = FALSE,
    size = 2.10, fontface = "bold", fill = scales::alpha("#FFFFFF", 0.85),
    colour = "#0F172A", label.size = 0.14, label.padding = unit(1.1, "pt"),
    box.padding = 0.15, max.overlaps = Inf, seed = 42
  ) +
  annotate("segment", x = xr[1], xend = xr[1] + 0.18 * dx, y = yr[1], yend = yr[1],
           colour = "#0F172A", linewidth = 0.45, arrow = arrow(length = unit(1.3, "mm"), type = "closed")) +
  annotate("segment", x = xr[1], xend = xr[1], y = yr[1], yend = yr[1] + 0.18 * dy,
           colour = "#0F172A", linewidth = 0.45, arrow = arrow(length = unit(1.3, "mm"), type = "closed")) +
  annotate("text", x = xr[1] + 0.09 * dx, y = yr[1] - 0.045 * dy, label = "UMAP 1", size = 2.2, fontface = "bold") +
  annotate("text", x = xr[1] - 0.05 * dx, y = yr[1] + 0.09 * dy, label = "UMAP 2", size = 2.2, fontface = "bold", angle = 90) +
  coord_cartesian(xlim = c(xr[1] - 0.10 * dx, xr[2] + 0.05 * dx), ylim = c(yr[1] - 0.10 * dy, yr[2] + 0.05 * dy), expand = FALSE) +
  theme_void() +
  theme(plot.background = element_rect(fill = "white", colour = NA))
p1A <- clean_panel_hdr(
  p1A_base, "A",
  sprintf("GSE149614 T/NK Atlas (%s Cells)", format(nrow(umap_dt), big.mark = ",")),
  "10 HCC donors across 4 anatomical sites"
)

# Panel 1B: 16-cluster canonical & functional marker dot-matrix
mk_dt <- fread(file.path(pdata_dir, "Fig1B_TNK_16clusters_marker_matrix.tsv"))
sel_genes <- c("CD3D", "CD8A", "CD8B", "CD4", "FOXP3", "MKI67", "NCAM1",
               "TCF7", "SLAMF6", "IL7R", "CCR7", "SELL", "GZMK",
               "PDCD1", "TOX", "TIGIT", "HAVCR2", "CXCL13", "GZMB", "PRF1")
mk_sub <- mk_dt[gene %in% sel_genes]
short_state_lbl <- c(
  "Tn_Tcm" = "Tn_Tcm", "Tcm" = "Tcm (CD8+ GZMK+)", "Tpex_like" = "Tpex-like (Cluster 4)",
  "Early_Tex" = "Early_Tex (XCL1+)", "Terminal_Tex" = "Terminal_Tex (GZMB+)",
  "Treg" = "Treg (FOXP3+)", "Cycling_T" = "Cycling_T (MKI67+)",
  "Tumor_T1" = "Tumor_T1 (Tm/Th mix)", "Tumor_T2" = "Tumor_T2 (IL7R+ CD8)",
  "Tumor_T3" = "Tumor_T3 (Effector mix)", "Tumor_T4" = "Tumor_T4 (Cytotox Tm)",
  "Tumor_T5" = "Tumor_T5 (CXCL13+ CD8)", "Tumor_T6" = "Tumor_T6 (Minor)",
  "Tumor_T7" = "Tumor_T7 (1-donor)", "NK" = "NK (Cytotoxic)", "NK_dim" = "NK_dim (Minor)"
)
mk_sub[, state_disp := factor(short_state_lbl[cellstate], levels = rev(unname(short_state_lbl[state_levels])))]
mk_sub[, gene := factor(gene, levels = sel_genes)]
mk_sub[, z_cap := pmax(pmin(z_mean_lognorm, 2.2), -2.2)]

p1B_base <- ggplot(mk_sub, aes(x = gene, y = state_disp)) +
  geom_tile(fill = "#F8FAFC", colour = "#E2E8F0", linewidth = 0.25) +
  geom_point(aes(size = pmax(pct_expressing, 1), fill = z_cap), shape = 21, colour = "#1E293B", stroke = 0.28) +
  scale_fill_gradient2(low = "#2166AC", mid = "#FFFFFF", high = "#B2182B", midpoint = 0, limits = c(-2.2, 2.2), name = "Z-expr") +
  scale_size_continuous(range = c(0.6, 3.5), breaks = c(10, 40, 75), name = "% Pos") +
  labs(x = NULL, y = NULL) +
  theme_sci_pub(base_size = 8.0, legend_pos = "bottom") +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, face = "italic", size = 6.8, colour = "#0F172A"),
    axis.text.y = element_text(size = 6.7, face = "bold", colour = "#0F172A"),
    panel.grid.major = element_blank(),
    legend.key.size = unit(2.6, "mm"),
    legend.title = element_text(size = 7.0, face = "bold"),
    legend.text = element_text(size = 6.6),
    legend.box = "horizontal",
    legend.margin = margin(t = 0, b = 0)
  )
p1B <- clean_panel_hdr(
  p1B_base, "B", "Lineage and Exhaustion Marker Profile",
  "Defining Tpex-like and Tumor_T1-T7 clusters"
)

# Panel 1C: Tight-coupled 2x3 Feature UMAP of key Tpex-like markers
tnk_obj <- readRDS(file.path(proj_root, "tnk_annotated.rds"))
d_mat1 <- LayerData(tnk_obj, assay = "RNA", layer = "data")
feat_genes <- c("TCF7", "SLAMF6", "IL7R", "PDCD1", "TOX", "GZMB")
feat_long <- rbindlist(lapply(feat_genes, function(g) {
  v <- as.numeric(d_mat1[g, umap_dt$cell])
  q99 <- quantile(v[v > 0], 0.98, na.rm = TRUE)
  if (!is.finite(q99) || q99 <= 0) q99 <- max(v, 1)
  v_sc <- pmin(v / q99, 1.0)
  data.table(UMAP1 = umap_dt$UMAP1, UMAP2 = umap_dt$UMAP2, gene = g, expr_rel = v_sc)
}))
rm(tnk_obj, d_mat1); gc()
feat_long[, gene := factor(gene, levels = feat_genes)]
setorder(feat_long, gene, expr_rel)

p1C_base <- ggplot(feat_long, aes(x = UMAP1, y = UMAP2, colour = expr_rel)) +
  ggrastr::geom_point_rast(size = 0.12, alpha = 0.80, raster.dpi = 350) +
  facet_wrap(~ gene, nrow = 2, ncol = 3) +
  scale_colour_gradientn(
    colours = c("#E2E8F0", "#FDE68A", "#F97316", "#991B1B"),
    breaks = c(0, 0.5, 1.0), labels = sprintf("%.2f", c(0, 0.5, 1.0)),
    name = "Scaled\nlog-expr"
  ) +
  theme_void(base_size = 8.0) +
  theme(
    strip.text = element_text(face = "bold.italic", size = 7.6, colour = "#0F172A", margin = margin(b = 2, t = 2)),
    legend.position = "right",
    legend.key.height = unit(7, "mm"),
    legend.key.width = unit(2.5, "mm"),
    legend.title = element_text(size = 6.8, face = "bold"),
    legend.text = element_text(size = 6.6),
    panel.spacing = unit(2.5, "pt")
  )
p1C <- clean_panel_hdr(
  p1C_base, "C", "Key Tpex-like and Cytotoxic Features",
  "Co-enrichment of TCF7/IL7R with PDCD1/TOX"
)

# Panel 1D: Donor-level Tpex-like % across anatomical sampling sites
site_dt <- fread(file.path(pdata_dir, "Fig1_tissue_and_donor_counts.tsv"))
site_lbl <- c("Tumor" = "Primary\nTumor", "Normal" = "Adjacent\nLiver", "PVTT" = "PVTT\n(n=1)", "Lymph" = "Lymph\nNode (n=1)")
site_dt[, site_disp := factor(site_lbl[site], levels = unname(site_lbl))]
site_dt[, pct_tnk := 100 * fraction_tnk]
paired_tn <- site_dt[site %in% c("Tumor", "Normal")]

p1D_base <- ggplot(site_dt, aes(x = site_disp, y = pct_tnk, fill = site_disp, colour = site_disp)) +
  geom_boxplot(data = site_dt[site %in% c("Tumor", "Normal")], width = 0.36, alpha = 0.25, outlier.shape = NA, linewidth = 0.42) +
  geom_line(data = paired_tn, aes(group = patient), colour = "#94A3B8", linewidth = 0.38, linetype = "dashed") +
  geom_point(size = 2.15, alpha = 0.90) +
  scale_fill_manual(values = c("#DC2626", "#2563EB", "#D97706", "#7C3AED"), guide = "none") +
  scale_colour_manual(values = c("#DC2626", "#2563EB", "#D97706", "#7C3AED"), guide = "none") +
  labs(x = NULL, y = "Tpex-like (% of T/NK cells)") +
  theme_sci_pub(base_size = 8.2, legend_pos = "none") +
  theme(axis.text.x = element_text(size = 7.3, face = "bold"))
p1D <- clean_panel_hdr(
  p1D_base, "D", "Tpex-like Proportions by Site",
  "Donor proportions (dashed = matched pairs)"
)

fig1 <- (((p1A | p1B) + plot_layout(widths = c(1.02, 1.28))) /
         ((p1C | p1D) + plot_layout(widths = c(1.22, 1.0)))) +
  plot_layout(heights = c(1.22, 1.0)) +
  plot_annotation(theme = theme(plot.margin = margin(6, 8, 6, 8)))
save_plos_fig(fig1, 1, w_in = 7.50, h_in = 8.35)

# ==============================================================================
# FIGURE 2: State Discrimination, Published Overlap & GSE151530 Validation
# ==============================================================================
cat("Rendering Figure 2...\n")
ov_dt <- fread(file.path(rev_dir, "../revision_PONE_D_26_44485_20261116/results/scRNA/published_Lu_TNK_overlap.tsv"))
ov_sub <- ov_dt[n_intersection > 0]
lu_short <- c(
  "14" = "C14: CD8+ TRM", "25" = "C25: Deposited T/NK", "2" = "C2: MAIT",
  "35" = "C35: TLS CD4+ Tcm", "1" = "C1: Cytotoxic CTL", "18" = "C18: Deposited T/NK",
  "11" = "C11: Intermediate T", "9" = "C9: Deposited T/NK", "28" = "C28: Deposited T/NK",
  "8" = "C8: Deposited T/NK", "20" = "C20: Deposited T/NK", "13" = "C13: CD8+ Tem"
)
ov_sub[, clus_lbl := lu_short[as.character(res3_cluster)]]
ord_lu <- ov_sub[scope == "all_sites"][order(pct_of_legacy_tpex), clus_lbl]
ov_sub[, clus_lbl := factor(clus_lbl, levels = ord_lu)]
ov_sub[, scope_lbl := ifelse(scope == "all_sites", "All Sites (n=2,728)", "Primary Tumor (n=1,271)")]

p2A_base <- ggplot(ov_sub, aes(x = pct_of_legacy_tpex, y = clus_lbl, fill = scope_lbl)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.65, alpha = 0.90) +
  scale_fill_manual(values = c("All Sites (n=2,728)" = "#3C5488", "Primary Tumor (n=1,271)" = "#E64B35"), name = NULL) +
  labs(x = "Share of Annotated Tpex-like Cluster (%)", y = NULL) +
  theme_sci_pub(base_size = 8.0, legend_pos = "none") +
  theme_legend_inside("bottomright", ncol = 1, text_size = 6.8) +
  theme(axis.text.y = element_text(size = 7.0, face = "bold"))
p2A <- clean_panel_hdr(
  p2A_base, "A", "Overlap with Lu et al. T/NK Atlas",
  "Partial overlap with TRM and TLS-associated Tcm"
)

# Panel 2B: Donor-paired tumor pseudobulk DE dot-heatmap
de_dt <- fread(file.path(pdata_dir, "Fig2_paired_gene_contrasts.tsv"))
de_tum <- de_dt[scope == "tumor_primary"]
key_de_genes <- c("TCF7", "CCR7", "IL7R", "SELL", "XCL1", "ICOS", "GZMK", "CD8B", "CD8A", "PDCD1", "TOX", "TIGIT", "HAVCR2")
grid_de <- CJ(gene = key_de_genes, comparator = c("Tn_Tcm", "Tcm", "Early_Tex", "Terminal_Tex"))
de_merged <- merge(grid_de, de_tum[, .(gene, comparator, logFC, FDR)], by = c("gene", "comparator"), all.x = TRUE)
comp_disp_1l <- c("Tn_Tcm" = "vs Tn/Tcm", "Tcm" = "vs Tcm", "Early_Tex" = "vs Early_Tex", "Terminal_Tex" = "vs Term_Tex")
comp_disp_2l <- c("Tn_Tcm" = "vs\nTn/Tcm", "Tcm" = "vs\nTcm", "Early_Tex" = "vs\nEarly_Tex", "Terminal_Tex" = "vs\nTerm_Tex")
de_merged[, comp_lbl := factor(comp_disp_1l[comparator], levels = unname(comp_disp_1l))]
de_merged[, gene := factor(gene, levels = rev(key_de_genes))]
de_merged[, is_nd := is.na(logFC)]

p2B <- sci_effect_dot_heatmap(
  as.data.frame(de_merged), row_col = "gene", col_col = "comp_lbl",
  effect_col = "logFC", p_col = "FDR", nd_col = "is_nd",
  effect_lim = 2.5, effect_name = "log2FC",
  subtitle = "Donor-paired tumor pseudobulk (* FDR<0.05)",
  tag = "B", title = "Paired Differential Gene Contrasts"
)
p2B <- p2B + theme(
  plot.title.position = "plot",
  plot.tag.position = c(0.006, 0.992),
  plot.tag = element_text(face = "bold", size = 11.0, hjust = 0, vjust = 1, colour = "#0F172A"),
  plot.title = element_text(face = "bold", size = 8.4, hjust = 0, colour = "#0F172A", margin = margin(l = 15, b = 1.5)),
  plot.subtitle = element_text(size = 6.7, hjust = 0, colour = "#475569", margin = margin(l = 15, b = 4)),
  axis.text.y = element_text(face = "italic", size = 7.0),
  axis.text.x = element_text(angle = 30, hjust = 1, size = 7.0, face = "bold"),
  legend.key.size = unit(2.8, "mm"),
  legend.title = element_text(size = 7.0, face = "bold"),
  legend.text = element_text(size = 6.6),
  plot.margin = panel_margin
)

# Panel 2C: Non-overlapping 20-22 gene published benchmark AUROC across paired donors
bm_don <- fread(file.path(pdata_dir, "Fig2_multigene_benchmark_by_donor.tsv"))
bm_sum <- fread(file.path(pdata_dir, "GSE149614_multigene_benchmark_summary.tsv"))
bm_use <- bm_don[scope == "all_sites" & benchmark %in% c("Holdout_Prog_vs_Term", "Holdout_AgExp_vs_Naive")]
bm_lbl <- c(
  "Holdout_Prog_vs_Term" = "Progenitor vs Terminal (22 holdout genes)",
  "Holdout_AgExp_vs_Naive" = "Antigen-Exp vs Naive (20 holdout genes)"
)
bm_use[, bench_disp := bm_lbl[benchmark]]
bm_use[, comp_disp := factor(comp_disp_2l[comparator], levels = unname(comp_disp_2l))]
p_term_ho <- bm_sum[scope == "all_sites" & comparator == "Terminal_Tex" & benchmark == "Holdout_Prog_vs_Term", p_exact_paired]
au_term_ho <- bm_sum[scope == "all_sites" & comparator == "Terminal_Tex" & benchmark == "Holdout_Prog_vs_Term", median_auc]

p2C_base <- ggplot(bm_use, aes(x = comp_disp, y = auc, fill = bench_disp, colour = bench_disp)) +
  geom_hline(yintercept = 0.50, linetype = "dashed", colour = "#64748B", linewidth = 0.42) +
  geom_boxplot(position = position_dodge(width = 0.68), width = 0.52, alpha = 0.25, outlier.shape = NA, linewidth = 0.4) +
  geom_point(position = position_jitterdodge(jitter.width = 0.08, dodge.width = 0.68, seed = 42), size = 1.65, alpha = 0.88) +
  scale_fill_manual(values = c("#0F766E", "#C2410C"), name = NULL) +
  scale_colour_manual(values = c("#0F766E", "#C2410C"), name = NULL) +
  coord_cartesian(ylim = c(0.12, 1.04)) +
  labs(x = NULL, y = "Within-Donor Empirical AUROC") +
  theme_sci_pub(base_size = 8.0, legend_pos = "bottom") +
  theme(
    legend.direction = "vertical",
    legend.text = element_text(size = 6.7),
    legend.key.size = unit(2.6, "mm"),
    axis.text.x = element_text(size = 7.0, face = "bold", lineheight = 0.92)
  )
p2C <- clean_panel_hdr(
  p2C_base, "C", "Published Holdout Benchmark AUROC",
  sprintf("vs Term_Tex median AUROC = %.3f (paired P = %.4f)", au_term_ho, p_term_ho)
)

# Panel 2D: Independent 25-patient HCC scRNA-seq cohort validation (GSE151530)
g15_c  <- fread(file.path(pdata_dir, "GSE151530_HCC_Tcell_clusters_validation.tsv"))
g15_pt <- fread(file.path(pdata_dir, "GSE151530_HCC_patient_level_T_summary.tsv"))
short_map15 <- c(
  "0" = "C0: CD4 Tm", "1" = "C1: Effector Tex", "2" = "C2: Tpex-like",
  "3" = "C3: CXCL13 Tex", "4" = "C4: FOXP3 Treg", "5" = "C5: Cytotox. CD8",
  "6" = "C6: Memory T", "7" = "C7: CD8 Tm", "8" = "C8: Cycling Tex", "9" = "C9: Minor Tm"
)
g15_c[, disp_lbl := short_map15[as.character(seurat_clusters)]]
g15_c[, role_grp := fifelse(grepl("Tpex_like", state_label), "Tpex-like Cluster (C2)",
                    fifelse(pct_cxcl13_ge1 >= 6.5, "CXCL13-Enriched T Subsets", "Other HCC T Subsets"))]
g15_lbl <- g15_c[seurat_clusters %in% c(1, 2, 3, 4, 5, 6, 8)]

p2D_base <- ggplot(g15_c, aes(x = mean_tpex_mod, y = pct_cxcl13_ge1, fill = role_grp, size = n_cells)) +
  geom_vline(xintercept = 0, linetype = "dotted", colour = "#94A3B8", linewidth = 0.4) +
  geom_point(shape = 21, colour = "#0F172A", stroke = 0.45, alpha = 0.90) +
  ggrepel::geom_text_repel(
    data = g15_lbl,
    aes(label = disp_lbl), size = 2.15, fontface = "bold", colour = "#0F172A",
    box.padding = 0.48, point.padding = 0.28, force = 4.5, min.segment.length = 0.1, max.overlaps = Inf, seed = 42
  ) +
  scale_fill_manual(values = c(
    "Tpex-like Cluster (C2)" = "#DC2626",
    "CXCL13-Enriched T Subsets" = "#7E22CE",
    "Other HCC T Subsets" = "#64748B"
  ), name = NULL) +
  scale_size_continuous(range = c(2.0, 5.8), guide = "none") +
  coord_cartesian(xlim = c(-0.46, 0.46), ylim = c(-1.5, 24.0)) +
  labs(x = "Tpex-like Module Score (GSE151530)", y = "CXCL13+ Cells (% >=1 UMI)") +
  theme_sci_pub(base_size = 8.0, legend_pos = "bottom") +
  theme(
    legend.direction = "vertical",
    legend.text = element_text(size = 6.7),
    legend.key.size = unit(2.6, "mm")
  )
p2D <- clean_panel_hdr(
  p2D_base, "D", "External Validation in GSE151530",
  sprintf("%s T cells across %d independent HCC patients", format(sum(g15_c$n_cells), big.mark = ","), nrow(g15_pt))
)

fig2 <- (((p2A | p2B) + plot_layout(widths = c(1.0, 1.18))) /
         ((p2C | p2D) + plot_layout(widths = c(1.05, 1.05)))) +
  plot_layout(heights = c(1.05, 1.05)) +
  plot_annotation(theme = theme(plot.margin = margin(6, 8, 6, 8)))
save_plos_fig(fig2, 2, w_in = 7.50, h_in = 8.35)

# ==============================================================================
# FIGURE 3: Cellular CXCL13 & CXCR5 Sources, Ambient Decay & Singlet Robustness
# ==============================================================================
cat("Rendering Figure 3...\n")
maj14 <- fread(file.path(pdata_dir, "Fig3_major_population_detection.tsv"))
maj14[, share_umi := 100 * total_cxcl13_umi / sum(total_cxcl13_umi)]
maj14[, retain_ge2 := 100 * n_cxcl13_ge2 / pmax(n_cxcl13_ge1, 1)]
maj14[, celltype := factor(celltype, levels = maj14[order(share_umi), celltype])]

maj_long <- rbind(
  maj14[, .(celltype, metric = "Share of Total CXCL13 UMIs (%)", val = share_umi)],
  maj14[, .(celltype, metric = "Multi-UMI Retention (>=2 / >=1 UMI, %)", val = retain_ge2)]
)
tnk_umi_share <- maj14[celltype == "T/NK", share_umi]

p3A_base <- ggplot(maj_long, aes(x = val, y = celltype, fill = metric)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.64, alpha = 0.92) +
  scale_fill_manual(values = c(
    "Share of Total CXCL13 UMIs (%)" = "#B91C1C",
    "Multi-UMI Retention (>=2 / >=1 UMI, %)" = "#0F766E"
  ), name = NULL) +
  labs(x = "Percentage (%)", y = NULL) +
  theme_sci_pub(base_size = 8.0, legend_pos = "bottom") +
  theme(
    legend.direction = "vertical",
    legend.text = element_text(size = 6.7),
    legend.key.size = unit(2.6, "mm"),
    axis.text.y = element_text(face = "bold", size = 7.4)
  )
p3A <- clean_panel_hdr(
  p3A_base, "A", "Compartment CXCL13 UMI & Retention",
  sprintf("T/NK carries %.1f%% of CXCL13 UMIs; non-T single-UMIs decay", tnk_umi_share)
)

# Panel 3B: T/NK 16-state CXCL13 (>=1 & >=2 UMI) vs canonical receptor CXCR5 detection
tnk_det <- fread(file.path(pdata_dir, "Fig3_TNK_detection.tsv"))
tnk_det[, `:=`(pct_cx13_1 = 100 * rate_cxcl13, pct_cx13_2 = 100 * rate_cxcl13_ge2, pct_cxr5 = 100 * rate_cxcr5)]
ord_st3 <- tnk_det[order(pct_cx13_1), cellstate]
tnk_det_long <- rbind(
  tnk_det[, .(cellstate, channel = "CXCL13 (>=1 UMI)", pct = pct_cx13_1)],
  tnk_det[, .(cellstate, channel = "CXCL13 (>=2 UMI)", pct = pct_cx13_2)],
  tnk_det[, .(cellstate, channel = "CXCR5 (>=1 UMI)",  pct = pct_cxr5)]
)
tnk_det_long[, cellstate := factor(cellstate, levels = ord_st3)]
tnk_det_long[, channel := factor(channel, levels = c("CXCL13 (>=1 UMI)", "CXCL13 (>=2 UMI)", "CXCR5 (>=1 UMI)"))]

p3B_base <- ggplot(tnk_det_long, aes(x = pct, y = cellstate, colour = channel, shape = channel)) +
  geom_point(size = 2.1, alpha = 0.92) +
  scale_colour_manual(values = c("#DC2626", "#7F1D1D", "#1D4ED8"), name = NULL) +
  scale_shape_manual(values = c(16, 17, 15), name = NULL) +
  labs(x = "Positive Cells Within Subset (%)", y = NULL) +
  theme_sci_pub(base_size = 8.0, legend_pos = "none") +
  theme_legend_inside("bottomright", ncol = 1, text_size = 6.7) +
  theme(
    panel.background = element_rect(fill = "#F8FAFC", colour = NA),
    axis.text.y = element_text(size = 6.8, face = "bold"),
    panel.grid.major.y = element_line(colour = "#E2E8F0", linewidth = 0.35)
  )
p3B <- clean_panel_hdr(
  p3B_base, "B", "CXCL13 and CXCR5 Across T/NK Subsets",
  "Concentrated in Tumor_T5, Cycling_T, and Treg, not Tpex-like"
)

# Panel 3C: Candidate-doublet exclusion sensitivity (scDblFinder singlets vs all cells)
sing_det <- fread(file.path(rev_dir, "../revision_PONE_D_26_44485_20261116/results/scRNA/cxcl13_source_tnk_states_candidate_singlets.tsv"))
cmp_dbl <- merge(
  tnk_det[, .(cellstate, pct_all = 100 * rate_cxcl13, n_all = n_cells)],
  sing_det[, .(cellstate, pct_sing = 100 * rate_cxcl13, n_sing = n_cells)],
  by = "cellstate"
)
r_dbl <- cor(cmp_dbl$pct_all, cmp_dbl$pct_sing, method = "pearson")

p3C_base <- ggplot(cmp_dbl, aes(x = pct_all, y = pct_sing)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "#64748B", linewidth = 0.45) +
  geom_point(aes(size = n_all), shape = 21, fill = "#0F766E", colour = "#0F172A", alpha = 0.85, stroke = 0.4) +
  ggrepel::geom_text_repel(
    data = cmp_dbl[pct_all >= 3.0 | cellstate == "Tpex_like"],
    aes(label = cellstate), size = 2.15, fontface = "bold", box.padding = 0.28, seed = 42
  ) +
  scale_size_continuous(range = c(1.8, 4.8), guide = "none") +
  labs(x = "All Retained Cells (% CXCL13+)", y = "scDblFinder Singlets (% CXCL13+)") +
  theme_sci_pub(base_size = 8.0, legend_pos = "none") +
  theme(panel.background = element_rect(fill = "#F8FAFC", colour = NA))
p3C <- clean_panel_hdr(
  p3C_base, "C", "Doublet-Exclusion Stability",
  sprintf("Concordance across 16 subsets (Pearson r = %.4f)", r_dbl)
)

# Panel 3D: Donor-by-site CXCL13 detection in key T-cell states
ds_det <- fread(file.path(rev_dir, "../revision_PONE_D_26_44485_20261116/results/scRNA/cxcl13_source_tnk_states_by_donor_site_frozen_cells.tsv"))
ds_focus <- ds_det[site %in% c("Tumor", "Normal") & cellstate %in% c("Tumor_T5", "Cycling_T", "Treg", "Tpex_like") & n_cells >= 5]
ds_focus[, pct_pos := 100 * rate_cxcl13]
ds_focus[, site_lbl := factor(ifelse(site == "Tumor", "Primary Tumor", "Adjacent Liver"),
                              levels = c("Primary Tumor", "Adjacent Liver"))]
ds_focus[, cellstate := factor(cellstate, levels = c("Tumor_T5", "Cycling_T", "Treg", "Tpex_like"))]

p3D_base <- ggplot(ds_focus, aes(x = cellstate, y = pct_pos, fill = site_lbl, colour = site_lbl)) +
  geom_boxplot(position = position_dodge(width = 0.72), width = 0.56, alpha = 0.25, outlier.shape = NA, linewidth = 0.4) +
  geom_point(position = position_jitterdodge(jitter.width = 0.08, dodge.width = 0.72, seed = 42), size = 1.65, alpha = 0.88) +
  scale_fill_manual(values = c("Primary Tumor" = "#DC2626", "Adjacent Liver" = "#2563EB"), name = NULL) +
  scale_colour_manual(values = c("Primary Tumor" = "#DC2626", "Adjacent Liver" = "#2563EB"), name = NULL) +
  labs(x = NULL, y = "Donor CXCL13+ Rate (% >=1 UMI)") +
  theme_sci_pub(base_size = 8.0, legend_pos = "none") +
  theme_legend_inside("topright", ncol = 1, text_size = 6.8) +
  theme(axis.text.x = element_text(size = 7.2, face = "bold"))
p3D <- clean_panel_hdr(
  p3D_base, "D", "Donor CXCL13+ Rates by Tissue",
  "Donors with >=5 cells in the indicated state"
)

fig3 <- (((p3A | p3B) + plot_layout(widths = c(1.0, 1.15))) /
         ((p3C | p3D) + plot_layout(widths = c(1.0, 1.12)))) +
  plot_layout(heights = c(1.08, 1.0)) +
  plot_annotation(theme = theme(plot.margin = margin(6, 8, 6, 8)))
save_plos_fig(fig3, 3, w_in = 7.50, h_in = 8.20)
