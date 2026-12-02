#!/usr/bin/env Rscript
# ==============================================================================
# render_main_figs_4_6.R — FIG v2.0 / Primitives v1.4 Publication-Grade Main Figures 4-6
# Pure centered panel titles (hjust = 0.5) locked into the same gtable row as bold
# A/B/C/D tags (vjust = 0.5), <= 1 forest plot across ALL main figures (Fig 6C),
# staggered Bento proportions, 600 dpi LZW TIFF + 300 dpi PNG + Editable Vector PDF.
# ==============================================================================

options(stringsAsFactors = FALSE)
set.seed(20261201L)

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
  library(ggdist)
  library(jsonlite)
  library(png)
  library(grid)
  library(ragg)
})

proj_root <- "."
rev_dir   <- file.path(proj_root, "new/PONE_D_26_44485_Revision_20261201")
pdata_dir <- file.path(rev_dir, "plot_data")
fig_dir   <- file.path(rev_dir, "Figures")
pdf_dir   <- file.path(fig_dir, "PDF")
dir.create(pdf_dir, recursive = TRUE, showWarnings = FALSE)

source(file.path(rev_dir, "scripts/sci_pub_plot_primitives.R"))

save_plos_fig <- function(plot_obj, num, w_in = 7.50, h_in = 8.40) {
  stopifnot(w_in <= 7.50, h_in <= 8.75)
  save_sci_figure(
    plot_obj,
    tiff_path = file.path(fig_dir, sprintf("Fig%d.tif", num)),
    png_path  = file.path(fig_dir, sprintf("Figure_%d.png", num)),
    pdf_path  = file.path(pdf_dir, sprintf("Fig%d.pdf", num)),
    width_in  = w_in, height_in = h_in, tiff_dpi = 600, png_dpi = 300
  )
  cat(sprintf("[OK] Saved Fig%d.tif (600 dpi), Figure_%d.png (300 dpi) & Editable PDF Fig%d.pdf\n", num, num, num))
}

panel_margin <- margin(t = 11, r = 11, b = 12, l = 10)

# Helper to plot real Visium H&E lowres tissue image + disjoint score spots with clean 3-anchor colorbar
make_visium_he_subpanel <- function(spots_sec, sec_id, score_col, title_txt) {
  sp_dir <- file.path(proj_root, "data/GSE238264", sec_id, "spatial")
  sf <- jsonlite::fromJSON(file.path(sp_dir, "scalefactors_json.json"))
  img <- png::readPNG(file.path(sp_dir, "tissue_lowres_image.png"))
  h_px <- dim(img)[1]; w_px <- dim(img)[2]
  d <- copy(spots_sec)
  d[, x_px := pixel_col * sf$tissue_lowres_scalef]
  d[, y_px := h_px - pixel_row * sf$tissue_lowres_scalef]

  x_rng <- range(d$x_px); y_rng <- range(d$y_px)
  pad_x <- 0.05 * diff(x_rng); pad_y <- 0.05 * diff(y_rng)
  x1 <- max(1, floor(x_rng[1] - pad_x)); x2 <- min(w_px, ceiling(x_rng[2] + pad_x))
  y_top_img <- max(1, floor(h_px - (y_rng[2] + pad_y)))
  y_bot_img <- min(h_px, ceiling(h_px - (y_rng[1] - pad_y)))
  img_crop <- img[y_top_img:y_bot_img, x1:x2, , drop = FALSE]

  vals <- d[[score_col]]
  lims <- as.numeric(quantile(vals, c(0.02, 0.98), na.rm = TRUE))
  if (diff(lims) < 0.04) lims <- range(vals, na.rm = TRUE)
  brks <- c(lims[1], mean(lims), lims[2])

  ggplot(d, aes(x = x_px, y = y_px)) +
    annotation_raster(img_crop, xmin = x1, xmax = x2, ymin = h_px - y_bot_img, ymax = h_px - y_top_img) +
    geom_point(aes(fill = .data[[score_col]]), shape = 21, size = 0.98, stroke = 0.07, colour = "#1E293B", alpha = 0.88) +
    scale_fill_gradientn(
      colours = c("#2166AC", "#92C5DE", "#F8FAFC", "#F4A582", "#B2182B"),
      limits = lims, oob = scales::squish,
      breaks = brks, labels = sprintf("%.2f", brks), name = NULL
    ) +
    coord_fixed(xlim = c(x1, x2), ylim = c(h_px - y_bot_img, h_px - y_top_img), expand = FALSE) +
    labs(title = title_txt) +
    theme_void(base_size = 7.4, base_family = SCI_FONT_FAMILY) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 6.9, lineheight = 0.94, colour = "#0F172A", margin = margin(b = 2)),
      legend.position = "bottom",
      legend.key.width = unit(4.0, "mm"),
      legend.key.height = unit(1.8, "mm"),
      legend.text = element_text(size = 5.8, colour = "#0F172A"),
      legend.margin = margin(t = 1, b = 1),
      plot.margin = margin(3, 7, 3, 7)
    )
}

# ==============================================================================
# FIGURE 4: Post-Neoadjuvant Visium Spatial Neighborhood & Pathologic Response
# ==============================================================================
cat("Rendering Figure 4...\n")
spots_all <- fread(cmd = paste("gzip -dc", shQuote(file.path(pdata_dir, "S5_all_sections_spot_scores_coordinates.tsv.gz"))))

s_r1 <- make_visium_he_subpanel(spots_all[section == "HCC4R"],  "HCC4R",  "tpex_disjoint", "HCC4R (Path. R)\nTpex-like")
s_r2 <- make_visium_he_subpanel(spots_all[section == "HCC4R"],  "HCC4R",  "cxex_disjoint", "HCC4R (Path. R)\nCXCL13-exhaustion")
s_r3 <- make_visium_he_subpanel(spots_all[section == "HCC4R"],  "HCC4R",  "tls_disjoint",  "HCC4R (Path. R)\nTLS-related")
s_n1 <- make_visium_he_subpanel(spots_all[section == "HCC6NR"], "HCC6NR", "tpex_disjoint", "HCC6NR (Path. NR)\nTpex-like")
s_n2 <- make_visium_he_subpanel(spots_all[section == "HCC6NR"], "HCC6NR", "cxex_disjoint", "HCC6NR (Path. NR)\nCXCL13-exhaustion")
s_n3 <- make_visium_he_subpanel(spots_all[section == "HCC6NR"], "HCC6NR", "tls_disjoint",  "HCC6NR (Path. NR)\nTLS-related")

grid_4A <- (s_r1 | s_r2 | s_r3) / (s_n1 | s_n2 | s_n3)
g_4A <- patchwork::patchworkGrob(grid_4A)
p4A <- style_sci_panel(
  ggplot() + annotation_custom(g_4A) + theme_void(base_family = SCI_FONT_FAMILY), "A",
  "In Situ H&E Overlays of Disjoint Programs (GSE238264)",
  subtitle_text = "Post-neoadjuvant cabozantinib + nivolumab resections (all 7 sections in S5 Fig)",
  title_size = 9.0, tag_size = 11.8, wrap_blackbox = TRUE,
  outer_margin = panel_margin, max_title_chars = 60L, max_sub_chars = 85L
)

# Panel 4B: Covariate-adjusted disjoint Same-Spot vs Hex-Neighbor spatial associations
pat_sp <- fread(file.path(pdata_dir, "Fig4_patient_spatial_effects.tsv"))
sp_use <- pat_sp[variant %in% c("disjoint_adjusted", "comparators_adjusted") &
                 paste(a, b, sep = "__") %in% c(
                   "tpex_disjoint__tls_disjoint", "tpex_disjoint__cxex_disjoint",
                   "cxex_disjoint__tls_disjoint", "tpex_disjoint__cxcl13",
                   "tpex_disjoint__spp1", "tls_disjoint__spp1"
                 )]
pair_map <- c(
  "tpex_disjoint__tls_disjoint"  = "Tpex-like : TLS",
  "cxex_disjoint__tls_disjoint"  = "CXCL13-exh. : TLS",
  "tpex_disjoint__cxex_disjoint" = "Tpex-like : CXCL13-exh.",
  "tpex_disjoint__cxcl13"        = "Tpex-like : CXCL13",
  "tpex_disjoint__spp1"          = "Tpex-like : SPP1",
  "tls_disjoint__spp1"           = "TLS : SPP1/TAM"
)
sp_use[, pair_lbl := factor(pair_map[paste(a, b, sep = "__")], levels = rev(unname(pair_map)))]
sp_use[, stat_lbl := factor(ifelse(statistic == "neighbor", "Hex-\nNeighbor", "Same-\nSpot"),
                            levels = c("Same-\nSpot", "Hex-\nNeighbor"))]
sp_use[, dir_txt := sprintf("%d/7+", n_positive)]
sp_use[, neg_log_cond := pmin(-log10(pmax(p_conditional_mean, 1e-4)), 4.0)]

p4B_base <- ggplot(sp_use, aes(x = stat_lbl, y = pair_lbl)) +
  geom_tile(fill = "#F8FAFC", colour = "#E2E8F0", linewidth = 0.35) +
  geom_point(aes(size = neg_log_cond, fill = mean), shape = 21, colour = "#0F172A", stroke = 0.38) +
  geom_text(aes(label = dir_txt), nudge_y = -0.32, size = 1.95, fontface = "bold", colour = "#334155") +
  scale_fill_gradient2(low = "#2166AC", mid = "#FFFFFF", high = "#B2182B", midpoint = 0,
                       breaks = c(0, 0.02), labels = c("0.00", "0.02"), name = "Effect") +
  scale_size_continuous(range = c(1.8, 4.6), breaks = c(1, 3), name = "-log10(P)") +
  labs(x = NULL, y = NULL) +
  theme_sci_pub(base_size = 7.5, legend_pos = "bottom") +
  theme(
    axis.text.y = element_text(size = 6.3, face = "bold"),
    axis.text.x = element_text(size = 6.5, face = "bold", lineheight = 0.9),
    legend.key.size = unit(2.2, "mm"),
    legend.title = element_text(size = 6.1, face = "bold"),
    legend.text = element_text(size = 5.8),
    legend.box = "vertical",
    legend.spacing.y = unit(1, "pt"),
    panel.grid.major = element_blank()
  )
p4B <- style_sci_panel(
  p4B_base, "B", "Adjusted Coupling",
  subtitle_text = "T/B & depth residualized",
  title_size = 8.2, tag_size = 11.5, outer_margin = margin(9, 7, 10, 7), max_title_chars = 20L
)

# Panel 4C: Per-specimen Tpex-TLS neighbor effect vs Moran-preserving spectral null 95% interval
sec_sp <- fread(file.path(pdata_dir, "Fig4_section_spatial_effects.tsv"))
tt_sec <- sec_sp[variant == "disjoint_adjusted" & a == "tpex_disjoint" & b == "tls_disjoint" & statistic == "neighbor"]
tt_pat <- pat_sp[variant == "disjoint_adjusted" & a == "tpex_disjoint" & b == "tls_disjoint" & statistic == "neighbor"]
tt_sec[, grp := ifelse(grepl("NR$", section), "Path. NR", "Path. R")]
tt_sec[, section := factor(section, levels = rev(c("HCC1R", "HCC2R", "HCC3R", "HCC4R", "HCC5NR", "HCC6NR", "HCC7NR")))]

p4C_base <- ggplot(tt_sec, aes(y = section)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#64748B", linewidth = 0.4) +
  geom_segment(aes(x = null_lwr, xend = null_upr, yend = section), colour = "#CBD5E1", linewidth = 2.5, lineend = "round") +
  geom_point(aes(x = effect, fill = grp), shape = 21, size = 2.35, colour = "#0F172A", stroke = 0.42) +
  scale_fill_manual(values = c("Path. R" = "#DC2626", "Path. NR" = "#2563EB"), name = NULL) +
  scale_x_continuous(breaks = c(-0.02, 0, 0.02, 0.04), labels = c("-0.02", "0", "0.02", "0.04")) +
  labs(x = "Neighbor Effect (95% Null)", y = NULL) +
  theme_sci_pub(base_size = 7.5, legend_pos = "none") +
  theme_legend_inside("bottomright", ncol = 1, text_size = 6.2) +
  theme(
    axis.text.y = element_text(size = 6.6, face = "bold"),
    axis.text.x = element_text(size = 6.3)
  )
p4C <- style_sci_panel(
  p4C_base, "C", "Tpex-TLS Neighbor",
  subtitle_text = sprintf("Map P=%.4f; sign P=%.3f", tt_pat$p_conditional_mean, tt_pat$p_sign),
  title_size = 8.2, tag_size = 11.5, outer_margin = margin(9, 7, 10, 7), max_title_chars = 20L
)

# Panel 4D: Pathologic response (4R vs 3NR) patient-level disjoint scores & exact design floor
p_sc4 <- fread(file.path(pdata_dir, "Fig4_patient_scores.tsv"))
pr_st <- fread(file.path(pdata_dir, "Fig4_pathological_response_and_sensitivity.tsv"))
tls_none <- pr_st[omit == "None"  & score == "tls_disjoint"]
tls_hcc2 <- pr_st[omit == "HCC2R" & score == "tls_disjoint"]

p4_long <- rbind(
  p_sc4[, .(section, group, prog = "Tpex-\nlike", val = tpex_disjoint)],
  p_sc4[, .(section, group, prog = "CXCL13-\nexh.", val = cxex_disjoint)],
  p_sc4[, .(section, group, prog = "TLS", val = tls_disjoint)]
)
p4_long[, grp_lbl := factor(ifelse(group == "R", "Path. R (n=4)", "Path. NR (n=3)"),
                            levels = c("Path. R (n=4)", "Path. NR (n=3)"))]
p4_long[, prog := factor(prog, levels = c("Tpex-\nlike", "CXCL13-\nexh.", "TLS"))]

p4D_base <- ggplot(p4_long, aes(x = prog, y = val, fill = grp_lbl, colour = grp_lbl)) +
  geom_boxplot(position = position_dodge(width = 0.68), width = 0.50, alpha = 0.25, outlier.shape = NA, linewidth = 0.4) +
  geom_point(position = position_jitterdodge(jitter.width = 0.06, dodge.width = 0.68, seed = 42), size = 1.75, alpha = 0.92) +
  scale_fill_manual(values = c("Path. R (n=4)" = "#DC2626", "Path. NR (n=3)" = "#2563EB"), name = NULL) +
  scale_colour_manual(values = c("Path. R (n=4)" = "#DC2626", "Path. NR (n=3)" = "#2563EB"), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.22))) +
  labs(x = NULL, y = "Mean Disjoint Score") +
  theme_sci_pub(base_size = 7.5, legend_pos = "none") +
  theme_legend_inside("topright", ncol = 1, text_size = 6.1) +
  theme(axis.text.x = element_text(size = 6.6, face = "bold", lineheight = 0.9))
p4D <- style_sci_panel(
  p4D_base, "D", "Pathologic Response",
  subtitle_text = sprintf("TLS U=%.0f, P=%.4f (LOO %.2f)", tls_none$u, tls_none$p, tls_hcc2$p),
  title_size = 8.2, tag_size = 11.5, outer_margin = margin(9, 7, 10, 7), max_title_chars = 20L
)

fig4 <- (p4A / ((p4B | p4C | p4D) + plot_layout(widths = c(1.10, 0.98, 1.02)))) +
  plot_layout(heights = c(1.48, 1.0)) +
  plot_annotation(theme = theme(plot.margin = margin(6, 8, 6, 8)))
save_plos_fig(fig4, 4, w_in = 7.50, h_in = 8.55)

# ==============================================================================
# FIGURE 5: TCGA-LIHC (N=355) Survival, Quartile KM, Spline & CD8 Benchmark
# ==============================================================================
cat("Rendering Figure 5...\n")
km_med   <- fread(file.path(pdata_dir, "Fig5_existing_V4_KM_curves_with_CI.tsv"))[variable == "tpex_group"]
tcga_os5 <- fread(file.path(pdata_dir, "Fig5_patient_scores_OS.tsv"))
km_stat  <- fread(file.path(pdata_dir, "Fig5_TCGA_KM_logrank_summary.tsv"))
cox_dt   <- fread(file.path(pdata_dir, "Fig5_Cox_effects.tsv"))
all_reg  <- fread(file.path(pdata_dir, "All_score_tests_P_and_FDR.tsv"))

u_tpex   <- cox_dt[scope == "full" & model == "unadjusted_tpex" & term == "tpex_z"]
q_u_tpex <- all_reg[test == "full/unadjusted_tpex/tpex_z", q_family]

km_med[, time_yr := time_days / 365.25]
km_med[, grp_disp := ifelse(grepl("High", group), "High (>= median, n=177)", "Low (< median, n=178)")]

p5A_curve <- ggplot(km_med[time_yr <= 10], aes(x = time_yr, y = survival, colour = grp_disp, fill = grp_disp)) +
  geom_ribbon(aes(ymin = lower_95, ymax = upper_95), alpha = 0.14, colour = NA) +
  geom_step(linewidth = 0.78) +
  scale_colour_manual(values = c("High (>= median, n=177)" = "#DC2626", "Low (< median, n=178)" = "#1D4ED8"), name = NULL) +
  scale_fill_manual(values = c("High (>= median, n=177)" = "#DC2626", "Low (< median, n=178)" = "#1D4ED8"), guide = "none") +
  scale_x_continuous(breaks = seq(0, 10, 2), limits = c(0, 10)) +
  scale_y_continuous(limits = c(0, 1.02), breaks = seq(0, 1, 0.25)) +
  labs(x = NULL, y = "Overall Survival Probability") +
  annotate(
    "text", x = 9.8, y = 0.96, hjust = 1, vjust = 1, size = 2.35, fontface = "italic", colour = "#0F172A",
    label = sprintf("Log-rank P = %.4f\nHR/SD = %.3f (%.3f-%.3f)\nWald P = %.4f, q = %.3f",
                    km_stat$median_split_logrank_p, u_tpex$hr, u_tpex$lwr, u_tpex$upr, u_tpex$p, q_u_tpex)
  ) +
  theme_sci_pub(base_size = 8.0, legend_pos = "none") +
  theme_legend_inside("bottomleft", ncol = 1, text_size = 6.6) +
  theme(plot.margin = margin(2, 6, 1, 6))

yrs_vec <- c(0, 2, 4, 6, 8)
risk_exact <- rbindlist(lapply(yrs_vec, function(yr) {
  td <- yr * 365.25
  tcga_os5[, .(yr_x = yr, n_at_risk = sum(OS.time >= td, na.rm = TRUE)), by = .(grp_short = tpex_group)]
}))
risk_exact[, grp_short := factor(grp_short, levels = c("Low", "High"))]

p5A_risk <- ggplot(risk_exact, aes(x = yr_x, y = grp_short, label = n_at_risk, colour = grp_short)) +
  geom_text(size = 2.35, fontface = "bold") +
  scale_colour_manual(values = c("High" = "#DC2626", "Low" = "#1D4ED8"), guide = "none") +
  scale_x_continuous(breaks = c(0, 2, 4, 6, 8), limits = c(0, 10)) +
  labs(x = "Follow-up Time (Years)", y = "At risk") +
  theme_sci_pub(base_size = 7.6, legend_pos = "none") +
  theme(
    axis.line.y = element_blank(), axis.ticks.y = element_blank(),
    panel.grid.major = element_blank(), plot.margin = margin(0, 6, 2, 6)
  )

g5A <- patchwork::patchworkGrob((p5A_curve / p5A_risk) + plot_layout(heights = c(3.2, 1.0)))
p5A <- style_sci_panel(
  ggplot() + annotation_custom(g5A) + theme_void(), "A",
  "Median-Split Survival (N=355)",
  subtitle_text = "Deduplicated primary classic HCC (129 deaths)",
  title_size = 8.9, tag_size = 11.8, wrap_blackbox = TRUE, outer_margin = panel_margin, max_title_chars = 30L
)

# Panel 5B: Quartile-split (Q1-Q4) Kaplan-Meier curves
q4_dt <- fread(file.path(pdata_dir, "Fig5B_TCGA_quartile_KM_curves.tsv"))
q4_dt[, quartile := factor(quartile, levels = c("Q1 (Lowest)", "Q2", "Q3", "Q4 (Highest)"))]

p5B_base <- ggplot(q4_dt[time_years <= 10], aes(x = time_years, y = surv, colour = quartile)) +
  geom_step(linewidth = 0.75) +
  scale_colour_manual(values = c("Q1 (Lowest)" = "#1E3A8A", "Q2" = "#0284C7", "Q3" = "#F59E0B", "Q4 (Highest)" = "#DC2626"), name = NULL) +
  scale_x_continuous(breaks = seq(0, 10, 2), limits = c(0, 10)) +
  scale_y_continuous(limits = c(0, 1.02), breaks = seq(0, 1, 0.25)) +
  annotate(
    "text", x = 9.8, y = 0.96, hjust = 1, vjust = 1, size = 2.35, fontface = "italic", colour = "#0F172A",
    label = sprintf("Ordinal trend P = %.4f\n4-group log-rank P = %.4f",
                    km_stat$quartile_ordinal_trend_p, km_stat$quartile_split_logrank_p)
  ) +
  labs(x = "Follow-up Time (Years)", y = "Overall Survival Probability") +
  theme_sci_pub(base_size = 8.0, legend_pos = "none") +
  theme_legend_inside("bottomleft", ncol = 1, text_size = 6.6)
p5B <- style_sci_panel(
  p5B_base, "B", "Quartile Survival (Q1-Q4)",
  subtitle_text = "Dose-response across score quartiles",
  title_size = 8.9, tag_size = 11.8, outer_margin = panel_margin, max_title_chars = 28L
)

# Panel 5C: Clinical-adjusted natural cubic spline (df=3)
sp_curve <- fread(file.path(pdata_dir, "S7_Tpex_spline.tsv"))
lrt_dt   <- fread(file.path(pdata_dir, "Fig5_CD8_model_comparisons.tsv"))
nl_row   <- lrt_dt[scope == "complete_main" & comparison == "nonlinearity"]
nl_q     <- all_reg[test == "complete_main/nonlinearity", q_family]
tcga_cc  <- fread(file.path(rev_dir, "../revision_PONE_D_26_44485_20261116/results/tcga/complete_main_scores_and_outcome.tsv"))

p5C_base <- ggplot(sp_curve, aes(x = tpex_z, y = hr)) +
  geom_hline(yintercept = 1.0, linetype = "dashed", colour = "#64748B", linewidth = 0.42) +
  geom_ribbon(aes(ymin = lwr, ymax = upr), fill = "#0F766E", alpha = 0.18) +
  geom_line(colour = "#0F766E", linewidth = 0.88) +
  geom_rug(data = tcga_cc[tpex_z >= min(sp_curve$tpex_z) & tpex_z <= max(sp_curve$tpex_z)],
           aes(x = tpex_z), inherit.aes = FALSE, sides = "b", alpha = 0.25, colour = "#334155") +
  coord_cartesian(ylim = c(0.25, 2.6)) +
  annotate(
    "text", x = max(sp_curve$tpex_z), y = 2.48, hjust = 1, vjust = 1, size = 2.35, fontface = "italic", colour = "#0F172A",
    label = sprintf("Nonlinearity LRT P = %.4f (q = %.3f)\nAdjusted for age, sex & stage (n=331)", nl_row$p, nl_q)
  ) +
  labs(x = "Standardized Tpex-like Score (SD Units)", y = "Adjusted Hazard Ratio (vs Mean)") +
  theme_sci_pub(base_size = 8.0, legend_pos = "none")
p5C <- style_sci_panel(
  p5C_base, "C", "Adjusted Cubic Spline (df=3)",
  subtitle_text = "Pointwise 95% CI with tail uncertainty",
  title_size = 8.9, tag_size = 11.8, outer_margin = panel_margin, max_title_chars = 28L
)

# Panel 5D: Nested Concordance (Harrell C) & LRT Comparison vs Clinical & CD8A/CD8B (n=331)
c_app <- fread(file.path(rev_dir, "../revision_PONE_D_26_44485_20261116/results/tcga/apparent_harrell_c.tsv"))
c_sub <- c_app[scope == "complete_main" & model %in% c("clinical", "clinical_Tpex", "clinical_CD8", "clinical_CD8_TpexNoCD8")]
m_lbl <- c(
  "clinical" = "Age + Sex + Stage\n(Clinical baseline)",
  "clinical_Tpex" = "Clinical +\nTpex-like",
  "clinical_CD8" = "Clinical +\nCD8A/CD8B",
  "clinical_CD8_TpexNoCD8" = "Clinical + CD8 +\nTpex (no CD8A/B)"
)
c_sub[, mod_disp := factor(m_lbl[model], levels = rev(unname(m_lbl)))]
p_cd8   <- lrt_dt[scope == "complete_main" & comparison == "add_CD8", p]
p_tpex  <- lrt_dt[scope == "complete_main" & comparison == "add_Tpex", p]
p_over  <- lrt_dt[scope == "complete_main" & comparison == "add_TpexNoCD8_over_CD8", p]
dc_over <- lrt_dt[scope == "complete_main" & comparison == "add_TpexNoCD8_over_CD8", delta_c]

c_sub[, note_lbl := c(
  "clinical" = "Reference",
  "clinical_Tpex" = sprintf("LRT P=%.3f", p_tpex),
  "clinical_CD8" = sprintf("LRT P=%.4f*", p_cd8),
  "clinical_CD8_TpexNoCD8" = sprintf("+Tpex P=%.3f", p_over)
)[model]]

p5D_base <- ggplot(c_sub, aes(x = c, y = mod_disp, fill = model == "clinical_CD8")) +
  geom_col(width = 0.54, alpha = 0.85) +
  geom_text(aes(label = sprintf("C=%.3f (%s)", c, note_lbl)), hjust = -0.04, size = 2.20, fontface = "bold", colour = "#0F172A") +
  scale_fill_manual(values = c("TRUE" = "#0F766E", "FALSE" = "#475569"), guide = "none") +
  coord_cartesian(xlim = c(0.55, 0.785)) +
  labs(x = "Apparent Harrell C-index (n=331)", y = NULL) +
  theme_sci_pub(base_size = 8.0, legend_pos = "none") +
  theme(axis.text.y = element_text(size = 6.8, face = "bold"))
p5D <- style_sci_panel(
  p5D_base, "D", "Value Over CD8A/CD8B",
  subtitle_text = sprintf("+Tpex over CD8: Delta C = %+.4f", dc_over),
  title_size = 8.9, tag_size = 11.8, outer_margin = panel_margin, max_title_chars = 26L
)

fig5 <- (
  ((p5A | p5B) + plot_layout(widths = c(1.16, 1.0))) /
  ((p5C | p5D) + plot_layout(widths = c(1.0, 1.18)))
) + plot_layout(heights = c(1.18, 1.0)) +
  plot_annotation(theme = theme(plot.margin = margin(6, 8, 6, 8)))
save_plos_fig(fig5, 5, w_in = 7.50, h_in = 8.40)

# ==============================================================================
# FIGURE 6: Four Clinical-Label ICI Cohorts (695-Gene Common Background)
# ==============================================================================
cat("Rendering Figure 6...\n")
ici_pts <- fread(file.path(pdata_dir, "Fig6_patient_scores.tsv"))
ici_eff <- fread(file.path(pdata_dir, "Fig6_response_effects.tsv"))
het_dt  <- fread(file.path(pdata_dir, "ICI_4cohorts_random_effects_heterogeneity.tsv"))

# Panel 6A: GSE140901 pretreatment RCC-normalized PR (n=6) vs PD (n=8)
g14_pts <- ici_pts[cohort == "GSE140901" & variant == "common_norm" & endpoint == "PR_vs_PD"]
g14_eff <- ici_eff[cohort == "GSE140901" & variant == "common_norm" & endpoint == "PR_vs_PD" & score == "cxex"]
g14_sd  <- ici_eff[cohort == "GSE140901" & variant == "common_norm" & endpoint == "PR_vs_SD_PD" & score == "cxex"]
g14_pts[, grp_lbl := factor(ifelse(group == "R", "PR (n=6)", "PD (n=8)"), levels = c("PR (n=6)", "PD (n=8)"))]

p6A_raw <- sci_raincloud_panel(
  as.data.frame(g14_pts), x_col = "grp_lbl", y_col = "cxex",
  xlab = "", ylab = "CXCL13-Exhaustion Score (Common Bg)",
  stat_note = NULL, palette = "npg"
) +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.24))) +
  annotate(
    "text", x = 1.50, y = max(g14_pts$cxex) + 0.014, hjust = 0.5, vjust = 0,
    size = 2.15, fontface = "italic", colour = "#0F172A", lineheight = 0.94,
    label = sprintf("AUC = %.3f, P = %.4f\nfamily q = %.3f | SD-incl. AUC = %.3f",
                    g14_eff$auc, g14_eff$p, g14_eff$q_family, g14_sd$auc)
  ) +
  theme(
    panel.background = element_rect(fill = "#F1F5F9", colour = NA),
    panel.grid.major.y = element_line(colour = "#E2E8F0", linewidth = 0.35),
    axis.text.x = element_text(size = 7.4, face = "bold")
  )
p6A <- style_sci_panel(
  p6A_raw, "A", "GSE140901 Baseline ICI",
  subtitle_text = "Standard nCounter RCC normalization",
  title_size = 8.9, tag_size = 11.8, outer_margin = panel_margin, max_title_chars = 28L
)

# Panel 6B: GSE202069 published clinical RECIST cohort (8 R vs 9 NR)
g20_pts <- ici_pts[cohort == "GSE202069" & variant == "common_norm" & endpoint == "published_R_vs_NR"]
e20_tp  <- ici_eff[cohort == "GSE202069" & variant == "common_norm" & endpoint == "published_R_vs_NR" & score == "tpex"]
e20_cx  <- ici_eff[cohort == "GSE202069" & variant == "common_norm" & endpoint == "published_R_vs_NR" & score == "cxex"]

lbl_cx20 <- sprintf("CXCL13-exh.\nAUC = %.2f\n(P = %.3f)", e20_cx$auc, e20_cx$p)
lbl_tp20 <- sprintf("Tpex-like\nAUC = %.2f\n(P = %.3f)", e20_tp$auc, e20_tp$p)
g20_long <- rbind(
  g20_pts[, .(sample_id, group, prog = lbl_cx20, val = cxex)],
  g20_pts[, .(sample_id, group, prog = lbl_tp20, val = tpex)]
)
g20_long[, prog := factor(prog, levels = c(lbl_cx20, lbl_tp20))]
g20_long[, grp_lbl := factor(ifelse(group == "R", "RECIST R (n=8)", "RECIST NR (n=9)"),
                             levels = c("RECIST R (n=8)", "RECIST NR (n=9)"))]

p6B_base <- ggplot(g20_long, aes(x = prog, y = val, fill = grp_lbl, colour = grp_lbl)) +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "#94A3B8", linewidth = 0.38) +
  geom_violin(position = position_dodge(width = 0.72), width = 0.62, alpha = 0.22, trim = FALSE, linewidth = 0.25) +
  geom_boxplot(position = position_dodge(width = 0.72), width = 0.34, alpha = 0.32, outlier.shape = NA, linewidth = 0.42) +
  geom_point(position = position_jitterdodge(jitter.width = 0.06, dodge.width = 0.72, seed = 42), size = 1.85, alpha = 0.92) +
  scale_fill_manual(values = c("RECIST R (n=8)" = "#E64B35", "RECIST NR (n=9)" = "#4DBBD5"), name = NULL) +
  scale_colour_manual(values = c("RECIST R (n=8)" = "#E64B35", "RECIST NR (n=9)" = "#0284C7"), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.18))) +
  labs(x = NULL, y = "Common-Background Score") +
  theme_sci_pub(base_size = 8.0, legend_pos = "none") +
  theme_legend_inside("topleft", ncol = 1, text_size = 6.7) +
  theme(
    panel.background = element_rect(fill = "#F1F5F9", colour = NA),
    panel.grid.major.y = element_line(colour = "#E2E8F0", linewidth = 0.35),
    axis.text.x = element_text(size = 6.9, face = "bold", lineheight = 0.92)
  )
p6B <- style_sci_panel(
  p6B_base, "B", "GSE202069 RECIST (n=17)",
  subtitle_text = sprintf("Published clinical labels (q = %.3f)", e20_cx$q_family),
  title_size = 8.9, tag_size = 11.8, outer_margin = panel_margin, max_title_chars = 28L
)

# Panel 6C: THE SINGLE Main-Figure Zebra Forest Plot across the 4 independent ICI cohorts
for_src <- ici_eff[family == "ici_primary" & score == "cxex"]
coh_order <- c("GSE140901", "GSE202069", "GSE279750", "GSE215011")
for_src[, cohort := factor(cohort, levels = coh_order)]
setorder(for_src, cohort)
regimen_sub <- setNames(
  c("Baseline PD-1/L1", "Anti-PD-1 RECIST", "Anti-PD-L1", "Baseline Nivo"),
  coh_order
)
for_df6 <- data.frame(
  cohort_2l = sprintf("%s (n=%d)\n%s", as.character(for_src$cohort), for_src$n_r + for_src$n_nr,
                      unname(regimen_sub[as.character(for_src$cohort)])),
  est    = for_src$auc,
  low    = for_src$auc_lwr,
  high   = for_src$auc_upr,
  p_txt  = sprintf("\nP=%.2f, q=%.2f", for_src$p, for_src$q_family),
  stringsAsFactors = FALSE
)
het_cx <- het_dt[score == "cxex"]

p6C_raw <- suppressMessages(
  sci_forest_table_grob(
    for_df6, label_col = "cohort_2l", sub_col = NULL, n_col = NULL,
    est_col = "est", low_col = "low", high_col = "high", p_col = "p_txt",
    null_val = 0.50, log_scale = FALSE, xlab = "Empirical AUC (95% CI)"
  ) +
  scale_x_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1.0), labels = c("0.0", "0.25", "0.5", "0.75", "1.0")) +
  theme(
    panel.background = element_rect(fill = "#F8FAFC", colour = NA),
    axis.text.x = element_text(size = 6.7),
    axis.text.y.left = element_text(size = 6.6, face = "bold", lineheight = 0.90),
    axis.text.y.right = element_text(size = 6.1, lineheight = 0.90)
  )
)
p6C <- style_sci_panel(
  p6C_raw, "C", "Exhaustion Across 4 Cohorts",
  subtitle_text = sprintf("I2 = %.1f%%, tau2 = %.3f (Q P = %.3f)",
                          het_cx$I2_percent, het_cx$tau2_auc_scale, het_cx$p_heterogeneity),
  title_size = 8.9, tag_size = 11.8, outer_margin = panel_margin, max_title_chars = 28L
)

# Panel 6D: Multi-cohort & published benchmark marker dot-heatmap
bench_scores <- c("tpex", "cxex", "cxcl13", "cd8", "lag3", "pdcd1", "ace2", "rnase1")
score_disp6 <- c(
  "tpex" = "Tpex-like", "cxex" = "CXCL13-exh.",
  "cxcl13" = "CXCL13 gene", "cd8" = "CD8A/CD8B",
  "lag3" = "LAG3 (Hsu)", "pdcd1" = "PDCD1 (Hsu)",
  "ace2" = "ACE2 (Xie)", "rnase1" = "RNASE1 (Liu)"
)
grid6D <- CJ(cohort = coh_order, score = bench_scores)
eff_comm <- ici_eff[variant == "common_norm" & endpoint %in% c("PR_vs_PD", "published_R_vs_NR"),
                    .(cohort, score, cliff_c = cliff, p_c = p)]
eff_plat <- ici_eff[variant == "platform_norm" & endpoint %in% c("PR_vs_PD", "published_R_vs_NR") &
                    score %in% c("lag3", "pdcd1", "ace2", "rnase1"),
                    .(cohort, score, cliff_p = cliff, p_p = p)]
m6D <- merge(grid6D, eff_comm, by = c("cohort", "score"), all.x = TRUE)
m6D <- merge(m6D, eff_plat, by = c("cohort", "score"), all.x = TRUE)
m6D[, `:=`(cliff_use = fifelse(!is.na(cliff_c), cliff_c, cliff_p),
           p_use     = fifelse(!is.na(p_c), p_c, p_p))]
m6D[, is_nd := is.na(cliff_use)]
m6D[, row_lbl := factor(score_disp6[score], levels = rev(unname(score_disp6)))]
m6D[, col_lbl := factor(cohort, levels = coh_order)]

p6D_base <- ggplot(m6D, aes(x = col_lbl, y = row_lbl)) +
  geom_tile(fill = "#F1F5F9", colour = "#CBD5E1", linewidth = 0.36) +
  geom_point(
    data = m6D[is_nd == FALSE],
    aes(size = pmin(-log10(pmax(p_use, 1e-4)), 3.0), fill = cliff_use),
    shape = 21, colour = "#0F172A", stroke = 0.38
  ) +
  geom_text(
    data = m6D[is_nd == FALSE & p_use < 0.05],
    aes(label = ifelse(p_use < 0.01, "**", "*")),
    size = 2.6, fontface = "bold", colour = "#0F172A", vjust = 0.75
  ) +
  geom_text(
    data = m6D[is_nd == TRUE],
    label = "-", size = 2.6, fontface = "bold", colour = "#94A3B8"
  ) +
  scale_fill_gradient2(low = "#2166AC", mid = "#FFFFFF", high = "#B2182B",
                       midpoint = 0, limits = c(-1, 1), name = "Cliff's\ndelta") +
  scale_size_continuous(range = c(2.0, 5.8), breaks = c(0.5, 1.3, 2.5), name = "-log10(P)") +
  labs(x = NULL, y = NULL) +
  theme_sci_pub(base_size = 7.8, legend_pos = "right") +
  theme(
    axis.text.y = element_text(face = "bold", size = 6.7),
    axis.text.x = element_text(angle = 28, hjust = 1, size = 6.7, face = "bold"),
    legend.key.size = unit(2.5, "mm"),
    legend.title = element_text(size = 6.5, face = "bold"),
    legend.text = element_text(size = 6.2),
    panel.grid.major = element_blank()
  )
p6D <- style_sci_panel(
  p6D_base, "D", "Reference Marker Matrix",
  subtitle_text = "Cliff's delta (* P<0.05; '-' absent)",
  title_size = 8.9, tag_size = 11.8, outer_margin = panel_margin, max_title_chars = 26L
)

fig6 <- (
  ((free_sci_left(p6A) | p6B) + plot_layout(widths = c(1.0, 1.15))) /
  ((p6C | p6D) + plot_layout(widths = c(1.12, 1.08)))
) + plot_layout(heights = c(1.04, 1.06)) +
  plot_annotation(theme = theme(plot.margin = margin(6, 8, 6, 8)))
save_plos_fig(fig6, 6, w_in = 7.50, h_in = 8.30)
