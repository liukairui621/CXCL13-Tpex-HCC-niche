#!/usr/bin/env Rscript
# ==============================================================================
# agy_r1_enhancements.R
# Deterministic R1 Enhancements for Manuscript PONE-D-26-44485:
#   1. Complete 16-cluster T/NK functional marker & tissue-site table (defining Tumor_T1-T7 & Tumor_T5)
#   2. Multi-gene published CD8 T-cell reference benchmark discrimination (Zheng 2021 / Miller 2019 holdout & full)
#   3. Independent HCC droplet scRNA-seq cohort validation in GSE151530 (25 unique HCC patients, 50,023 HCC cells,
#      17,348 T cells): compartment CXCL13/CXCR5 UMI & >=2 UMI ambient decay + Tpex-like vs CXCL13+ T state replication
#   4. TCGA-LIHC (N=355 deduplicated primary classic HCC) median & quartile KM log-rank/curves + HR per 1 IQR
#   5. Four-cohort ICI (695-gene common background) descriptive random-effects heterogeneity (I^2, tau^2, Cochran Q)
# ==============================================================================

options(stringsAsFactors = FALSE)
set.seed(20261201L)

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(Seurat)
  library(survival)
})

if (!requireNamespace("harmony", quietly = TRUE)) {
  .libPaths(unique(c(.libPaths(), "./r_library")))
}
suppressPackageStartupMessages(library(harmony))

proj_root <- "."
rev_1116  <- file.path(proj_root, "new/revision_PONE_D_26_44485_20261116")
rev_1201  <- file.path(proj_root, "new/PONE_D_26_44485_Revision_20261201")
out_dir   <- file.path(rev_1201, "results_agy_r1")
plot_dir  <- file.path(rev_1201, "plot_data")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

log_msg <- function(...) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), paste0(...)), flush = TRUE)
}

export_tsv <- function(dt, fname, also_plot = FALSE) {
  fwrite(dt, file.path(out_dir, fname), sep = "\t", na = "NA")
  if (also_plot) fwrite(dt, file.path(plot_dir, fname), sep = "\t", na = "NA")
}

# ------------------------------------------------------------------------------
# PART 1: GSE149614 16-Cluster Functional Annotation & Multi-Gene Benchmark Panels
# ------------------------------------------------------------------------------
log_msg("Part 1: Loading archived GSE149614 T/NK object for functional annotation & multi-gene discrimination...")
tnk <- readRDS(file.path(proj_root, "tnk_annotated.rds"))
counts_tnk <- LayerData(tnk, assay = "RNA", layer = "counts")
data_tnk   <- LayerData(tnk, assay = "RNA", layer = "data")
meta_tnk   <- as.data.table(tnk[[]], keep.rownames = "cell")
stopifnot(identical(meta_tnk$cell, colnames(counts_tnk)), nrow(meta_tnk) == 25129L)

anno_markers <- c(
  "CD3D", "CD3E", "CD4", "CD8A", "CD8B", "FOXP3", "IL2RA", "MKI67", "TOP2A", "NCAM1", "KLRF1",
  "TCF7", "LEF1", "SLAMF6", "IL7R", "CCR7", "SELL", "GZMK", "CXCR3", "XCL1",
  "PDCD1", "TOX", "TIGIT", "HAVCR2", "LAG3", "CTLA4", "ENTPD1", "LAYN",
  "CXCL13", "CXCR5", "ICOS", "GZMB", "PRF1", "GNLY", "IFNG"
)
anno_markers <- intersect(anno_markers, rownames(counts_tnk))

# Functional biological labels for all 16 clusters (explicitly defining Tumor_T1-T7 & Tumor_T5)
functional_map <- c(
  "Tn_Tcm"       = "Naive/central-memory T (CCR7+ IL7R+ TCF7+)",
  "Tcm"          = "Central/effector-memory CD8 T (CD8A/B+ IL7R+ GZMK+)",
  "Tpex_like"    = "Tpex-like T cluster (TCF7+ IL7R+ SLAMF6+ PDCD1+ TOX+ GZMB-low)",
  "Early_Tex"    = "Intermediate/NK-like exhausted T (TOX+ TIGIT+ XCL1+ NCAM1-low/mod)",
  "Terminal_Tex" = "Cytotoxic/terminally exhausted CD8 T (GZMB-high PRF1-high HAVCR2+)",
  "Treg"         = "Regulatory CD4 T (FOXP3+ IL2RA+ TIGIT-high CXCL13+)",
  "Cycling_T"    = "Proliferating exhausted T (MKI67+ TOP2A+ PDCD1+ CXCL13+)",
  "Tumor_T1"     = "Tumor-associated memory/helper-mixed T (IL7R+ CCR7+ TIGIT+ CXCL13-low)",
  "Tumor_T2"     = "Tumor-associated IL7R+ CD8 memory T (CD8A/B+ IL7R+ GZMB-low)",
  "Tumor_T3"     = "Tumor-associated CD8/CD4 mixed effector T (CD8A+ GZMB+ low-MKI67)",
  "Tumor_T4"     = "Tumor-associated cytotoxic-memory CD8 T (CCR7+ IL7R+ GZMB+ TIGIT+)",
  "Tumor_T5"     = "Tumor-enriched CXCL13+ CD8 exhausted-like T (CD8A/B+ CXCL13+ TIGIT+ PDCD1+)",
  "Tumor_T6"     = "Minor low-UMI stressed/T subset (3 donors, low transcript capture)",
  "Tumor_T7"     = "Donor-restricted minor T subset (1 donor, low transcript capture)",
  "NK"           = "Cytotoxic NK/NKT-like subset (1 donor, CD8A+ GZMB+ PRF1+)",
  "NK_dim"       = "Minor low-UMI NK-like subset (1 donor)"
)

cluster_order <- names(functional_map)
meta_tnk[, seurat_cluster_id := as.character(seurat_clusters)]

# Summary per cluster (counts, donors, tissue distribution, CXCL13/CXCR5 detection)
clus_summary <- meta_tnk[, .(
  seurat_cluster = unique(seurat_cluster_id)[1],
  n_cells        = .N,
  n_donors       = uniqueN(patient),
  n_tumor        = sum(site == "Tumor"),
  n_adjacent     = sum(site == "Normal"),
  n_pvtt         = sum(site == "PVTT"),
  n_lymph_node   = sum(site == "Lymph"),
  pct_tumor      = 100 * mean(site == "Tumor"),
  median_umi     = as.numeric(median(nCount_RNA)),
  median_genes   = as.numeric(median(nFeature_RNA))
), by = cellstate]
clus_summary[, functional_annotation := functional_map[cellstate]]

cx13_vec <- as.numeric(counts_tnk["CXCL13", ])
cxr5_vec <- as.numeric(counts_tnk["CXCR5", ])
cd8_vec  <- as.numeric(counts_tnk["CD8A", ] + counts_tnk["CD8B", ] > 0 & counts_tnk["CD4", ] == 0)
cd4_vec  <- as.numeric(counts_tnk["CD4", ] > 0 & (counts_tnk["CD8A", ] + counts_tnk["CD8B", ]) == 0)

meta_tnk[, `:=`(cx13_pos = cx13_vec >= 1, cx13_ge2 = cx13_vec >= 2, cxr5_pos = cxr5_vec >= 1,
                cd8_only = cd8_vec == 1, cd4_only = cd4_vec == 1)]
det_extra <- meta_tnk[, .(
  n_cxcl13_ge1   = sum(cx13_pos),
  pct_cxcl13_ge1 = 100 * mean(cx13_pos),
  n_cxcl13_ge2   = sum(cx13_ge2),
  pct_cxcl13_ge2 = 100 * mean(cx13_ge2),
  n_cxcr5_ge1    = sum(cxr5_pos),
  pct_cxcr5_ge1  = 100 * mean(cxr5_pos),
  pct_cd8_only   = 100 * mean(cd8_only),
  pct_cd4_only   = 100 * mean(cd4_only)
), by = cellstate]

clus_summary <- merge(clus_summary, det_extra, by = "cellstate", sort = FALSE)
clus_summary[, cellstate := factor(cellstate, levels = cluster_order)]
setorder(clus_summary, cellstate)
export_tsv(clus_summary, "GSE149614_TNK_16clusters_functional_annotation.tsv", also_plot = TRUE)

# Marker matrix (average log-normalized expression & detection % across 16 clusters) for Fig 1B & S2
marker_rows <- list()
for (st in cluster_order) {
  idx <- which(meta_tnk$cellstate == st)
  sub_c <- counts_tnk[anno_markers, idx, drop = FALSE]
  sub_d <- data_tnk[anno_markers, idx, drop = FALSE]
  marker_rows[[st]] <- data.table(
    cellstate      = st,
    functional_tag = functional_map[[st]],
    gene           = anno_markers,
    mean_lognorm   = as.numeric(Matrix::rowMeans(sub_d)),
    pct_expressing = 100 * as.numeric(Matrix::rowMeans(sub_c > 0))
  )
}
marker_dt <- rbindlist(marker_rows)
marker_dt[, z_mean_lognorm := as.numeric(scale(mean_lognorm)), by = gene]
export_tsv(marker_dt, "Fig1B_TNK_16clusters_marker_matrix.tsv", also_plot = TRUE)

# Multi-gene published CD8 T-cell reference benchmarks (strict holdout excluding ALL original defining genes!)
# Original defining genes excluded from holdout sets:
orig_def <- c("TCF7", "SLAMF6", "CCR7", "IL7R", "SELL", "LEF1", "CD8A", "CD8B",
              "PDCD1", "TOX", "HAVCR2", "TIGIT", "LAG3", "CTLA4", "GZMB", "PRF1", "NKG7")

bench_sets <- list(
  # Bidirectional Progenitor/Early-Dysfunctional vs Terminal Cytotoxic-Exhausted (Miller 2019 / Zheng 2021 non-overlapping)
  Holdout_Prog_vs_Term = list(
    up   = intersect(c("ID3", "BACH2", "SATB1", "MYB", "CXCR3", "CD28", "GZMK", "XCL1", "CD27", "BTLA", "CD200", "EEF1A1"), rownames(counts_tnk)),
    down = intersect(c("ENTPD1", "LAYN", "CX3CR1", "FGFBP2", "KLRG1", "GNLY", "GZMH", "GZMA", "PRDM1", "ID2"), rownames(counts_tnk))
  ),
  # Bidirectional Antigen-Experienced Dysfunctional/Effector-Memory vs Resting Naive (Zheng 2021 non-overlapping)
  Holdout_AgExp_vs_Naive = list(
    up   = intersect(c("GZMK", "CXCR3", "EOMES", "DUSP2", "CCL4", "CCL5", "CST7", "HCST", "CD74", "HLA-DRA", "HLA-DRB1", "XCL1"), rownames(counts_tnk)),
    down = intersect(c("MAL", "NOSIP", "FHIT", "CCR9", "ACTN1", "NELL2", "LRRN3", "BACH2"), rownames(counts_tnk))
  ),
  # Full published Stem-like/Tpex vs Terminal-Exhausted contrast (including canonical markers for biological context)
  Full_StemTpex_vs_Term = list(
    up   = intersect(c("TCF7", "SLAMF6", "IL7R", "CCR7", "SELL", "LEF1", "ID3", "SATB1", "GZMK", "XCL1", "CD27", "CD28"), rownames(counts_tnk)),
    down = intersect(c("GZMB", "PRF1", "HAVCR2", "ENTPD1", "LAYN", "CX3CR1", "FGFBP2", "GNLY", "GZMH", "PRDM1"), rownames(counts_tnk))
  ),
  # Full Exhaustion/Checkpoint module (distinguishing Tpex/Tex from resting Tn/Tcm)
  Full_Exhaustion_Module = list(
    up   = intersect(c("PDCD1", "TOX", "TIGIT", "LAG3", "CTLA4", "HAVCR2", "ENTPD1", "RGS1", "DUSP4", "NR4A2"), rownames(counts_tnk)),
    down = character(0)
  )
)

stopifnot(
  length(intersect(unlist(bench_sets$Holdout_Prog_vs_Term), orig_def)) == 0L,
  length(intersect(unlist(bench_sets$Holdout_AgExp_vs_Naive), orig_def)) == 0L
)

# Compute cell-level bidirectional scores on log-normalized expression
score_bidir <- function(mat, up_g, down_g) {
  u <- if (length(up_g)) as.numeric(Matrix::colMeans(mat[up_g, , drop = FALSE])) else rep(0, ncol(mat))
  d <- if (length(down_g)) as.numeric(Matrix::colMeans(mat[down_g, , drop = FALSE])) else rep(0, ncol(mat))
  u - d
}

for (bn in names(bench_sets)) {
  meta_tnk[, (bn) := score_bidir(data_tnk, bench_sets[[bn]]$up, bench_sets[[bn]]$down)]
}

rank_auc <- function(a, b) {
  r <- rank(c(a, b), ties.method = "average")
  na <- length(a)
  (sum(r[seq_len(na)]) - na * (na + 1) / 2) / (na * length(b))
}

exact_paired_sign_p <- function(diffs) {
  diffs <- diffs[is.finite(diffs)]
  if (length(diffs) < 3L) return(NA_real_)
  signs <- as.matrix(expand.grid(rep(list(c(-1, 1)), length(diffs))))
  mean(abs(as.numeric(signs %*% diffs)) >= abs(sum(diffs)) - 1e-12)
}

comparators <- c("Tn_Tcm", "Tcm", "Early_Tex", "Terminal_Tex")
bench_donor_rows <- list()
bench_sum_rows   <- list()

for (sc_name in c("tumor_only", "all_sites")) {
  sub_dt <- if (sc_name == "tumor_only") meta_tnk[site == "Tumor"] else meta_tnk
  for (comp in comparators) {
    pair_dt <- sub_dt[cellstate %in% c("Tpex_like", comp)]
    cnt <- dcast(pair_dt[, .N, by = .(patient, cellstate)], patient ~ cellstate, value.var = "N", fill = 0L)
    if (!("Tpex_like" %in% names(cnt))) cnt[, Tpex_like := 0L]
    if (!(comp %in% names(cnt))) cnt[, (comp) := 0L]
    elig_pat <- cnt[Tpex_like >= 10L & get(comp) >= 10L, patient]
    for (bn in names(bench_sets)) {
      if (length(elig_pat) == 0L) next
      d_each <- pair_dt[patient %in% elig_pat, {
        a <- get(bn)[cellstate == "Tpex_like"]
        b <- get(bn)[cellstate == comp]
        .(n_tpex = length(a), n_comp = length(b),
          mean_tpex = mean(a), mean_comp = mean(b),
          diff = mean(a) - mean(b), auc = rank_auc(a, b))
      }, by = patient]
      d_each[, `:=`(scope = sc_name, comparator = comp, benchmark = bn)]
      bench_donor_rows[[length(bench_donor_rows) + 1L]] <- d_each
      bench_sum_rows[[length(bench_sum_rows) + 1L]] <- data.table(
        scope = sc_name, comparator = comp, benchmark = bn,
        n_up_genes = length(bench_sets[[bn]]$up),
        n_down_genes = length(bench_sets[[bn]]$down),
        paired_donors = nrow(d_each),
        mean_diff = mean(d_each$diff),
        median_diff = median(d_each$diff),
        median_auc = median(d_each$auc),
        min_auc = min(d_each$auc),
        max_auc = max(d_each$auc),
        p_exact_paired = exact_paired_sign_p(d_each$diff)
      )
    }
  }
}
bench_donor_dt <- rbindlist(bench_donor_rows)
bench_sum_dt   <- rbindlist(bench_sum_rows)
bench_sum_dt[, q_bh_within_scope := p.adjust(p_exact_paired, method = "BH"), by = scope]
export_tsv(bench_donor_dt, "Fig2_multigene_benchmark_by_donor.tsv", also_plot = TRUE)
export_tsv(bench_sum_dt, "GSE149614_multigene_benchmark_summary.tsv", also_plot = TRUE)

rm(tnk, counts_tnk, data_tnk)
gc()

# ------------------------------------------------------------------------------
# PART 2: Independent HCC Single-Cell Validation in GSE151530 (Ma et al., J Hepatol 2021)
# ------------------------------------------------------------------------------
log_msg("Part 2: Running independent HCC single-cell validation in GSE151530...")
g15_dat  <- "data/GSE151530"
g15_meta <- "data/GSE151530/GSE151530_info.gz"

info15 <- fread(cmd = paste("gzip -dc", shQuote(g15_meta)))
genes15 <- fread(cmd = paste("gzip -dc", shQuote(file.path(g15_dat, "GSE151530_genes.tsv.gz"))), header = FALSE)
bcs15   <- fread(cmd = paste("gzip -dc", shQuote(file.path(g15_dat, "GSE151530_barcodes.tsv.gz"))), header = FALSE)[[1]]
mat15   <- Matrix::readMM(gzfile(file.path(g15_dat, "GSE151530_matrix.mtx.gz")))
if (nrow(mat15) != nrow(genes15)) mat15 <- Matrix::t(mat15)
mat15 <- as(mat15, "dgCMatrix")
rownames(mat15) <- make.unique(genes15[[2]])
colnames(mat15) <- bcs15

# Restrict strictly to HCC biospecimens (Sample prefix "H"; exclude iCCA "C")
# Aggregate patient_id = sub("[a-z]$", "", Sample) to strictly prevent serial-biopsy pseudo-replication (C8)
info_hcc <- info15[grepl("^H", Sample) & Cell %in% colnames(mat15)]
info_hcc[, patient_id := sub("[a-z]$", "", Sample)]
mat_hcc <- mat15[, info_hcc$Cell, drop = FALSE]
rm(mat15)
gc()

log_msg(sprintf("GSE151530 HCC cells loaded: %d cells across %d samples from %d unique HCC patients",
                ncol(mat_hcc), uniqueN(info_hcc$Sample), uniqueN(info_hcc$patient_id)))

# 2A. Compartment-level CXCL13 & CXCR5 source & >=2 UMI ambient sensitivity in GSE151530
cx13_15 <- if ("CXCL13" %in% rownames(mat_hcc)) as.numeric(mat_hcc["CXCL13", ]) else rep(0, ncol(mat_hcc))
cxr5_15 <- if ("CXCR5"  %in% rownames(mat_hcc)) as.numeric(mat_hcc["CXCR5", ])  else rep(0, ncol(mat_hcc))
info_hcc[, `:=`(cxcl13_umi = cx13_15, cxcr5_umi = cxr5_15)]

comp15_dt <- info_hcc[, .(
  n_cells          = .N,
  n_patients       = uniqueN(patient_id),
  n_samples        = uniqueN(Sample),
  total_cxcl13_umi = sum(cxcl13_umi),
  n_cxcl13_ge1     = sum(cxcl13_umi >= 1),
  n_cxcl13_ge2     = sum(cxcl13_umi >= 2),
  pct_cxcl13_ge1   = 100 * mean(cxcl13_umi >= 1),
  pct_cxcl13_ge2   = 100 * mean(cxcl13_umi >= 2),
  n_cxcr5_ge1      = sum(cxcr5_umi >= 1),
  pct_cxcr5_ge1    = 100 * mean(cxcr5_umi >= 1)
), by = Type]
comp15_dt[, `:=`(
  share_total_cxcl13_umi = 100 * total_cxcl13_umi / sum(total_cxcl13_umi),
  share_cells_ge1        = 100 * n_cxcl13_ge1 / sum(n_cxcl13_ge1),
  share_cells_ge2        = 100 * n_cxcl13_ge2 / sum(n_cxcl13_ge2),
  retention_ge2_pct      = fifelse(n_cxcl13_ge1 > 0, 100 * n_cxcl13_ge2 / n_cxcl13_ge1, 0)
)]
setorder(comp15_dt, -total_cxcl13_umi)
export_tsv(comp15_dt, "GSE151530_HCC_compartment_CXCL13_validation.tsv", also_plot = TRUE)

# 2B. Recluster GSE151530 HCC T cells (17,348 cells) with patient-level Harmony to validate Tpex-like vs CXCL13+ states
t_idx <- which(info_hcc$Type == "T cells")
t_meta15 <- as.data.frame(info_hcc[t_idx])
rownames(t_meta15) <- t_meta15$Cell
seu15_t <- CreateSeuratObject(counts = mat_hcc[, t_idx, drop = FALSE], meta.data = t_meta15, min.cells = 3, min.features = 100)
seu15_t[["percent.mt"]] <- PercentageFeatureSet(seu15_t, pattern = "^MT-")
seu15_t <- subset(seu15_t, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 15)
seu15_t <- NormalizeData(seu15_t, verbose = FALSE)
seu15_t <- FindVariableFeatures(seu15_t, nfeatures = 2000, verbose = FALSE)
seu15_t <- ScaleData(seu15_t, verbose = FALSE)
seu15_t <- RunPCA(seu15_t, npcs = 30, verbose = FALSE)
seu15_t <- RunHarmony(seu15_t, group.by.vars = "patient_id", verbose = FALSE)
seu15_t <- FindNeighbors(seu15_t, reduction = "harmony", dims = 1:20, verbose = FALSE)
seu15_t <- FindClusters(seu15_t, resolution = 0.5, verbose = FALSE)
seu15_t <- RunUMAP(seu15_t, reduction = "harmony", dims = 1:20, verbose = FALSE)

c15 <- LayerData(seu15_t, assay = "RNA", layer = "counts")
d15 <- LayerData(seu15_t, assay = "RNA", layer = "data")
m15 <- as.data.table(seu15_t[[]], keep.rownames = "cell")
umap15 <- as.data.table(Embeddings(seu15_t, "umap"), keep.rownames = "cell")
setnames(umap15, c("cell", "UMAP_1", "UMAP_2"))
m15 <- merge(m15, umap15, by = "cell", sort = FALSE)
stopifnot(identical(m15$cell, colnames(d15)))

# Score identical Tpex-like & CXCL13-exhaustion module definitions on GSE151530 T cells
tpex_up15   <- intersect(c("TCF7", "SLAMF6", "IL7R", "CCR7", "SELL", "CD8A", "CD8B"), rownames(d15))
tpex_down15 <- intersect(c("GZMB", "PRF1", "HAVCR2", "TIGIT"), rownames(d15))
cxex_up15   <- intersect(c("CXCL13", "CXCR3", "LAG3", "PDCD1", "TOX", "TIGIT", "HAVCR2"), rownames(d15))

m15[, `:=`(
  tpex_module = score_bidir(d15, tpex_up15, tpex_down15),
  cxex_module = score_bidir(d15, cxex_up15, character(0)),
  cxcl13_umi  = as.numeric(c15["CXCL13", ]),
  cxcr5_umi   = if ("CXCR5" %in% rownames(c15)) as.numeric(c15["CXCR5", ]) else 0,
  tcf7_expr   = as.numeric(d15["TCF7", ]),
  il7r_expr   = as.numeric(d15["IL7R", ]),
  slamf6_expr = as.numeric(d15["SLAMF6", ]),
  pdcd1_expr  = as.numeric(d15["PDCD1", ]),
  tox_expr    = as.numeric(d15["TOX", ]),
  gzmb_expr   = as.numeric(d15["GZMB", ]),
  foxp3_expr  = as.numeric(d15["FOXP3", ]),
  mki67_expr  = as.numeric(d15["MKI67", ]),
  cd8_expr    = as.numeric(Matrix::colMeans(d15[c("CD8A", "CD8B"), , drop = FALSE])),
  cd4_expr    = as.numeric(d15["CD4", ])
)]

# Summarize GSE151530 T-cell clusters objectively
g15_clus <- m15[, .(
  n_cells        = .N,
  n_patients     = uniqueN(patient_id),
  mean_cd8       = mean(cd8_expr),
  mean_cd4       = mean(cd4_expr),
  mean_foxp3     = mean(foxp3_expr),
  mean_mki67     = mean(mki67_expr),
  mean_tcf7      = mean(tcf7_expr),
  mean_il7r      = mean(il7r_expr),
  mean_slamf6    = mean(slamf6_expr),
  mean_pdcd1     = mean(pdcd1_expr),
  mean_tox       = mean(tox_expr),
  mean_gzmb      = mean(gzmb_expr),
  mean_tpex_mod  = mean(tpex_module),
  mean_cxex_mod  = mean(cxex_module),
  n_cxcl13_ge1   = sum(cxcl13_umi >= 1),
  pct_cxcl13_ge1 = 100 * mean(cxcl13_umi >= 1),
  n_cxcl13_ge2   = sum(cxcl13_umi >= 2),
  pct_cxcl13_ge2 = 100 * mean(cxcl13_umi >= 2),
  pct_cxcr5_ge1  = 100 * mean(cxcr5_umi >= 1),
  total_cxcl13_umi = sum(cxcl13_umi)
), by = seurat_clusters]

# Annotate GSE151530 T-cell states reproducibly based on lineage + state markers
g15_clus[, state_label := {
  lbl <- character(.N)
  for (i in seq_len(.N)) {
    if (mean_mki67[i] > 0.5) {
      lbl[i] <- paste0("C", seurat_clusters[i], "_Cycling_T")
    } else if (mean_foxp3[i] > 0.45) {
      lbl[i] <- paste0("C", seurat_clusters[i], "_Treg")
    } else if (mean_cd8[i] >= mean_cd4[i] && mean_tcf7[i] > 0.25 && mean_pdcd1[i] > 0.15 && mean_gzmb[i] < median(mean_gzmb)) {
      lbl[i] <- paste0("C", seurat_clusters[i], "_CD8_Tpex_like")
    } else if (pct_cxcl13_ge1[i] > 12 && mean_cd8[i] >= mean_cd4[i]) {
      lbl[i] <- paste0("C", seurat_clusters[i], "_CXCL13_CD8_Tex")
    } else if (pct_cxcl13_ge1[i] > 10 && mean_cd4[i] > mean_cd8[i]) {
      lbl[i] <- paste0("C", seurat_clusters[i], "_CXCL13_CD4_Th")
    } else if (mean_gzmb[i] > 1.2 && mean_cd8[i] >= mean_cd4[i]) {
      lbl[i] <- paste0("C", seurat_clusters[i], "_Cytotoxic_CD8")
    } else if (mean_tcf7[i] > 0.35 && mean_il7r[i] > 0.8 && mean_pdcd1[i] <= 0.15) {
      lbl[i] <- paste0("C", seurat_clusters[i], "_Tn_Tcm")
    } else {
      lbl[i] <- paste0("C", seurat_clusters[i], "_Memory_Effector_T")
    }
  }
  lbl
}]
setorder(g15_clus, seurat_clusters)
export_tsv(g15_clus, "GSE151530_HCC_Tcell_clusters_validation.tsv", also_plot = TRUE)

# Patient-level summary in GSE151530 (strictly 1 row per independent HCC patient, C8-compliant)
m15 <- merge(m15, g15_clus[, .(seurat_clusters, state_label)], by = "seurat_clusters", sort = FALSE)
g15_pat <- m15[, .(
  n_t_cells         = .N,
  n_samples_pooled  = uniqueN(Sample),
  pct_tpex_like     = 100 * mean(grepl("Tpex_like", state_label)),
  pct_cxcl13_pos_t  = 100 * mean(cxcl13_umi >= 1),
  mean_tpex_module  = mean(tpex_module),
  mean_cxex_module  = mean(cxex_module)
), by = patient_id]
setorder(g15_pat, -n_t_cells)
export_tsv(g15_pat, "GSE151530_HCC_patient_level_T_summary.tsv", also_plot = TRUE)
export_tsv(m15[, .(cell, patient_id, Sample, seurat_clusters, state_label, UMAP_1, UMAP_2,
                   tpex_module, cxex_module, cxcl13_umi, cxcr5_umi)],
           "Fig2D_GSE151530_Tcell_UMAP_and_scores.tsv.gz", also_plot = TRUE)

rm(seu15_t, c15, d15, mat_hcc)
gc()

# ------------------------------------------------------------------------------
# PART 3: TCGA-LIHC (N=355) Median & Quartile KM Log-Rank + HR per 1 IQR
# ------------------------------------------------------------------------------
log_msg("Part 3: Computing TCGA-LIHC (N=355) exact median/quartile KM log-rank & HR per 1 IQR...")
tcga_full <- fread(file.path(rev_1116, "lock/TCGA_patient_map.tsv"), na.strings = "NA")
expr_tcga <- fread(file.path(proj_root, "data/TCGA_LIHC/TCGA_LIHC_expression.gz"), check.names = FALSE)
mat_tcga  <- as.matrix(expr_tcga[, tcga_full$sample, with = FALSE])
rownames(mat_tcga) <- expr_tcga[[1]]

suppressPackageStartupMessages(library(singscore))
ranks_tcga <- rankGenes(mat_tcga, tiesMethod = "min")
sigs_dt    <- fread(file.path(rev_1116, "lock/signatures.tsv"), sep = "\t", strip.white = TRUE)
for (key in c("tpex", "cxex", "cd8", "tpex_no_cd8", "leukocyte")) {
  up_g   <- strsplit(sigs_dt[score == key, up], " +")[[1]]
  down_g <- strsplit(sigs_dt[score == key, down], " +")[[1]]
  sc_out <- if (length(down_g)) simpleScore(ranks_tcga, up_g, down_g) else simpleScore(ranks_tcga, up_g)
  tcga_full[, (key) := sc_out$TotalScore]
}
tcga_full[, combined := tpex + cxex]
tcga_full[, `:=`(
  sex   = factor(sex, c("Female", "Male")),
  stage = factor(stage, paste("Stage", c("I", "II", "III", "IV"))),
  grade = factor(grade, paste0("G", 1:4))
)]

# Median split (matching V4 frozen threshold) & Quartile split on N=355
med_tpex <- median(tcga_full$tpex)
q_breaks <- quantile(tcga_full$tpex, probs = c(0, 0.25, 0.50, 0.75, 1.0))
tcga_full[, tpex_median_grp := factor(ifelse(tpex >= med_tpex, "High (>= median)", "Low (< median)"),
                                      levels = c("Low (< median)", "High (>= median)"))]
tcga_full[, tpex_quartile := cut(tpex, breaks = q_breaks, include.lowest = TRUE,
                                 labels = c("Q1 (Lowest)", "Q2", "Q3", "Q4 (Highest)"))]

sd_med <- survdiff(Surv(OS.time, OS) ~ tpex_median_grp, data = tcga_full)
p_med_logrank <- pchisq(sd_med$chisq, df = 1, lower.tail = FALSE)

sd_q4 <- survdiff(Surv(OS.time, OS) ~ tpex_quartile, data = tcga_full)
p_q4_logrank <- pchisq(sd_q4$chisq, df = 3, lower.tail = FALSE)

# Cox trend across quartiles (ordinal 1..4)
tcga_full[, tpex_q_ord := as.integer(tpex_quartile)]
fit_q_trend <- coxph(Surv(OS.time, OS) ~ tpex_q_ord, data = tcga_full, ties = "efron")
p_q4_trend  <- summary(fit_q_trend)$coefficients[1, "Pr(>|z|)"]

# Export Quartile KM step curves + CI + risk counts for Fig 5B
sf_q4 <- survfit(Surv(OS.time / 365.25, OS) ~ tpex_quartile, data = tcga_full)
q4_curve_rows <- list()
strata_names <- names(sf_q4$strata)
idx_end <- cumsum(sf_q4$strata)
idx_beg <- c(1L, head(idx_end, -1L) + 1L)
for (i in seq_along(strata_names)) {
  grp_lbl <- sub("^tpex_quartile=", "", strata_names[i])
  rng_i <- idx_beg[i]:idx_end[i]
  q4_curve_rows[[i]] <- rbind(
    data.table(quartile = grp_lbl, time_years = 0, surv = 1.0, lower = 1.0, upper = 1.0, n_risk = sf_q4$n[i], n_event = 0),
    data.table(quartile = grp_lbl, time_years = sf_q4$time[rng_i], surv = sf_q4$surv[rng_i],
               lower = sf_q4$lower[rng_i], upper = sf_q4$upper[rng_i],
               n_risk = sf_q4$n.risk[rng_i], n_event = sf_q4$n.event[rng_i])
  )
}
q4_curves_dt <- rbindlist(q4_curve_rows)
export_tsv(q4_curves_dt, "Fig5B_TCGA_quartile_KM_curves.tsv", also_plot = TRUE)

# Export Quartile risk table at 0, 2, 4, 6, 8 years
q4_risk_rows <- list()
for (ql in levels(tcga_full$tpex_quartile)) {
  sub_q <- tcga_full[tpex_quartile == ql]
  for (yr in c(0, 2, 4, 6, 8)) {
    q4_risk_rows[[length(q4_risk_rows) + 1L]] <- data.table(
      quartile = ql, time_years = yr,
      n_total = nrow(sub_q), deaths_total = sum(sub_q$OS),
      n_at_risk = sum(sub_q$OS.time >= yr * 365.25)
    )
  }
}
export_tsv(rbindlist(q4_risk_rows), "Fig5B_TCGA_quartile_risk_table.tsv", also_plot = TRUE)

# Compute HR per 1 IQR alongside HR per 1 SD for primary & multivariable TCGA models
iqr_rows <- list()
for (sc_nm in c("full_355", "complete_331")) {
  d_sub <- if (sc_nm == "full_355") copy(tcga_full) else copy(tcga_full[eligible_main == TRUE])
  for (sc_var in c("tpex", "cxex", "cd8", "tpex_no_cd8", "combined")) {
    sd_val  <- sd(d_sub[[sc_var]])
    iqr_val <- IQR(d_sub[[sc_var]])
    d_sub[, x_sd  := (get(sc_var) - mean(get(sc_var))) / sd_val]
    d_sub[, x_iqr := (get(sc_var) - median(get(sc_var))) / iqr_val]
    f_u_sd  <- coxph(Surv(OS.time, OS) ~ x_sd,  data = d_sub, ties = "efron")
    f_u_iqr <- coxph(Surv(OS.time, OS) ~ x_iqr, data = d_sub, ties = "efron")
    ci_sd   <- summary(f_u_sd)$conf.int[1, ]
    ci_iqr  <- summary(f_u_iqr)$conf.int[1, ]
    p_u     <- summary(f_u_sd)$coefficients[1, "Pr(>|z|)"]
    iqr_rows[[length(iqr_rows) + 1L]] <- data.table(
      scope = sc_nm, model = "Unadjusted", score = sc_var, n = nrow(d_sub), deaths = sum(d_sub$OS),
      sd_raw = sd_val, iqr_raw = iqr_val,
      hr_per_sd = ci_sd["exp(coef)"], hr_sd_lwr = ci_sd["lower .95"], hr_sd_upr = ci_sd["upper .95"],
      hr_per_iqr = ci_iqr["exp(coef)"], hr_iqr_lwr = ci_iqr["lower .95"], hr_iqr_upr = ci_iqr["upper .95"],
      p_wald = p_u
    )
    if (sc_nm == "complete_331") {
      f_m_sd  <- coxph(Surv(OS.time, OS) ~ age_per_10y + sex + stage + x_sd,  data = d_sub, ties = "efron")
      f_m_iqr <- coxph(Surv(OS.time, OS) ~ age_per_10y + sex + stage + x_iqr, data = d_sub, ties = "efron")
      cm_sd   <- summary(f_m_sd)$conf.int["x_sd", ]
      cm_iqr  <- summary(f_m_iqr)$conf.int["x_iqr", ]
      pm      <- summary(f_m_sd)$coefficients["x_sd", "Pr(>|z|)"]
      iqr_rows[[length(iqr_rows) + 1L]] <- data.table(
        scope = sc_nm, model = "Adjusted_age_sex_stage", score = sc_var, n = nrow(d_sub), deaths = sum(d_sub$OS),
        sd_raw = sd_val, iqr_raw = iqr_val,
        hr_per_sd = cm_sd["exp(coef)"], hr_sd_lwr = cm_sd["lower .95"], hr_sd_upr = cm_sd["upper .95"],
        hr_per_iqr = cm_iqr["exp(coef)"], hr_iqr_lwr = cm_iqr["lower .95"], hr_iqr_upr = cm_iqr["upper .95"],
        p_wald = pm
      )
    }
  }
}
tcga_km_summary <- data.table(
  n_patients = nrow(tcga_full),
  n_deaths   = sum(tcga_full$OS),
  median_cutpoint = med_tpex,
  q25 = unname(q_breaks[2]), q50 = unname(q_breaks[3]), q75 = unname(q_breaks[4]),
  median_split_chisq = unname(sd_med$chisq),
  median_split_logrank_p = p_med_logrank,
  quartile_split_chisq = unname(sd_q4$chisq),
  quartile_split_logrank_p = p_q4_logrank,
  quartile_ordinal_trend_p = p_q4_trend
)
export_tsv(tcga_km_summary, "Fig5_TCGA_KM_logrank_summary.tsv", also_plot = TRUE)
export_tsv(rbindlist(iqr_rows), "TCGA_Cox_HR_per_SD_and_IQR.tsv", also_plot = TRUE)

# ------------------------------------------------------------------------------
# PART 4: Four-Cohort ICI Descriptive Random-Effects Heterogeneity (I^2, tau^2, Q)
# ------------------------------------------------------------------------------
log_msg("Part 4: Computing descriptive random-effects heterogeneity (I^2, tau^2, Q) across 4 ICI cohorts...")
ici_pts <- fread(file.path(rev_1116, "results/ici/plot_data_patient_scores.tsv"))
ici_pri <- ici_pts[variant == "common_norm" & endpoint %in% c("PR_vs_PD", "published_R_vs_NR")]

# Nonparametric Cliff's delta = 2*AUC - 1 with exact finite-sample unbiased variance (Cliff 1993 / Brunner-Munzel)
cliff_est_var <- function(x_r, x_nr) {
  m <- length(x_r); n <- length(x_nr)
  d_mat <- outer(x_r, x_nr, function(a, b) (a > b) - (a < b))
  d_bar <- mean(d_mat)
  d_i   <- rowMeans(d_mat)
  d_j   <- colMeans(d_mat)
  s_i2  <- sum((d_i - d_bar)^2) / (m - 1)
  s_j2  <- sum((d_j - d_bar)^2) / (n - 1)
  s_ij2 <- sum((d_mat - d_bar)^2) / ((m - 1) * (n - 1))
  var_d <- (m * (m - 1) * s_i2 / m + n * (n - 1) * s_j2 / n + s_ij2) / (m * n)
  # Exact Cliff (1993) variance formula:
  var_cliff <- ((n^2 * sum((d_i - d_bar)^2)) + (m^2 * sum((d_j - d_bar)^2)) - sum((d_mat - outer(d_i, d_j, "+") + d_bar)^2)) /
               (m * n * (m - 1) * (n - 1))
  var_cliff <- max(var_cliff, 1e-4)
  list(auc = (d_bar + 1) / 2, cliff = d_bar, se_cliff = sqrt(var_cliff), se_auc = sqrt(var_cliff) / 2)
}

dl_meta <- function(yi, vi) {
  k <- length(yi)
  wi <- 1 / vi
  mu_fe <- sum(wi * yi) / sum(wi)
  Q <- sum(wi * (yi - mu_fe)^2)
  df <- k - 1
  p_Q <- pchisq(Q, df = df, lower.tail = FALSE)
  c_denom <- sum(wi) - sum(wi^2) / sum(wi)
  tau2_dl <- max(0, (Q - df) / c_denom)
  I2 <- max(0, 100 * (Q - df) / Q)
  wi_re <- 1 / (vi + tau2_dl)
  mu_re <- sum(wi_re * yi) / sum(wi_re)
  se_re <- sqrt(1 / sum(wi_re))
  list(k = k, Q = Q, df = df, p_het = p_Q, I2_pct = I2, tau2 = tau2_dl, tau = sqrt(tau2_dl),
       pooled_descriptive = mu_re, pooled_lwr = mu_re - 1.96 * se_re, pooled_upr = mu_re + 1.96 * se_re)
}

het_rows <- list()
coh_se_rows <- list()
for (sc_key in c("tpex", "cxex", "tpex_disjoint", "cxex_disjoint", "cxcl13")) {
  per_c <- list()
  for (coh in c("GSE140901", "GSE202069", "GSE215011", "GSE279750")) {
    sub_c <- ici_pri[cohort == coh]
    xr  <- sub_c[group == "R",  get(sc_key)]
    xnr <- sub_c[group == "NR", get(sc_key)]
    est <- cliff_est_var(xr, xnr)
    per_c[[coh]] <- data.table(cohort = coh, score = sc_key, n_r = length(xr), n_nr = length(xnr),
                               auc = est$auc, se_auc = est$se_auc, cliff = est$cliff, se_cliff = est$se_cliff)
  }
  pc_dt <- rbindlist(per_c)
  coh_se_rows[[sc_key]] <- pc_dt
  m_auc   <- dl_meta(pc_dt$auc,   pc_dt$se_auc^2)
  m_cliff <- dl_meta(pc_dt$cliff, pc_dt$se_cliff^2)
  het_rows[[sc_key]] <- data.table(
    score = sc_key, k_cohorts = m_auc$k, total_patients = sum(pc_dt$n_r + pc_dt$n_nr),
    cochran_Q = m_auc$Q, df = m_auc$df, p_heterogeneity = m_auc$p_het,
    I2_percent = m_auc$I2_pct,
    tau2_auc_scale = m_auc$tau2, tau_auc_scale = m_auc$tau,
    tau2_cliff_scale = m_cliff$tau2,
    descriptive_re_auc = m_auc$pooled_descriptive,
    descriptive_re_auc_lwr = pmax(0, m_auc$pooled_lwr),
    descriptive_re_auc_upr = pmin(1, m_auc$pooled_upr),
    descriptive_re_cliff = m_cliff$pooled_descriptive,
    descriptive_re_cliff_lwr = pmax(-1, m_cliff$pooled_lwr),
    descriptive_re_cliff_upr = pmin(1, m_cliff$pooled_upr),
    inference_role = "Descriptive heterogeneity summary only; cohort-specific estimates are primary"
  )
}
export_tsv(rbindlist(het_rows), "ICI_4cohorts_random_effects_heterogeneity.tsv", also_plot = TRUE)
export_tsv(rbindlist(coh_se_rows), "ICI_4cohorts_cliff_and_auc_se.tsv", also_plot = TRUE)

writeLines(capture.output(sessionInfo()), file.path(out_dir, "AGY_R1_enhancements_sessionInfo.txt"))
log_msg("All 4 R1 enhancement modules completed successfully!")
