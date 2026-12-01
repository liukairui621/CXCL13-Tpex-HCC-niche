suppressPackageStartupMessages({
  library(data.table)
  library(Seurat)
  library(Matrix)
  library(edgeR)
})

stopifnot(file.exists("lock/LOCK_RECEIPT.json"))
project <- normalizePath("../..")
out <- "results/scRNA"
stopifnot(dir.create(out))
export <- function(x, file) fwrite(x, file.path(out, file), sep = "\t", na = "NA")
target <- "Tpex_like"
comparators <- c("Tn_Tcm", "Tcm", "Early_Tex", "Terminal_Tex")
genes_of_interest <- c("CXCL13", "CXCR5", "CD4", "CD8A", "CD8B", "PDCD1", "ICOS", "FOXP3",
                       "TCF7", "SLAMF6", "LEF1", "IL7R", "CCR7", "SELL", "MAL", "NOSIP",
                       "GZMK", "TOX", "LAG3", "HAVCR2", "TIGIT", "ENTPD1", "BTLA", "CD200", "XCL1")
stage <- function(s) cat(format(Sys.time(), tz = "UTC", usetz = TRUE), "-", s, "\n")

if (length(commandArgs(trailingOnly = TRUE))) {
  stop("Run scRNA.R from the root of the revision directory")
}

stage("Opening frozen RNA objects")
whole <- readRDS(file.path(project, "seurat_clustered.rds"))
tnk <- readRDS(file.path(project, "tnk_annotated.rds"))
raw <- LayerData(whole, assay = "RNA", layer = "counts")
raw_tnk <- LayerData(tnk, assay = "RNA", layer = "counts")
meta <- as.data.table(whole[[]], keep.rownames = "cell")
states <- as.data.table(tnk[[]], keep.rownames = "cell")
stopifnot(identical(meta$cell, colnames(raw)), identical(states$cell, colnames(raw_tnk)),
          !anyDuplicated(meta$cell), !anyDuplicated(states$cell), nrow(meta) == 67902,
          uniqueN(meta$patient) == 10, nrow(states) == 25129, sum(states$cellstate == target) == 2728,
          sum(states$cellstate == "Tumor_T5") == 249,
          all(colnames(raw_tnk) %in% colnames(raw)), all(rownames(raw_tnk) %in% rownames(raw)),
          all(genes_of_interest %in% rownames(raw)), all(raw@x > 0), all(raw@x == floor(raw@x)))
stopifnot(nnzero(raw[rownames(raw_tnk), colnames(raw_tnk)] - raw_tnk) == 0)
rm(whole, tnk)
gc()
author <- fread(file.path(project, "data/GSE149614/GSE149614_HCC.metadata.updated.txt.gz"),
                select = c("Cell", "sample", "site", "patient", "celltype", "res.3"))
stopifnot(!anyDuplicated(author$Cell), all(meta$cell %in% author$Cell))
author <- author[match(meta$cell, Cell)]
stopifnot(identical(author$Cell, meta$cell),
          all(author$patient == meta$patient), all(author$site == meta$site),
          all(author$sample == meta$sample), all(author$celltype == meta$celltype))
stopifnot(all(states$sample == meta$sample[match(states$cell, meta$cell)]),
          all(states$celltype == "T/NK"), all(states$patient == meta$patient[match(states$cell, meta$cell)]))
meta[, cellstate := states$cellstate[match(cell, states$cell)]]
meta[, author_cluster := author$res.3]
meta[, library_umi := Matrix::colSums(raw)]
stopifnot(all(meta$library_umi == meta$nCount_RNA))
pos <- as.matrix(raw[genes_of_interest, , drop = FALSE])
cd8_compatible <- pos["CD8A", ] + pos["CD8B", ] > 0 & pos["CD4", ] == 0
helper <- pos["CD4", ] > 0 & !((pos["CD8A", ] + pos["CD8B", ]) > 0) &
  pos["PDCD1", ] > 0 & pos["ICOS", ] > 0 & meta$celltype == "T/NK" & pos["FOXP3", ] == 0
meta[, helper_proxy := fifelse(helper, fifelse(pos["CXCR5", ] > 0, "CXCR5_pos_proxy", "CXCR5_undetected_proxy"),
                              "Other_T_NK")]
meta[celltype != "T/NK", helper_proxy := "Not_T_NK"]
meta[, cd8_compatible := cd8_compatible]
meta[, cxcl13_umi := pos["CXCL13", ]]
meta[, cxcr5_umi := pos["CXCR5", ]]
export(meta[, .(cell, patient, sample, site, celltype, author_cluster, cellstate, cd8_compatible,
                helper_proxy, library_umi, nFeature_RNA, cxcl13_umi, cxcr5_umi)], "source_cell_ledger.tsv.gz")
export(meta[!is.na(cellstate), .N, by = .(cellstate, author_cluster, site)], "author_cluster_overlap.tsv")
site_counts <- function(data, id) {
  out <- data[, .(n_atlas = .N, n_tnk = sum(!is.na(cellstate)), n_tpex = sum(cellstate == target, na.rm = TRUE),
                  n_cd8_compatible = sum(cd8_compatible & !is.na(cellstate)),
                  n_tpex_cd8_compatible = sum(cellstate == target & cd8_compatible, na.rm = TRUE)), by = id]
  out[, `:=`(fraction_atlas = n_tpex/n_atlas, fraction_tnk = n_tpex/n_tnk,
              fraction_tpex_cd8_by_cd8 = n_tpex_cd8_compatible/n_cd8_compatible)]
}
export(site_counts(meta, "site"), "tpex_by_site.tsv")
export(site_counts(meta, c("patient", "site")), "tpex_by_donor_site.tsv")

source_detection <- function(data, id) {
  tab <- data[, .(n_cells = .N, n_donors = uniqueN(patient),
                  n_cxcl13_ge1 = sum(cxcl13_umi >= 1), n_cxcl13_ge2 = sum(cxcl13_umi >= 2),
                  n_cxcr5_ge1 = sum(cxcr5_umi >= 1), n_cxcr5_ge2 = sum(cxcr5_umi >= 2),
                  n_both_ge1 = sum(cxcl13_umi >= 1 & cxcr5_umi >= 1),
                  total_cxcl13_umi = sum(cxcl13_umi)), by = id]
  tab[, `:=`(rate_cxcl13 = n_cxcl13_ge1/n_cells, rate_cxcr5 = n_cxcr5_ge1/n_cells,
              rate_cxcl13_ge2 = n_cxcl13_ge2/n_cells,
              share_positive_in_this_table = n_cxcl13_ge1/sum(n_cxcl13_ge1))]
}
source_tables <- function(data, suffix) {
  export(source_detection(data, "celltype"), paste0("cxcl13_source_compartment_", suffix, ".tsv"))
  export(source_detection(data, c("patient", "site", "celltype")), paste0("cxcl13_source_by_donor_site_", suffix, ".tsv"))
  export(source_detection(data[!is.na(cellstate)], "cellstate"), paste0("cxcl13_source_tnk_states_", suffix, ".tsv"))
  export(source_detection(data[!is.na(cellstate)], c("patient", "site", "cellstate")),
         paste0("cxcl13_source_tnk_states_by_donor_site_", suffix, ".tsv"))
  export(source_detection(data[celltype == "T/NK"], "helper_proxy"),
         paste0("cxcl13_cd4_marker_proxy_", suffix, ".tsv"))
}
source_tables(meta, "frozen_cells")

panels <- fread("lock/signatures.tsv", sep = "\t")[grepl("^sc_", score)]
panel_genes <- lapply(panels$up, function(x) strsplit(x, " +")[[1]])
names(panel_genes) <- panels$score
markers_used_originally <- c("TCF7", "SLAMF6", "CCR7", "IL7R", "SELL", "LEF1",
                             "PDCD1", "TOX", "HAVCR2", "TIGIT", "LAG3", "CTLA4", "GZMB", "PRF1", "NKG7")
holdout_genes <- unlist(panel_genes[grepl("_holdout$", names(panel_genes))], use.names = FALSE)
stopifnot(length(intersect(holdout_genes, markers_used_originally)) == 0,
          all(unlist(panel_genes) %in% rownames(raw)))
panel_raw <- as.matrix(raw[unique(unlist(panel_genes)), , drop = FALSE])
norm_gene <- log1p(sweep(panel_raw, 2, meta$library_umi, "/") * 10000)
prog <- sapply(panel_genes, function(x) colMeans(norm_gene[x, , drop = FALSE]))
prog <- as.data.table(prog)
prog[, cell := meta$cell]

groups <- function(data, comp) {
  subset <- data[cellstate %in% c(target, comp)]
  count <- dcast(subset[, .N, by = .(patient, cellstate)], patient ~ cellstate, value.var = "N", fill = 0)
  for (state in c(target, comp)) if (!state %in% names(count)) count[[state]] <- 0L
  count[, include := get(target) >= 10 & get(comp) >= 10]
  list(data = subset[patient %in% count[include == TRUE]$patient], counts = count)
}

fit_pseudobulk <- function(data, comp, scope) {
  eligible <- groups(data, comp)
  dx <- eligible$data
  donors <- sort(unique(dx$patient))
  count <- eligible$counts[, .(scope = scope, comparator = comp, patient, tpex_cells = get(target),
                                comparator_cells = get(comp), included = include)]
  if (length(donors) < 3) return(list(count = count, test = NULL, summary = data.table(
    scope, comparator = comp, pairs = length(donors), genes = 0L, status = "NA_LT3_DONOR_PAIRS")))
  dx[, `:=`(patient = factor(patient, levels = donors), state = factor(cellstate, levels = c(comp, target)))]
  key <- interaction(dx$patient, dx$state, drop = TRUE, sep = "/", lex.order = TRUE)
  designs <- dx[match(levels(key), key), .(patient, state)]
  design <- model.matrix(~ patient + state, designs)
  stopifnot(qr(design)$rank == ncol(design), nrow(design) == 2 * length(donors))
  columns <- match(dx$cell, colnames(raw_tnk))
  stopifnot(!anyNA(columns))
  agg <- sparseMatrix(i = seq_along(key), j = as.integer(key), x = 1,
                      dims = c(length(key), nlevels(key)), dimnames = list(NULL, levels(key)))
  bulk <- as.matrix(raw_tnk[, columns, drop = FALSE] %*% agg)
  stopifnot(all(colSums(bulk) == as.numeric(tapply(dx$library_umi, key, sum))))
  y <- DGEList(counts = bulk)
  keep <- filterByExpr(y, group = designs$state)
  y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
  y <- estimateDisp(y, design, robust = TRUE)
  fit <- glmQLFit(y, design, robust = TRUE)
  tab <- as.data.table(topTags(glmQLFTest(fit, coef = ncol(design)), n = Inf, sort.by = "none")$table,
                       keep.rownames = "gene")
  tab[, `:=`(comparator = comp, scope = scope, pairs = length(donors))]
  list(count = count, test = tab, summary = data.table(
    scope, comparator = comp, pairs = length(donors), genes = nrow(tab), status = "ESTIMATED"))
}

rank_auc <- function(a, b) {
  r <- rank(c(a, b), ties.method = "average")
  n <- length(a)
  (sum(r[seq_len(n)]) - n * (n + 1) / 2)/(n * length(b))
}

paired_p <- function(x) {
  stopifnot(length(x) <= 10)
  if (length(x) < 3) return(NA_real_)
  all_signs <- expand.grid(rep(list(c(-1, 1)), length(x)))
  mean(abs(as.numeric(as.matrix(all_signs) %*% x)) >= abs(sum(x)) - 1e-12)
}

evaluate_panels <- function(data, comp, scope) {
  dx <- groups(data, comp)$data
  d <- cbind(dx[, .(cell, patient, cellstate)], prog[match(dx$cell, cell), names(panel_genes), with = FALSE])
  each <- rbindlist(lapply(names(panel_genes), function(panel) {
    z <- d[, {
      a <- get(panel)[cellstate == target]
      b <- get(panel)[cellstate == comp]
      .(n_tpex = length(a), n_comparator = length(b), tpex_mean = mean(a), comparison_mean = mean(b),
        difference = mean(a) - mean(b), tpex_higher_auc = rank_auc(a, b))
    }, by = patient]
    z[, `:=`(scope = scope, comparator = comp, panel = panel)]
  }))
  if (nrow(each) == 0L) {
    return(list(each = NULL, summary = data.table(
      scope, comparator = comp, panel = names(panel_genes), paired_donors = 0,
      mean_diff = NA_real_, median_diff = NA_real_, median_auc = NA_real_,
      min_auc = NA_real_, max_auc = NA_real_, p = NA_real_)))
  }
  summary <- each[, .(paired_donors = .N, mean_diff = mean(difference),
                      median_diff = median(difference), median_auc = median(tpex_higher_auc),
                      min_auc = min(tpex_higher_auc), max_auc = max(tpex_higher_auc), p = paired_p(difference)),
                  by = .(scope, comparator, panel)]
  list(each = each, summary = summary)
}

analyze <- function(data, label, panels = TRUE) {
  stage(paste("Donor-paired analyses", label))
  de <- lapply(comparators, function(state) fit_pseudobulk(data, state, label))
  panel <- if (panels) lapply(comparators, function(state) evaluate_panels(data, state, label)) else list()
  list(de, panel)
}
tumor <- meta[site == "Tumor" & !is.na(cellstate)]
main <- analyze(tumor, "tumor_primary")
all_site <- analyze(meta[!is.na(cellstate)], "all_sites", panels = FALSE)
cd8 <- analyze(tumor[cd8_compatible == TRUE], "tumor_cd8_compatible")
analyses <- list(main, all_site, cd8)

stage("Computing sample-wise doublet candidates for sensitivity")
suppressPackageStartupMessages({
  library(scDblFinder)
  library(SingleCellExperiment)
  library(BiocParallel)
})
single <- SingleCellExperiment(assays = list(counts = raw),
                               colData = S4Vectors::DataFrame(sample = meta$sample, row.names = meta$cell))
set.seed(149614)
single <- scDblFinder(single, samples = "sample", clusters = FALSE,
                     BPPARAM = MulticoreParam(3, RNGseed = 149614, stop.on.error = TRUE))
stopifnot(identical(colnames(single), meta$cell), all(!is.na(single$scDblFinder.class)))
meta[, `:=`(doublet_score = single$scDblFinder.score, candidate_class = as.character(single$scDblFinder.class))]
export(meta[, .(cell, patient, sample, site, celltype, cellstate, doublet_score, candidate_class)],
       "doublet_candidates.tsv.gz")
export(meta[, .(n = .N, n_doublet = sum(candidate_class == "doublet"),
                fraction_doublet = mean(candidate_class == "doublet")), by = .(sample, patient, site)], "doublet_by_sample.tsv")
export(meta[!is.na(cellstate), .(n = .N, n_doublet = sum(candidate_class == "doublet"),
                               fraction_doublet = mean(candidate_class == "doublet")), by = cellstate],
       "doublet_by_state.tsv")
single_meta <- meta[candidate_class == "singlet"]
source_tables(single_meta, "candidate_singlets")
analyses[[length(analyses) + 1L]] <- analyze(single_meta[site == "Tumor" & !is.na(cellstate)],
                                           "tumor_candidate_singlets")

all_de <- unlist(lapply(analyses, `[[`, 1), recursive = FALSE)
all_panels <- unlist(lapply(analyses, `[[`, 2), recursive = FALSE)
de <- rbindlist(lapply(all_de, `[[`, "test"))
de[, q_across_all_gene_tests := p.adjust(PValue, method = "BH")]
setcolorder(de, c("scope", "comparator", "pairs", "gene", "logFC", "logCPM", "F", "PValue", "FDR",
                  "q_across_all_gene_tests"))
setorder(de, scope, comparator, PValue)
export(de, "pseudobulk_DE.tsv.gz")
export(de[gene %in% genes_of_interest], "pseudobulk_key_genes.tsv")
export(rbindlist(lapply(all_de, `[[`, "count")), "pseudobulk_donor_eligibility.tsv")
export(rbindlist(lapply(all_de, `[[`, "summary")), "pseudobulk_summary.tsv")
program_summary <- rbindlist(lapply(all_panels, `[[`, "summary"))
export(program_summary, "program_discrimination.tsv")
export(rbindlist(lapply(all_panels, `[[`, "each")), "program_discrimination_by_donor.tsv")
tests <- program_summary[, .(family = ifelse(scope == "tumor_primary" & grepl("_holdout$", panel),
                                            "sc_primary_program", "sc_program_sensitivity"),
                             test = paste(scope, comparator, panel, sep = "/"), p)]
export(tests, "hypotheses.tsv")

qa <- data.table(total = nrow(meta), total_tnk = nrow(states), n_donors = uniqueN(meta$patient),
                 samples = uniqueN(meta$sample), n_tpex = sum(meta$cellstate == target, na.rm = TRUE),
                 labels_matched_depositor = nrow(author), count_match_TNK = nrow(states),
                 empty_droplets_available = FALSE, candidate_analysis_completed = TRUE)
fwrite(qa, "qa/scRNA_source_verification.tsv", sep = "\t")
writeLines(capture.output(sessionInfo()), "qa/scRNA_R_session_info.txt")
stage("Single-cell analysis complete")
