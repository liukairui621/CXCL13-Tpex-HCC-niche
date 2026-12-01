suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(readxl)
  library(Seurat)
  library(Matrix)
})
project <- normalizePath("../..")

book <- read_excel("inputs/Li2023_publisher_S1.xlsx", sheet = "Table S1", skip = 1, na = "NA")
labels <- fread("lock/ICI_sample_map.tsv")[cohort == "GSE202069"]
treated <- book[book$PD1.therapy == "Yes", ]
stopifnot(nrow(treated) == 17L, !anyDuplicated(treated$Label),
          setequal(treated$Label, labels$sample_id),
          identical(treated$RECIST.Response[match(labels$sample_id, treated$Label)], labels$response_label))
source_surv <- fread(file.path(project, "data/TCGA_LIHC/TCGA_LIHC_survival.txt"), na.strings = c("", "NA"))
expr_columns <- names(fread(file.path(project, "data/TCGA_LIHC/TCGA_LIHC_expression.gz"), nrows = 0))[-1]
stopifnot(length(expr_columns) == 423, !anyDuplicated(expr_columns), !anyDuplicated(source_surv$sample))
legacy <- source_surv[sample %in% expr_columns & !is.na(OS) & !is.na(OS.time)]
legacy[, type := substr(sample, 14, 15)]
legacy_counts <- legacy[, .(records = .N, patients = uniqueN(`_PATIENT`)), by = type][order(type)]
stopifnot(nrow(legacy) == 422L, uniqueN(legacy$`_PATIENT`) == 370L,
          identical(legacy_counts$type, c("01", "02", "11")),
          identical(legacy_counts$records, c(370L, 2L, 50L)))
fwrite(legacy_counts, "qa/legacy_TCGA_source_counts.tsv", sep = "\t")
dups <- legacy[, .(records = .N, sample_types = paste(sort(type), collapse = "/"),
                  samples = paste(sort(sample), collapse = " ")), by = .(patient_id = `_PATIENT`)][records > 1]
stopifnot(nrow(dups) == 52L, identical(sort(table(dups$sample_types)), sort(table(rep(c("01/02", "01/11"), c(2, 50))))))
fwrite(dups[order(patient_id)], "qa/legacy_TCGA_duplicate_patients.tsv", sep = "\t")

models <- readRDS("results/tcga/cox_models.rds")$complete_main
registered <- fread("results/tcga/nested_likelihood_and_concordance.tsv")[scope == "complete_main"]
raw_map <- fread("results/tcga/complete_main_scores_and_outcome.tsv")
clinical <- source_surv[match(raw_map$sample, sample)]
stopifnot(identical(clinical$`_PATIENT`, raw_map$patient_id), all(clinical$OS == raw_map$OS),
          all(clinical$OS.time == raw_map$OS.time))

direct_c <- function(t, e, lp) {
  total <- 0L
  concordant <- 0
  for (i in which(e == 1)) {
    comparable <- t > t[i] | (t == t[i] & e == 0)
    diff <- lp[i] - lp[comparable]
    concordant <- concordant + sum(diff > 1e-12) + 0.5 * sum(abs(diff) <= 1e-12)
    total <- total + length(diff)
  }
  concordant / total
}

rows <- lapply(seq_len(nrow(registered)), function(i) {
  z <- registered[i]
  f0 <- models[[z$reduced]]
  f1 <- models[[z$full]]
  # Reconstruct Harrell C by direct patient-pair counting and use the survival API for nested LRT.
  c0 <- direct_c(raw_map$OS.time, raw_map$OS, predict(f0))
  c1 <- direct_c(raw_map$OS.time, raw_map$OS, predict(f1))
  model_comparison <- anova(f0, f1, test = "Chisq")
  p <- model_comparison[2, "Pr(>|Chi|)"]
  err <- max(abs(p - z$p), abs(c0 - z$reduced_c), abs(c1 - z$full_c))
  stopifnot(err < 1e-10)
  data.table(comparison = z$comparison, p_anova = p, c_baseline = c0, c_extension = c1, max_error = err)
})
fwrite(rbindlist(rows), "qa/TCGA_nested_independent_verification.tsv", sep = "\t")

# Lineage-transcript check uses the original atlas matrix and fixed prior annotation.
r <- readRDS(file.path(project, "tnk_annotated.rds"))
meta <- as.data.table(r[[]], keep.rownames = "cell")
rna <- LayerData(r, assay = "RNA", layer = "counts")
stopifnot(identical(meta$cell, colnames(rna)))
fwrite(data.table(gene = rownames(rna)), "qa/GSE149614_structural_gene_universe.tsv.gz", sep = "\t")
cd4 <- as.vector(rna["CD4", ] > 0)
cd8 <- as.vector(rna["CD8A", ] + rna["CD8B", ] > 0)
cd3 <- as.vector(Matrix::colSums(rna[c("CD3D", "CD3E", "TRAC"), , drop = FALSE]) > 0)
meta[, `:=`(cd4 = cd4, cd8 = cd8, cd3 = cd3)]
summarize <- function(m, group) {
  m[, .(n = .N, n_donors = uniqueN(patient), n_cd4_only = sum(cd4 & !cd8),
         n_cd8_only = sum(cd8 & !cd4), n_both = sum(cd4 & cd8), n_neither = sum(!cd4 & !cd8),
         n_any_T_marker = sum(cd3)), by = group]
}
fwrite(summarize(meta, c("cellstate", "site")), "qa/lineage_transcripts_by_state_site.tsv", sep = "\t")
fwrite(summarize(meta, "cellstate"), "qa/lineage_transcripts_by_state.tsv", sep = "\t")
