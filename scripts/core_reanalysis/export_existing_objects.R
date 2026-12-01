suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
})

project_root <- Sys.getenv("HCC_PROJECT_ROOT")
stopifnot(nzchar(project_root), dir.exists(project_root))
project <- normalizePath(project_root)
destination <- Sys.getenv("HCC_REVISION_EXPORT")
stopifnot(nzchar(destination), dir.exists(destination))
v4 <- file.path(project, "new/tcga_patient_level_20260906_v4")

tnk <- readRDS(file.path(project, "tnk_annotated.rds"))
meta <- as.data.table(tnk[[]], keep.rownames = "cell")
coordinates <- Embeddings(tnk, reduction = "umap")
stopifnot(nrow(meta) == 25129L, identical(meta$cell, rownames(coordinates)),
          sum(meta$cellstate == "Tpex_like") == 2728L)
positions <- cbind(meta[, .(cell, patient, sample, site, cellstate)],
                   as.data.table(coordinates))
fwrite(positions, file.path(destination, "Fig1_existing_TNK_UMAP.tsv.gz"), sep = "\t")

markers <- c("CD3D", "CD3E", "TRAC", "CD4", "CD8A", "CD8B", "TCF7", "SLAMF6",
             "IL7R", "CCR7", "SELL", "LEF1", "PDCD1", "TOX", "LAG3", "HAVCR2",
             "TIGIT", "GZMB", "PRF1", "CXCL13", "CXCR5", "FOXP3", "MKI67",
             "ICOS", "BTLA", "CD200", "XCL1", "ENTPD1", "GZMK", "NCAM1")
counts <- LayerData(tnk, assay = "RNA", layer = "counts")
normalized <- LayerData(tnk, assay = "RNA", layer = "data")
stopifnot(all(markers %in% rownames(counts)), identical(colnames(counts), meta$cell),
          identical(colnames(normalized), meta$cell))
marker_rows <- rbindlist(lapply(markers, function(gene) {
  d <- copy(meta[, .(patient, site, cellstate)])
  d[, count := as.numeric(counts[gene, ])]
  d[, normalized_expression := as.numeric(normalized[gene, ])]
  d[, .(gene = gene, cells = .N, n_detected = sum(count >= 1),
         n_at_least_2_UMI = sum(count >= 2),
         mean_normalized_expression = mean(normalized_expression)),
    by = .(patient, site, cellstate)]
}))
fwrite(marker_rows, file.path(destination, "Fig1_existing_markers_by_donor_site.tsv.gz"), sep = "\t")
rm(tnk, counts, normalized)
gc()

cohort <- fread(file.path(v4, "cohort/main_classic_HCC_patient_cohort.csv"))
stopifnot(nrow(cohort) == 355L, uniqueN(cohort$patient_id) == 355L, sum(cohort$OS) == 129L)
curves <- list()
for (variable in c("tpex_group", "cxcl13_group", "combined_three_group")) {
  model_file <- file.path(v4, "models", paste0("main_classic_HCC__KM__", variable, ".rds"))
  fit <- readRDS(model_file)
  stopifnot(inherits(fit, "survfit"), sum(fit$n) == 355L)
  series <- summary(fit, censored = TRUE)
  tab <- data.table(variable = variable, group = as.character(series$strata),
                    time_days = series$time, n_at_risk = series$n.risk,
                    n_events = series$n.event, n_censored = series$n.censor,
                    survival = series$surv, lower_95 = series$lower, upper_95 = series$upper)
  initial_counts <- table(cohort[[variable]])
  origin <- unique(tab[, .(variable, group)])
  origin[, `:=`(time_days = 0, n_at_risk = as.integer(initial_counts[sub(".*=", "", group)]),
                 n_events = 0, n_censored = 0, survival = 1, lower_95 = 1, upper_95 = 1)]
  curves[[variable]] <- rbind(origin, tab)
}
fwrite(rbindlist(curves), file.path(destination, "Fig5_existing_V4_KM_curves_with_CI.tsv"), sep = "\t")
file.copy(file.path(v4, "cohort/frozen_score_thresholds.csv"),
          file.path(destination, "Fig5_existing_score_thresholds.csv"), overwrite = FALSE)
writeLines(capture.output(sessionInfo()), file.path(destination, "OBJECT_EXPORT_R_SESSION.txt"))
cat("Exported archived UMAP, marker summaries and V4 survival curves. No model was refitted.\n")
