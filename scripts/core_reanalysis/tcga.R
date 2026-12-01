suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(singscore)
  library(splines)
})

stopifnot(file.exists("lock/LOCK_RECEIPT.json"))
project <- normalizePath("../..")
out <- "results/tcga"
stopifnot(dir.create(out))
export <- function(x, file) fwrite(x, file.path(out, file), sep = "\t", na = "NA")

cohort <- fread("lock/TCGA_patient_map.tsv", na.strings = "NA")
expr <- fread(file.path(project, "data/TCGA_LIHC/TCGA_LIHC_expression.gz"), check.names = FALSE)
mat <- as.matrix(expr[, cohort$sample, with = FALSE])
rownames(mat) <- expr[[1]]
stopifnot(!anyDuplicated(rownames(mat)), !anyDuplicated(cohort$patient_id), all(is.finite(mat)))
ranks <- rankGenes(mat, tiesMethod = "min")
signatures <- fread("lock/signatures.tsv", sep = "\t", strip.white = TRUE)
score_list <- c("tpex", "cxex", "cd8", "tpex_no_cd8", "leukocyte")
cover <- list()
for (key in score_list) {
  up <- strsplit(signatures[score == key, up], " +")[[1]]
  down <- strsplit(signatures[score == key, down], " +")[[1]]
  stopifnot(all(c(up, down) %in% rownames(mat)))
  score <- if (length(down)) simpleScore(ranks, up, down) else simpleScore(ranks, up)
  stopifnot(identical(rownames(score), cohort$sample))
  cohort[, (key) := score$TotalScore]
  cover[[key]] <- data.table(score = key, gene = c(up, down), direction = rep(c("up", "down"), c(length(up), length(down))),
                             measured = TRUE, n_positive = rowSums(mat[c(up, down), , drop = FALSE] > 0),
                             background_n = nrow(mat))
}
export(rbindlist(cover), "gene_coverage.tsv")
parity <- data.table(score = c("tpex", "cxex", "combined"),
                    max_abs_diff = c(max(abs(cohort$tpex - cohort$tpex_score)),
                                     max(abs(cohort$cxex - cohort$cxcl13_score)),
                                     max(abs(cohort$tpex + cohort$cxex - cohort$combined_additive_score))))
stopifnot(all(parity$max_abs_diff < 1e-10))
fwrite(parity, "qa/tcga_v4_score_parity.tsv", sep = "\t")
cohort[, `:=`(sex = factor(sex, c("Female", "Male")),
              stage = factor(stage, paste("Stage", c("I", "II", "III", "IV"))),
              grade = factor(grade, paste0("G", 1:4)))]
cohort[, combined := tpex + cxex]
score_list <- c(score_list, "combined")

clinical <- "age_per_10y + sex + stage"
scopes <- list(full = cohort, complete_main = cohort[eligible_main == TRUE],
               complete_grade = cohort[eligible_grade == TRUE])
counts <- rbindlist(lapply(names(scopes), function(scope) {
  d <- scopes[[scope]]
  data.table(scope, n = nrow(d), deaths = sum(d$OS), censored = sum(d$OS == 0))
}))
stopifnot(all(counts$n == c(355, 331, 329)), all(counts$deaths == c(129, 115, 113)))
export(counts, "scope_counts.tsv")

for (key in names(scopes)) {
  d <- copy(scopes[[key]])
  for (score in score_list) {
    d[, (paste0(score, "_z")) := as.numeric(scale(get(score)))]
  }
  scopes[[key]] <- d
}
export(scopes$complete_main[, c("sample", "patient_id", "OS", "OS.time", "age_per_10y", "sex", "stage",
                                 score_list, paste0(score_list, "_z")), with = FALSE],
       "complete_main_scores_and_outcome.tsv")
export(rbindlist(lapply(names(scopes), function(scope) {
  d <- scopes[[scope]]
  rbindlist(lapply(score_list, function(score) {
    v <- d[[score]]
    qs <- quantile(v, c(0, .25, .50, .75, 1))
    data.table(scope, score, n = length(v), mean = mean(v), sd = sd(v),
               min = qs[1], q1 = qs[2], median = qs[3], q3 = qs[4], max = qs[5])
  }))
})), "score_distributions.tsv")
export(rbindlist(lapply(names(scopes), function(scope) {
  mat <- cor(as.matrix(scopes[[scope]][, ..score_list]), method = "spearman")
  cbind(data.table(scope, score = rownames(mat)), as.data.table(mat))
})), "score_spearman.tsv")

fit_model <- function(rhs, data) {
  model <- coxph(as.formula(paste("Surv(OS.time, OS) ~", rhs)), data = data,
                 x = TRUE, y = TRUE, model = TRUE, ties = "efron", na.action = na.fail)
  stopifnot(model$n == nrow(data), model$nevent == sum(data$OS), all(is.finite(coef(model))))
  model
}

fit_set <- function(data, clinical) {
  list(clinical = fit_model(clinical, data),
       clinical_CD8 = fit_model(paste(clinical, "+ cd8_z"), data),
       clinical_Tpex = fit_model(paste(clinical, "+ tpex_z"), data),
       clinical_CD8_TpexNoCD8 = fit_model(paste(clinical, "+ cd8_z + tpex_no_cd8_z"), data),
       clinical_immune = fit_model(paste(clinical, "+ leukocyte_z"), data),
       clinical_immune_TpexNoCD8 = fit_model(paste(clinical, "+ leukocyte_z + tpex_no_cd8_z"), data),
       clinical_Tpex_spline = fit_model(paste(clinical, "+ ns(tpex_z, df=3)"), data))
}

fits <- list(complete_main = fit_set(scopes$complete_main, clinical),
             complete_grade = fit_set(scopes$complete_grade, paste(clinical, "+ grade")),
             stratified_stage = fit_set(scopes$complete_main, "age_per_10y + sex + strata(stage)"))
for (key in c("full", "complete_main")) {
  univ <- lapply(score_list, function(score) fit_model(paste0(score, "_z"), scopes[[key]]))
  names(univ) <- paste0("unadjusted_", score_list)
  fits[[key]] <- c(fits[[key]], univ)
}
saveRDS(fits, file.path(out, "cox_models.rds"))

collect_fit <- function(fit, scope, model) {
  summ <- summary(fit)
  summ_coef <- summ$coefficients
  ci <- summ$conf.int
  data.table(scope, model, term = rownames(summ_coef), n = fit$n, deaths = fit$nevent,
             beta = summ_coef[, "coef"], se = summ_coef[, "se(coef)"], hr = ci[, "exp(coef)"],
             lwr = ci[, "lower .95"], upr = ci[, "upper .95"], p = summ_coef[, "Pr(>|z|)"])
}

harrell <- function(fit) {
  cstat <- concordance(fit, influence = 1)
  stopifnot(length(cstat$dfbeta) == fit$n)
  cstat
}

compare <- function(fits, group, reduced, full, label) {
  f0 <- fits[[reduced]]
  f1 <- fits[[full]]
  stopifnot(identical(rownames(f0$model), rownames(f1$model)), identical(unname(f0$y), unname(f1$y)))
  change <- 2 * (as.numeric(logLik(f1)) - as.numeric(logLik(f0)))
  df <- length(coef(f1)) - length(coef(f0))
  stopifnot(change >= -1e-9, df > 0)
  c0 <- harrell(f0)
  c1 <- harrell(f1)
  delta_c <- unname(c1$concordance - c0$concordance)
  se <- sqrt(sum((c1$dfbeta - c0$dfbeta)^2))
  stopifnot(abs(sum(c0$dfbeta^2) - c0$var) < 1e-10, abs(sum(c1$dfbeta^2) - c1$var) < 1e-10)
  data.table(scope = group, comparison = label, reduced, full, n = f1$n, deaths = f1$nevent,
             chisq = change, df, p = pchisq(change, df, lower.tail = FALSE),
             reduced_c = unname(c0$concordance), full_c = unname(c1$concordance), delta_c,
             delta_c_lwr = delta_c - qnorm(.975) * se, delta_c_upr = delta_c + qnorm(.975) * se,
             c_note = ifelse(group == "stratified_stage", "only comparable within stage", "apparent"))
}

comparisons <- list(
  add_CD8 = c("clinical", "clinical_CD8"),
  add_Tpex = c("clinical", "clinical_Tpex"),
  add_TpexNoCD8_over_CD8 = c("clinical_CD8", "clinical_CD8_TpexNoCD8"),
  add_leukocyte = c("clinical", "clinical_immune"),
  add_TpexNoCD8_over_leukocyte = c("clinical_immune", "clinical_immune_TpexNoCD8"),
  nonlinearity = c("clinical_Tpex", "clinical_Tpex_spline"))
lrt <- rbindlist(lapply(c("complete_main", "complete_grade", "stratified_stage"), function(scope) {
  rbindlist(lapply(names(comparisons), function(label) {
    terms <- comparisons[[label]]
    compare(fits[[scope]], scope, terms[1], terms[2], label)
  }))
}))
export(lrt, "nested_likelihood_and_concordance.tsv")

terms <- list()
ph <- list()
c_rows <- list()
for (scope in names(fits)) for (key in names(fits[[scope]])) {
  fit <- fits[[scope]][[key]]
  id <- paste(scope, key, sep = "/")
  terms[[id]] <- collect_fit(fit, scope, key)
  z <- cox.zph(fit, transform = "km", terms = TRUE, singledf = FALSE)$table
  ph[[id]] <- cbind(data.table(scope, model = key, term = rownames(z)), as.data.table(z))
  concord <- harrell(fit)
  c_rows[[id]] <- data.table(scope, model = key, n = fit$n, deaths = fit$nevent,
                            c = unname(concord$concordance), ci_low = unname(concord$concordance - 1.96 * sqrt(concord$var)),
                            ci_high = unname(concord$concordance + 1.96 * sqrt(concord$var)))
}
terms <- rbindlist(terms)
export(terms, "cox_terms.tsv")
export(rbindlist(ph), "schoenfeld_ph.tsv")
export(rbindlist(c_rows), "apparent_harrell_c.tsv")

# Curve points only. Contrast each predicted log hazard against the score at the sample mean.
fit <- fits$complete_main$clinical_Tpex_spline
d <- scopes$complete_main
newd <- d[rep(1, 100)]
newd$tpex_z <- seq(quantile(d$tpex_z, .025), quantile(d$tpex_z, .975), length.out = 100)
reference <- copy(newd[1])
reference$tpex_z <- 0
contrast <- model.matrix(fit, newd) - matrix(model.matrix(fit, reference)[1, ], nrow = 100,
                                            ncol = length(coef(fit)), byrow = TRUE)
stopifnot(identical(colnames(contrast), NULL) || identical(colnames(contrast), names(coef(fit))))
lp <- as.numeric(contrast %*% coef(fit))
se <- sqrt(rowSums((contrast %*% vcov(fit)) * contrast))
export(data.table(tpex_z = newd$tpex_z, hr = exp(lp), lwr = exp(lp - 1.96 * se),
                  upr = exp(lp + 1.96 * se)), "plot_data_tpex_spline.tsv")

v4 <- file.path(project, "new/tcga_patient_level_20260906_v4/tables")
risk <- fread(file.path(v4, "KM_risk_tables.csv"))[cohort == "main_classic_HCC"]
ct <- fread(file.path(v4, "KM_group_counts_events.csv"))[cohort == "main_classic_HCC"]
for (i in seq_len(nrow(risk))) {
  z <- risk[i]
  keep <- cohort[[z$variable]] == z$group
  n_at_time <- sum(keep & cohort$OS.time >= z$time_days)
  risk[i, check_risk := n_at_time]
}
for (i in seq_len(nrow(ct))) {
  z <- ct[i]
  keep <- cohort[[z$variable]] == z$group
  n_at_start <- sum(keep)
  group_deaths <- sum(cohort$OS[keep])
  ct[i, `:=`(check_n = n_at_start, check_deaths = group_deaths)]
}
stopifnot(all(risk$n_at_risk == risk$check_risk), all(ct$n == ct$check_n), all(ct$events == ct$check_deaths))
export(risk, "v4_km_rechecked_risk.tsv")
export(ct, "v4_km_rechecked_counts.tsv")

core_lrt <- c("add_CD8", "add_Tpex", "add_TpexNoCD8_over_CD8")
lrt_tests <- lrt[, .(family = ifelse(scope == "complete_main" & comparison %in% core_lrt,
                                    "tcga_increment_primary", "tcga_increment_sensitivity"),
                    test = paste(scope, comparison, sep = "/"), p)]
wald <- terms[term %in% paste0(score_list, "_z"),
              .(family = "tcga_wald", test = paste(scope, model, term, sep = "/"), p)]
export(rbind(lrt_tests, wald), "hypotheses.tsv")
writeLines(capture.output(sessionInfo()), "qa/tcga_R_session_info.txt")
