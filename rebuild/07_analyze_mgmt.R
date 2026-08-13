#!/usr/bin/env Rscript
# MGMT-focused benchmarks + interactions on HM450 and HM27 cohorts.
suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(glmnet)
  library(randomForestSRC)
  library(jsonlite)
})
set.seed(20260813)
fig <- "rebuild/results/figures"
tab <- "rebuild/results/tables"
dir.create(fig, showWarnings = FALSE, recursive = TRUE)

cindex_safe <- function(surv_obj, risk) as.numeric(survConcordance(surv_obj ~ risk)$concordance)
boot_cindex <- function(time, event, risk, B = 200) {
  ok <- is.finite(time) & is.finite(event) & is.finite(risk)
  time <- time[ok]; event <- event[ok]; risk <- risk[ok]
  if (length(time) < 20) return(list(cindex = NA_real_, ci_low = NA_real_, ci_high = NA_real_))
  c0 <- tryCatch(cindex_safe(Surv(time, event), risk), error = function(e) NA_real_)
  boots <- replicate(B, {
    i <- sample.int(length(time), replace = TRUE)
    if (sum(event[i]) < 5) return(NA_real_)
    tryCatch(cindex_safe(Surv(time[i], event[i]), risk[i]), error = function(e) NA_real_)
  })
  list(cindex = c0, ci_low = as.numeric(quantile(boots, 0.025, na.rm = TRUE)),
       ci_high = as.numeric(quantile(boots, 0.975, na.rm = TRUE)))
}
make_folds <- function(n, k = 5) sample(rep(1:k, length.out = n))

fit_predict <- function(model, train, test, vars) {
  for (v in vars) {
    if (is.numeric(train[[v]])) {
      med <- median(train[[v]], na.rm = TRUE); if (!is.finite(med)) med <- 0
      train[is.na(get(v)), (v) := med]
      test[is.na(get(v)), (v) := med]
    }
  }
  if (model == "cox") {
    fit <- coxph(as.formula(paste("Surv(OS_time, OS_event) ~", paste(vars, collapse = "+"))), data = train)
    return(as.numeric(predict(fit, newdata = test, type = "risk")))
  }
  if (model == "coxnet") {
    xtr <- as.matrix(train[, vars, with = FALSE]); xte <- as.matrix(test[, vars, with = FALSE])
    cvfit <- cv.glmnet(xtr, Surv(train$OS_time, train$OS_event), family = "cox", alpha = 0.5, nfolds = 5)
    return(as.numeric(predict(cvfit, newx = xte, s = "lambda.min", type = "link")))
  }
  fit <- rfsrc(as.formula(paste("Surv(OS_time, OS_event) ~", paste(vars, collapse = "+"))),
               data = as.data.frame(train), ntree = 300, nodesize = 1)
  as.numeric(predict(fit, newdata = as.data.frame(test))$predicted)
}

cv_bench <- function(dt, feature_sets, label) {
  folds <- make_folds(nrow(dt), 5)
  out <- list()
  for (fs in names(feature_sets)) {
    vars <- intersect(feature_sets[[fs]], names(dt))
    if (!length(vars)) next
    for (model in c("cox", "coxnet", "rsf")) {
      risk <- rep(NA_real_, nrow(dt))
      for (k in 1:5) {
        risk[folds == k] <- tryCatch(
          fit_predict(model, dt[folds != k], dt[folds == k], vars),
          error = function(e) rep(NA_real_, sum(folds == k))
        )
      }
      bc <- boot_cindex(dt$OS_time, dt$OS_event, risk)
      out[[length(out) + 1]] <- data.table(
        cohort = label, features = fs, model = model, n = nrow(dt),
        events = sum(dt$OS_event == 1), cindex = bc$cindex,
        ci_low = bc$ci_low, ci_high = bc$ci_high
      )
      message(label, " | ", fs, " | ", model, " | C=", round(bc$cindex, 3))
    }
  }
  rbindlist(out)
}

prep <- function(dt) {
  dt <- copy(dt)
  dt[, sex_male := as.integer(tolower(sex) %in% c("male", "m"))]
  dt
}

hm450 <- prep(fread("rebuild/data/processed/tcga_gbm_multiomics_hm450_mgmt.csv"))
hm27 <- prep(fread("rebuild/data/processed/tcga_gbm_multiomics_hm27_mgmt.csv"))

mut_vars <- grep("_mut$", names(hm450), value = TRUE)
clin <- c("age", "sex_male")

fs450 <- list(
  clinical = clin,
  MGMT_STP27 = c("MGMT_STP27_prob"),
  clinical_MGMT = c(clin, "MGMT_STP27_prob"),
  clinical_mut_MGMT = c(clin, mut_vars, "MGMT_STP27_prob"),
  clinical_mut_meanMeth_MGMT = c(clin, mut_vars, "mean_methylation", "MGMT_STP27_prob")
)
# hm27 may lack mean_methylation
fs27 <- list(
  clinical = clin,
  MGMT_STP27 = c("MGMT_STP27_prob"),
  clinical_MGMT = c(clin, "MGMT_STP27_prob"),
  clinical_mut_MGMT = c(clin, intersect(mut_vars, names(hm27)), "MGMT_STP27_prob")
)

bench <- rbind(
  cv_bench(hm450, fs450, "hm450_mgmt_n133"),
  cv_bench(hm27, fs27, "hm27_mgmt_n132")
)
fwrite(bench, file.path(tab, "cv_cindex_with_mgmt.csv"))

# Interactions: gene_mut * MGMT_methylated
genes <- c("TP53", "PTEN", "EGFR", "NF1")
inter_rows <- list()
for (coh_name in c("hm450", "hm27")) {
  d0 <- if (coh_name == "hm450") hm450 else hm27
  for (g in genes) {
    gv <- paste0(g, "_mut")
    d <- d0[!is.na(get(gv)) & !is.na(MGMT_methylated) & !is.na(age)]
    fit <- tryCatch(
      coxph(as.formula(paste0("Surv(OS_time, OS_event) ~ age + sex_male + ", gv, " * MGMT_methylated")), data = d),
      error = function(e) NULL
    )
    if (is.null(fit)) next
    coefs <- summary(fit)$coefficients
    hit <- grep(paste0(gv, ":MGMT_methylated"), rownames(coefs))
    if (!length(hit)) next
    i <- hit[1]
    inter_rows[[length(inter_rows) + 1]] <- data.table(
      cohort = coh_name, gene = g, n = nrow(d), events = sum(d$OS_event == 1),
      mut_n = sum(d[[gv]] == 1), mgmt_meth_n = sum(d$MGMT_methylated == 1),
      HR = exp(coefs[i, "coef"]),
      CI_low = exp(coefs[i, "coef"] - 1.96 * coefs[i, "se(coef)"]),
      CI_high = exp(coefs[i, "coef"] + 1.96 * coefs[i, "se(coef)"]),
      p = coefs[i, "Pr(>|z|)"]
    )
  }
}
inter <- rbindlist(inter_rows)
inter[, p_adj := p.adjust(p, method = "BH")]
fwrite(inter, file.path(tab, "mutation_MGMT_interactions.csv"))

# KM by MGMT on hm450
png(file.path(fig, "Fig6_km_MGMT_hm450.png"), width = 1500, height = 1200, res = 170)
s <- survfit(Surv(OS_time, OS_event) ~ MGMT_methylated, data = hm450)
plot(s, col = c("#4C78A8", "#F58518"), lwd = 2, xlab = "Days", ylab = "Overall survival",
     main = sprintf("KM by MGMT-STP27 (HM450 multi-omics n=%d)", nrow(hm450)))
legend("topright",
       c(sprintf("Unmethylated (n=%d)", sum(hm450$MGMT_methylated == 0)),
         sprintf("Methylated (n=%d)", sum(hm450$MGMT_methylated == 1))),
       col = c("#4C78A8", "#F58518"), lwd = 2)
dev.off()

png(file.path(fig, "Fig7_cv_cindex_mgmt.png"), width = 2000, height = 1200, res = 170)
layout(matrix(1:2, 1))
for (coh in unique(bench$cohort)) {
  dtp <- bench[cohort == coh]
  op <- par(mar = c(10, 4, 4, 1))
  y <- barplot(dtp$cindex, las = 2, ylim = c(0, 1), col = "#72B7B2",
               names.arg = paste(dtp$features, dtp$model, sep = "\n"),
               main = paste("CV C-index:", coh), ylab = "C-index")
  arrows(y, dtp$ci_low, y, dtp$ci_high, angle = 90, code = 3, length = 0.04)
  abline(h = 0.5, lty = 2, col = "grey50")
  par(op)
}
dev.off()

png(file.path(fig, "Fig8_mut_MGMT_interactions.png"), width = 1600, height = 1100, res = 170)
ii <- inter[cohort == "hm450"]
y <- -log10(pmax(ii$p_adj, 1e-16))
barplot(y, names.arg = ii$gene, ylim = c(0, max(3, max(y, na.rm = TRUE) + 0.4)),
        ylab = "-log10(BH p)", main = "Mutation × MGMT-STP27 interactions (HM450)",
        col = "#E45756")
abline(h = -log10(0.05), lty = 2, col = "black")
dev.off()

summary <- list(
  timestamp = as.character(Sys.time()),
  mgmt_flow = fromJSON("rebuild/data/processed/mgmt_cohort_flowchart.json"),
  best_hm450 = bench[cohort == "hm450_mgmt_n133"][which.max(cindex)],
  best_hm27 = bench[cohort == "hm27_mgmt_n132"][which.max(cindex)],
  any_mut_mgmt_sig = any(inter$p_adj < 0.05, na.rm = TRUE),
  interactions = inter
)
writeLines(toJSON(summary, pretty = TRUE, dataframe = "rows"),
           file.path(tab, "mgmt_analysis_summary.json"))
message("Done")
print(bench[order(-cindex)][1:10])
print(inter)
