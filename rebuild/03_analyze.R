#!/usr/bin/env Rscript
# Phase C/D: Survival benchmarks + mutation×methylation interaction tests + power.
suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(glmnet)
  library(jsonlite)
  library(randomForestSRC)
})

set.seed(20260813)
proc <- "rebuild/data/processed"
fig <- "rebuild/results/figures"
tab <- "rebuild/results/tables"
dir.create(fig, recursive = TRUE, showWarnings = FALSE)
dir.create(tab, recursive = TRUE, showWarnings = FALSE)

mutclin <- fread(file.path(proc, "tcga_gbm_mutclin_survival.csv"))
multi <- fread(file.path(proc, "tcga_gbm_multiomics_survival.csv"))

# MGMT promoter probes commonly used in GBM literature (if present in meth file we can recompute;
# for now derive a binary high/low global methylation within multiomics set)
multi[, meth_high := as.integer(mean_methylation >= median(mean_methylation, na.rm = TRUE))]
mutclin[, sex_male := as.integer(tolower(sex) %in% c("male", "m"))]

cindex_safe <- function(surv_obj, risk) {
  # higher risk = worse survival; concordance
  as.numeric(survConcordance(surv_obj ~ risk)$concordance)
}

# Uno-style / Harrell C with bootstrap CI
boot_cindex <- function(time, event, risk, B = 200) {
  ok <- is.finite(time) & is.finite(event) & is.finite(risk)
  time <- time[ok]; event <- event[ok]; risk <- risk[ok]
  if (length(time) < 20) return(list(cindex = NA_real_, ci_low = NA_real_, ci_high = NA_real_))
  s <- Surv(time, event)
  c0 <- tryCatch(cindex_safe(s, risk), error = function(e) NA_real_)
  boots <- replicate(B, {
    i <- sample.int(length(time), replace = TRUE)
    if (sum(event[i]) < 5) return(NA_real_)
    tryCatch(cindex_safe(Surv(time[i], event[i]), risk[i]), error = function(e) NA_real_)
  })
  list(cindex = c0, ci_low = quantile(boots, 0.025, na.rm = TRUE), ci_high = quantile(boots, 0.975, na.rm = TRUE))
}

# --- 5-fold CV helpers ---
make_folds <- function(n, k = 5) {
  sample(rep(1:k, length.out = n))
}

fit_predict_cox <- function(train, test, vars) {
  fml <- as.formula(paste("Surv(OS_time, OS_event) ~", paste(vars, collapse = "+")))
  fit <- coxph(fml, data = train, x = TRUE)
  as.numeric(predict(fit, newdata = test, type = "risk"))
}

fit_predict_coxnet <- function(train, test, vars) {
  x_train <- as.matrix(train[, vars, with = FALSE])
  x_test <- as.matrix(test[, vars, with = FALSE])
  y <- Surv(train$OS_time, train$OS_event)
  # impute NA with train median
  for (j in seq_len(ncol(x_train))) {
    med <- median(x_train[, j], na.rm = TRUE)
    if (!is.finite(med)) med <- 0
    x_train[is.na(x_train[, j]), j] <- med
    x_test[is.na(x_test[, j]), j] <- med
  }
  cvfit <- cv.glmnet(x_train, y, family = "cox", alpha = 0.5, nfolds = 5)
  as.numeric(predict(cvfit, newx = x_test, s = "lambda.min", type = "link"))
}

fit_predict_rsf <- function(train, test, vars) {
  fml <- as.formula(paste("Surv(OS_time, OS_event) ~", paste(vars, collapse = "+")))
  fit <- rfsrc(fml, data = as.data.frame(train), ntree = 300, block = 1)
  pred <- predict(fit, newdata = as.data.frame(test))
  as.numeric(pred$predicted)
}

cv_benchmark <- function(dt, feature_sets, label) {
  dt <- copy(dt)
  folds <- make_folds(nrow(dt), 5)
  rows <- list()
  for (fs_name in names(feature_sets)) {
    vars <- feature_sets[[fs_name]]
    vars <- vars[vars %in% names(dt)]
    if (!length(vars)) next
    for (model in c("cox", "coxnet", "rsf")) {
      risk <- rep(NA_real_, nrow(dt))
      for (k in 1:5) {
        train <- dt[folds != k]
        test <- dt[folds == k]
        # fold-wise median impute for numeric features
        for (v in vars) {
          if (is.numeric(train[[v]])) {
            med <- median(train[[v]], na.rm = TRUE)
            if (!is.finite(med)) med <- 0
            train[is.na(get(v)), (v) := med]
            test[is.na(get(v)), (v) := med]
          }
        }
        risk[folds == k] <- tryCatch({
          if (model == "cox") fit_predict_cox(train, test, vars)
          else if (model == "coxnet") fit_predict_coxnet(train, test, vars)
          else fit_predict_rsf(train, test, vars)
        }, error = function(e) rep(NA_real_, nrow(test)))
      }
      bc <- boot_cindex(dt$OS_time, dt$OS_event, risk)
      rows[[length(rows) + 1]] <- data.table(
        cohort = label,
        features = fs_name,
        model = model,
        n = nrow(dt),
        events = sum(dt$OS_event == 1),
        cindex = bc$cindex,
        ci_low = as.numeric(bc$ci_low),
        ci_high = as.numeric(bc$ci_high)
      )
      message(label, " | ", fs_name, " | ", model, " | C=", round(bc$cindex, 3))
    }
  }
  rbindlist(rows)
}

mut_vars <- grep("_mut$", names(mutclin), value = TRUE)
clin_vars <- c("age", "sex_male")
multi[, sex_male := as.integer(tolower(sex) %in% c("male", "m"))]

feature_sets_mutclin <- list(
  clinical = clin_vars,
  mutations = mut_vars,
  clinical_mutations = c(clin_vars, mut_vars)
)

feature_sets_multi <- list(
  clinical = clin_vars,
  mutations = intersect(mut_vars, names(multi)),
  methylation = c("mean_methylation"),
  clinical_mutations = c(clin_vars, intersect(mut_vars, names(multi))),
  multiomics = c(clin_vars, intersect(mut_vars, names(multi)), "mean_methylation")
)

message("=== Benchmarks: mutclin n=", nrow(mutclin), " ===")
bench_mutclin <- cv_benchmark(mutclin, feature_sets_mutclin, "mutclin_n310")
message("=== Benchmarks: multiomics n=", nrow(multi), " ===")
bench_multi <- cv_benchmark(multi, feature_sets_multi, "multiomics_n133")
bench <- rbind(bench_mutclin, bench_multi)
fwrite(bench, file.path(tab, "cv_cindex_benchmarks.csv"))

# --- Interaction tests on multiomics ---
# Model: Surv ~ age + sex + gene_mut * meth_high  (meth_high = median split of global mean)
# Also continuous: gene_mut * scale(mean_methylation)
genes <- c("TP53", "PTEN", "EGFR", "IDH1", "NF1")
inter_rows <- list()
for (g in genes) {
  gv <- paste0(g, "_mut")
  if (!gv %in% names(multi)) next
  d <- multi[!is.na(get(gv)) & !is.na(mean_methylation) & !is.na(age)]
  d[, meth_z := as.numeric(scale(mean_methylation))]
  # binary meth interaction
  f_bin <- as.formula(paste0("Surv(OS_time, OS_event) ~ age + sex_male + ", gv, " * meth_high"))
  fit_bin <- tryCatch(coxph(f_bin, data = d), error = function(e) NULL)
  # continuous meth interaction
  f_cont <- as.formula(paste0("Surv(OS_time, OS_event) ~ age + sex_male + ", gv, " * meth_z"))
  fit_cont <- tryCatch(coxph(f_cont, data = d), error = function(e) NULL)

  extract_inter <- function(fit, term) {
    if (is.null(fit)) return(list(hr = NA, lo = NA, hi = NA, p = NA))
    s <- summary(fit)
    coefs <- s$coefficients
    rn <- rownames(coefs)
    hit <- grep(term, rn, value = TRUE)
    if (!length(hit)) return(list(hr = NA, lo = NA, hi = NA, p = NA))
    hit <- hit[length(hit)]
    list(
      hr = exp(coefs[hit, "coef"]),
      lo = exp(coefs[hit, "coef"] - 1.96 * coefs[hit, "se(coef)"]),
      hi = exp(coefs[hit, "coef"] + 1.96 * coefs[hit, "se(coef)"]),
      p = coefs[hit, "Pr(>|z|)"]
    )
  }
  b <- extract_inter(fit_bin, paste0(gv, ":meth_high"))
  c <- extract_inter(fit_cont, paste0(gv, ":meth_z"))
  inter_rows[[length(inter_rows) + 1]] <- data.table(
    gene = g,
    n = nrow(d),
    events = sum(d$OS_event == 1),
    mut_n = sum(d[[gv]] == 1),
    interaction = "mut_x_meth_high",
    HR = b$hr, CI_low = b$lo, CI_high = b$hi, p = b$p
  )
  inter_rows[[length(inter_rows) + 1]] <- data.table(
    gene = g,
    n = nrow(d),
    events = sum(d$OS_event == 1),
    mut_n = sum(d[[gv]] == 1),
    interaction = "mut_x_meth_z",
    HR = c$hr, CI_low = c$lo, CI_high = c$hi, p = c$p
  )
}
inter <- rbindlist(inter_rows)
inter[, p_adj := p.adjust(p, method = "BH")]
fwrite(inter, file.path(tab, "mutation_methylation_interactions.csv"))

# --- Power analysis for interaction (binary × binary) using Schoenfeld approx via sim ---
# Simulate survival under null and under modest interaction HR to estimate power at n=133, events≈89
power_sim <- function(n = nrow(multi), event_rate = mean(multi$OS_event), mut_prev, inter_hr = 1.5, B = 400) {
  # crude exponential survival sim
  reject <- 0
  for (b in 1:B) {
    mut <- rbinom(n, 1, mut_prev)
    meth <- rbinom(n, 1, 0.5)
    # baseline hazard
    lp <- 0.3 * mut + 0.2 * meth + log(inter_hr) * mut * meth
    time <- rexp(n, rate = exp(lp) * 0.05)
    # censor to approximate event rate
    cens <- rexp(n, rate = 0.02)
    event <- as.integer(time <= cens)
    # thin/adjust event rate roughly
    OS_time <- pmin(time, cens)
    d <- data.frame(OS_time, OS_event = event, mut, meth)
    fit <- tryCatch(coxph(Surv(OS_time, OS_event) ~ mut * meth, data = d), error = function(e) NULL)
    if (is.null(fit)) next
    p <- summary(fit)$coefficients
    rn <- rownames(p)
    hit <- grep("mut:meth", rn)
    if (length(hit) && p[hit[1], "Pr(>|z|)"] < 0.05) reject <- reject + 1
  }
  reject / B
}

power_rows <- list()
for (g in genes) {
  gv <- paste0(g, "_mut")
  if (!gv %in% names(multi)) next
  prev <- mean(multi[[gv]] == 1, na.rm = TRUE)
  if (!is.finite(prev) || prev < 0.02 || prev > 0.98) next
  pwr15 <- power_sim(mut_prev = prev, inter_hr = 1.5)
  pwr20 <- power_sim(mut_prev = prev, inter_hr = 2.0)
  power_rows[[length(power_rows) + 1]] <- data.table(
    gene = g, mut_prev = prev, n = nrow(multi), events = sum(multi$OS_event),
    power_HR1.5 = pwr15, power_HR2.0 = pwr20
  )
  message("Power ", g, " prev=", round(prev, 2), " HR1.5=", round(pwr15, 2), " HR2.0=", round(pwr20, 2))
}
power_dt <- rbindlist(power_rows)
fwrite(power_dt, file.path(tab, "interaction_power.csv"))

# --- Figures ---
# 1) Benchmark C-index forest-like barplot
png(file.path(fig, "Fig_cv_cindex_benchmarks.png"), width = 1800, height = 1200, res = 180)
dtp <- bench[cohort == "multiomics_n133"]
if (!nrow(dtp)) dtp <- bench
op <- par(mar = c(8, 10, 4, 2))
y <- barplot(
  dtp$cindex,
  names.arg = paste(dtp$features, dtp$model, sep = "\n"),
  las = 2, ylim = c(0, 1), col = "#4C78A8",
  main = "5-fold CV C-index (TCGA-GBM multi-omics subset)",
  ylab = "C-index"
)
arrows(y, dtp$ci_low, y, dtp$ci_high, angle = 90, code = 3, length = 0.05)
abline(h = 0.5, lty = 2, col = "grey40")
par(op)
dev.off()

# 2) KM by TP53 on mutclin (real)
if ("TP53_mut" %in% names(mutclin)) {
  png(file.path(fig, "Fig_km_TP53_mutclin.png"), width = 1500, height = 1200, res = 180)
  s <- survfit(Surv(OS_time, OS_event) ~ TP53_mut, data = mutclin)
  plot(s, col = c("#4C78A8", "#F58518"), lwd = 2, xlab = "Days", ylab = "Overall survival",
       main = sprintf("TCGA-GBM KM by TP53 mutation (n=%d, events=%d)", nrow(mutclin), sum(mutclin$OS_event)))
  legend("topright", legend = c("TP53 WT", "TP53 mut"), col = c("#4C78A8", "#F58518"), lwd = 2)
  # numbers at risk approx at selected times
  dev.off()
}

# 3) Interaction p-value summary
png(file.path(fig, "Fig_interaction_pvalues.png"), width = 1500, height = 1000, res = 180)
ii <- inter[interaction == "mut_x_meth_z"]
bp <- barplot(-log10(pmax(ii$p_adj, 1e-300)), names.arg = ii$gene, ylim = c(0, max(3, ceiling(max(-log10(pmax(ii$p_adj, 1e-16)), na.rm = TRUE)))),
              ylab = "-log10(BH-adjusted p)", main = "Mutation × mean-methylation interactions (BH-adjusted)",
              col = "#54A24B")
abline(h = -log10(0.05), lty = 2, col = "red")
dev.off()

# Summary JSON
summary <- list(
  timestamp = as.character(Sys.time()),
  mutclin_n = nrow(mutclin),
  multiomics_n = nrow(multi),
  best_multiomics = bench[cohort == "multiomics_n133"][which.max(cindex)],
  interactions_any_sig_bh0.05 = any(inter$p_adj < 0.05, na.rm = TRUE),
  power_table = power_dt
)
writeLines(toJSON(summary, pretty = TRUE, dataframe = "rows"), file.path(tab, "analysis_summary.json"))
message("Done. Tables in ", tab, " figures in ", fig)
print(bench)
print(inter)
print(power_dt)
