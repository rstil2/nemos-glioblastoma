#!/usr/bin/env Rscript
# Finish power analysis + figures from existing tables/processed data.
suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(jsonlite)
})
set.seed(20260813)
proc <- "rebuild/data/processed"
fig <- "rebuild/results/figures"
tab <- "rebuild/results/tables"
dir.create(fig, recursive = TRUE, showWarnings = FALSE)

multi <- fread(file.path(proc, "tcga_gbm_multiomics_survival.csv"))
mutclin <- fread(file.path(proc, "tcga_gbm_mutclin_survival.csv"))
bench <- fread(file.path(tab, "cv_cindex_benchmarks.csv"))
inter <- fread(file.path(tab, "mutation_methylation_interactions.csv"))
multi[, meth_high := as.integer(mean_methylation >= median(mean_methylation, na.rm = TRUE))]
mutclin[, sex_male := as.integer(tolower(sex) %in% c("male", "m"))]
multi[, sex_male := as.integer(tolower(sex) %in% c("male", "m"))]

power_sim <- function(n, mut_prev, inter_hr = 1.5, B = 500) {
  reject <- 0
  valid <- 0
  for (b in 1:B) {
    mut <- rbinom(n, 1, mut_prev)
    meth <- rbinom(n, 1, 0.5)
    lp <- 0.25 * mut + 0.15 * meth + log(inter_hr) * mut * meth
    time <- rexp(n, rate = pmax(exp(lp) * 0.04, 1e-6))
    cens <- rexp(n, rate = 0.025)
    event <- as.integer(time <= cens)
    OS_time <- pmin(time, cens)
    if (sum(event) < 10 || length(unique(mut)) < 2 || length(unique(meth)) < 2) next
    d <- data.frame(OS_time, OS_event = event, mut, meth)
    fit <- tryCatch(coxph(Surv(OS_time, OS_event) ~ mut * meth, data = d), error = function(e) NULL)
    if (is.null(fit)) next
    coefs <- tryCatch(summary(fit)$coefficients, error = function(e) NULL)
    if (is.null(coefs)) next
    hit <- grep("mut:meth", rownames(coefs))
    if (!length(hit)) next
    p <- coefs[hit[1], "Pr(>|z|)"]
    if (!is.finite(p)) next
    valid <- valid + 1
    if (p < 0.05) reject <- reject + 1
  }
  if (valid < 50) return(NA_real_)
  reject / valid
}

genes <- c("TP53", "PTEN", "EGFR", "NF1")
power_rows <- list()
for (g in genes) {
  gv <- paste0(g, "_mut")
  prev <- mean(multi[[gv]] == 1, na.rm = TRUE)
  pwr15 <- power_sim(nrow(multi), prev, 1.5)
  pwr20 <- power_sim(nrow(multi), prev, 2.0)
  power_rows[[length(power_rows) + 1]] <- data.table(
    gene = g, mut_prev = prev, n = nrow(multi), events = sum(multi$OS_event),
    power_HR1.5 = pwr15, power_HR2.0 = pwr20
  )
  message(g, " power HR1.5=", round(pwr15, 3), " HR2.0=", round(pwr20, 3))
}
power_dt <- rbindlist(power_rows)
fwrite(power_dt, file.path(tab, "interaction_power.csv"))

# Figures
png(file.path(fig, "Fig1_cohort_overlap.png"), width = 1400, height = 1000, res = 160)
flow <- fromJSON(file.path(proc, "cohort_flowchart.json"))
vals <- c(flow$survival_rows, flow$mutation_samples, flow$methylation450_samples, flow$mutclin_n, flow$multiomics_n)
nms <- c("Survival", "Mutations\n(MC3)", "Meth450", "Surv+Mut\n(analysis)", "Surv+Mut+Meth\n(multi-omics)")
barplot(vals, names.arg = nms, col = "#4C78A8", main = "TCGA-GBM cohort overlap (Xena)", ylab = "Samples / patients")
text(x = seq_along(vals), y = vals, labels = vals, pos = 3, xpd = TRUE)
dev.off()

png(file.path(fig, "Fig2_cv_cindex_benchmarks.png"), width = 2000, height = 1300, res = 170)
layout(matrix(1:2, nrow = 1))
for (coh in c("mutclin_n310", "multiomics_n133")) {
  dtp <- bench[cohort == coh]
  op <- par(mar = c(10, 4, 4, 1))
  y <- barplot(dtp$cindex, las = 2, ylim = c(0, 1), col = "#4C78A8",
               names.arg = paste(dtp$features, dtp$model, sep = " / "),
               main = paste("5-fold CV C-index:", coh), ylab = "C-index")
  arrows(y, dtp$ci_low, y, dtp$ci_high, angle = 90, code = 3, length = 0.04)
  abline(h = 0.5, lty = 2, col = "grey50")
  par(op)
}
dev.off()

png(file.path(fig, "Fig3_km_TP53.png"), width = 1500, height = 1200, res = 170)
s <- survfit(Surv(OS_time, OS_event) ~ TP53_mut, data = mutclin)
plot(s, col = c("#4C78A8", "#F58518"), lwd = 2, xlab = "Days from diagnosis (Xena OS.time)",
     ylab = "Overall survival",
     main = sprintf("KM by TP53 mutation (n=%d, events=%d)", nrow(mutclin), sum(mutclin$OS_event)))
legend("topright", c(sprintf("WT (n=%d)", sum(mutclin$TP53_mut == 0)),
                     sprintf("Mut (n=%d)", sum(mutclin$TP53_mut == 1))),
       col = c("#4C78A8", "#F58518"), lwd = 2)
dev.off()

png(file.path(fig, "Fig4_interactions.png"), width = 1600, height = 1100, res = 170)
ii <- inter[interaction == "mut_x_meth_z"]
# exclude unstable IDH1 infinite HR from plot annotation
ii <- ii[gene != "IDH1"]
y <- -log10(pmax(ii$p_adj, 1e-16))
bp <- barplot(y, names.arg = ii$gene, ylim = c(0, max(3, max(y, na.rm = TRUE) + 0.5)),
              ylab = "-log10(BH-adjusted p)",
              main = "Mutation × mean-methylation interaction (continuous meth)",
              col = "#54A24B")
abline(h = -log10(0.05), lty = 2, col = "red")
legend("topright", legend = "BH p=0.05", lty = 2, col = "red", bty = "n")
dev.off()

png(file.path(fig, "Fig5_power.png"), width = 1500, height = 1000, res = 170)
m <- as.matrix(power_dt[, .(power_HR1.5, power_HR2.0)])
rownames(m) <- power_dt$gene
barplot(t(m), beside = TRUE, ylim = c(0, 1), col = c("#4C78A8", "#F58518"),
        main = sprintf("Estimated power for mut×meth interaction (n=%d multi-omics)", nrow(multi)),
        ylab = "Power (alpha=0.05)")
legend("topleft", c("HR=1.5", "HR=2.0"), fill = c("#4C78A8", "#F58518"), bty = "n")
abline(h = 0.8, lty = 2, col = "grey40")
dev.off()

summary <- list(
  timestamp = as.character(Sys.time()),
  mutclin_n = nrow(mutclin),
  multiomics_n = nrow(multi),
  interactions_any_sig_bh0.05 = any(inter$p_adj < 0.05, na.rm = TRUE),
  best_rows = bench[order(-cindex)][1:5],
  power = power_dt
)
writeLines(toJSON(summary, pretty = TRUE, dataframe = "rows"), file.path(tab, "analysis_summary.json"))
message("Figures written to ", fig)
print(power_dt)
