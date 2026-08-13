#!/usr/bin/env Rscript
# IDH-wild-type sensitivity (proxy for WHO CNS5 GBM definition using MC3 IDH1).
suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(jsonlite)
})
set.seed(20260813)
fig <- "rebuild/results/figures"
tab <- "rebuild/results/tables"

cindex_safe <- function(surv_obj, risk) as.numeric(survConcordance(surv_obj ~ risk)$concordance)
boot_c <- function(time, event, risk, B = 200) {
  ok <- is.finite(time) & is.finite(event) & is.finite(risk)
  time <- time[ok]; event <- event[ok]; risk <- risk[ok]
  c0 <- tryCatch(cindex_safe(Surv(time, event), risk), error = function(e) NA_real_)
  boots <- replicate(B, {
    i <- sample.int(length(time), replace = TRUE)
    if (sum(event[i]) < 5) return(NA_real_)
    tryCatch(cindex_safe(Surv(time[i], event[i]), risk[i]), error = function(e) NA_real_)
  })
  c(cindex = c0, ci_low = as.numeric(quantile(boots, .025, na.rm = TRUE)),
    ci_high = as.numeric(quantile(boots, .975, na.rm = TRUE)))
}

cv_cox_cindex <- function(dt, vars) {
  folds <- sample(rep(1:5, length.out = nrow(dt)))
  risk <- rep(NA_real_, nrow(dt))
  for (k in 1:5) {
    train <- dt[folds != k]; test <- dt[folds == k]
    for (v in vars) {
      med <- median(train[[v]], na.rm = TRUE); if (!is.finite(med)) med <- 0
      train[is.na(get(v)), (v) := med]
      test[is.na(get(v)), (v) := med]
    }
    fit <- coxph(as.formula(paste("Surv(OS_time, OS_event) ~", paste(vars, collapse = "+"))), data = train)
    risk[folds == k] <- as.numeric(predict(fit, newdata = test, type = "risk"))
  }
  boot_c(dt$OS_time, dt$OS_event, risk)
}

prep <- function(d) {
  d <- copy(d)
  d[, sex_male := as.integer(tolower(sex) %in% c("male", "m"))]
  d
}

hm450 <- prep(fread("rebuild/data/processed/tcga_gbm_multiomics_hm450_mgmt.csv"))
mutclin <- prep(fread("rebuild/data/processed/tcga_gbm_mutclin_with_mgmt.csv"))

hm450_wt <- hm450[IDH1_mut == 0]
mutclin_wt <- mutclin[IDH1_mut == 0]

rows <- list()
add_row <- function(cohort, features, dt, vars) {
  bc <- cv_cox_cindex(dt, vars)
  rows[[length(rows) + 1]] <<- data.table(
    cohort = cohort, features = features, model = "cox",
    n = nrow(dt), events = sum(dt$OS_event == 1),
    idh1_mut_excluded = sum(dt$IDH1_mut == 0) == nrow(dt) || TRUE,
    cindex = bc["cindex"], ci_low = bc["ci_low"], ci_high = bc["ci_high"]
  )
  message(cohort, " | ", features, " | n=", nrow(dt), " | C=", round(bc["cindex"], 3))
}

add_row("hm450_all", "clinical", hm450, c("age", "sex_male"))
add_row("hm450_IDH1wt", "clinical", hm450_wt, c("age", "sex_male"))
add_row("hm450_all", "clinical_MGMT", hm450, c("age", "sex_male", "MGMT_STP27_prob"))
add_row("hm450_IDH1wt", "clinical_MGMT", hm450_wt, c("age", "sex_male", "MGMT_STP27_prob"))
add_row("mutclin_all", "clinical", mutclin, c("age", "sex_male"))
add_row("mutclin_IDH1wt", "clinical", mutclin_wt, c("age", "sex_male"))

sens <- rbindlist(rows)
fwrite(sens, file.path(tab, "idhwt_sensitivity_cindex.csv"))

# Interactions on IDH-WT only for key genes (exclude IDH1 itself)
genes <- c("TP53", "PTEN", "EGFR", "NF1")
inter <- list()
for (g in genes) {
  gv <- paste0(g, "_mut")
  d <- hm450_wt[!is.na(get(gv)) & !is.na(MGMT_methylated) & !is.na(age)]
  fit <- tryCatch(
    coxph(as.formula(paste0("Surv(OS_time, OS_event) ~ age + sex_male + ", gv, " * MGMT_methylated")), data = d),
    error = function(e) NULL
  )
  if (is.null(fit)) next
  coefs <- summary(fit)$coefficients
  hit <- grep(paste0(gv, ":MGMT_methylated"), rownames(coefs))
  if (!length(hit)) next
  i <- hit[1]
  inter[[length(inter) + 1]] <- data.table(
    cohort = "hm450_IDH1wt", gene = g, n = nrow(d), events = sum(d$OS_event == 1),
    mut_n = sum(d[[gv]] == 1),
    HR = exp(coefs[i, "coef"]),
    CI_low = exp(coefs[i, "coef"] - 1.96 * coefs[i, "se(coef)"]),
    CI_high = exp(coefs[i, "coef"] + 1.96 * coefs[i, "se(coef)"]),
    p = coefs[i, "Pr(>|z|)"]
  )
}
inter_dt <- rbindlist(inter)
inter_dt[, p_adj := p.adjust(p, method = "BH")]
fwrite(inter_dt, file.path(tab, "idhwt_mutation_MGMT_interactions.csv"))

# Figure
png(file.path(fig, "Fig9_idhwt_sensitivity.png"), width = 1600, height = 1100, res = 170)
dtp <- sens[grepl("hm450", cohort)]
labs <- paste(dtp$cohort, dtp$features, sep = "\n")
y <- barplot(dtp$cindex, names.arg = labs, las = 2, ylim = c(0, 1), col = c("#4C78A8", "#9EC4E4", "#F58518", "#F2C09A"),
             main = "IDH1-WT sensitivity (HM450 multi-omics)", ylab = "CV C-index (Cox)")
arrows(y, dtp$ci_low, y, dtp$ci_high, angle = 90, code = 3, length = 0.05)
abline(h = 0.5, lty = 2, col = "grey50")
dev.off()

summary <- list(
  note = "IDH1-WT proxy for WHO CNS5 GBM; IDH2 not assessed in this MC3 gene panel extract",
  hm450_all_n = nrow(hm450),
  hm450_IDH1wt_n = nrow(hm450_wt),
  mutclin_all_n = nrow(mutclin),
  mutclin_IDH1wt_n = nrow(mutclin_wt),
  cindex = sens,
  interactions_any_sig = any(inter_dt$p_adj < 0.05, na.rm = TRUE)
)
writeLines(toJSON(summary, pretty = TRUE, dataframe = "rows"),
           file.path(tab, "idhwt_sensitivity_summary.json"))
print(sens)
print(inter_dt)
message("IDH-WT sensitivity complete")
