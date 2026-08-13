#!/usr/bin/env Rscript
# Phase B: Build analysis-ready TCGA-GBM matrices from downloaded Xena files.
suppressPackageStartupMessages({
  library(data.table)
  library(jsonlite)
})

raw_dir <- "rebuild/data/raw/xena"
proc_dir <- "rebuild/data/processed"
dir.create(proc_dir, recursive = TRUE, showWarnings = FALSE)

files <- list.files(raw_dir, full.names = TRUE, recursive = TRUE)
message("Raw files:\n", paste(files, collapse = "\n"))

find_file <- function(pattern) {
  hits <- files[grepl(pattern, files, ignore.case = TRUE)]
  hits <- hits[!grepl("manifest|prepared\\.rds", hits, ignore.case = TRUE)]
  if (!length(hits)) stop("No file matching: ", pattern)
  hits[[1]]
}

normalize_id <- function(x) {
  x <- as.character(x)
  x <- gsub("\\.", "-", x)
  # Keep TCGA-XX-XXXX-01 style (15 chars) when possible
  ifelse(nchar(x) >= 15, substr(x, 1, 15), x)
}

clin_path <- find_file("GBM_clinicalMatrix$")
surv_path <- find_file("GBM_survival\\.txt$")
mut_path <- find_file("GBM_mc3_gene_level")
meth450_path <- find_file("HumanMethylation450")

message("Reading clinical...")
clin <- fread(clin_path)
message("Reading survival...")
surv <- fread(surv_path)
message("Reading mutations...")
mut <- fread(mut_path)
message("Reading methylation450 (slow)...")
meth <- fread(meth450_path)

# --- Survival ---
surv_id <- names(surv)[1]
setnames(surv, surv_id, "sample_raw")
surv[, sample_id := normalize_id(sample_raw)]
os_time_col <- intersect(c("OS.time", "OS_time", "_OS_TIME", "os_time"), names(surv))
os_col <- intersect(c("OS", "OS_event", "_OS", "os"), names(surv))
if (!length(os_time_col) || !length(os_col)) {
  message("Survival columns: ", paste(names(surv), collapse = ", "))
  stop("Could not find OS / OS.time columns")
}
surv_small <- unique(surv[, .(
  sample_id,
  OS_time = as.numeric(get(os_time_col[1])),
  OS_event = as.integer(get(os_col[1]))
)])

# --- Clinical covariates ---
clin_id_col <- names(clin)[1]
setnames(clin, clin_id_col, "sample_raw")
clin[, sample_id := normalize_id(sample_raw)]
age_cols <- names(clin)[grepl("age_at_initial_pathologic_diagnosis|age_at_diagnosis|Age_at", names(clin), ignore.case = TRUE)]
sex_cols <- names(clin)[grepl("^sex$|^gender$", names(clin), ignore.case = TRUE)]
message("Age cols: ", paste(age_cols, collapse = ", "))
message("Sex cols: ", paste(sex_cols, collapse = ", "))
clin_keep <- unique(data.table(
  sample_id = clin$sample_id,
  age = if (length(age_cols)) as.numeric(clin[[age_cols[1]]]) else NA_real_,
  sex = if (length(sex_cols)) as.character(clin[[sex_cols[1]]]) else NA_character_
))

# --- Mutations (gene x sample) ---
mut_gene_col <- names(mut)[1]
setnames(mut, mut_gene_col, "gene")
mut_samples <- setdiff(names(mut), "gene")
mut_ids <- normalize_id(mut_samples)
if (anyDuplicated(mut_ids)) {
  keep <- !duplicated(mut_ids)
  mut <- mut[, c("gene", mut_samples[keep]), with = FALSE]
  mut_samples <- setdiff(names(mut), "gene")
  mut_ids <- normalize_id(mut_samples)
}
setnames(mut, mut_samples, mut_ids)

drivers <- c("TP53", "PTEN", "EGFR", "IDH1", "NF1", "PIK3R1", "PIK3CA", "RB1", "PDGFRA", "ATRX")
drivers <- intersect(drivers, mut$gene)
message("Driver genes present: ", paste(drivers, collapse = ", "))
mut_d <- mut[gene %in% drivers]
for (cn in setdiff(names(mut_d), "gene")) {
  mut_d[[cn]] <- as.integer(as.numeric(mut_d[[cn]]) > 0)
}
mut_long <- melt(mut_d, id.vars = "gene", variable.name = "sample_id", value.name = "mut")
mut_wide <- dcast(mut_long, sample_id ~ gene, value.var = "mut", fill = 0)
setnames(mut_wide, old = drivers, new = paste0(drivers, "_mut"), skip_absent = TRUE)

# --- Methylation global mean ---
meth_probe_col <- names(meth)[1]
setnames(meth, meth_probe_col, "probe")
meth_samples <- setdiff(names(meth), "probe")
meth_ids <- normalize_id(meth_samples)
if (anyDuplicated(meth_ids)) {
  keep <- !duplicated(meth_ids)
  meth <- meth[, c("probe", meth_samples[keep]), with = FALSE]
  meth_samples <- setdiff(names(meth), "probe")
  meth_ids <- normalize_id(meth_samples)
}
setnames(meth, meth_samples, meth_ids)
message("Computing global mean methylation for ", length(meth_ids), " samples...")
probe_mat <- as.matrix(meth[, meth_ids, with = FALSE])
storage.mode(probe_mat) <- "numeric"
global_mean <- colMeans(probe_mat, na.rm = TRUE)
meth_global <- data.table(sample_id = names(global_mean), mean_methylation = as.numeric(global_mean))

# Prefer primary tumor samples (-01) when duplicates at patient level
patient_id <- function(id) substr(id, 1, 12)
prefer_primary <- function(dt) {
  dt[, patient := patient_id(sample_id)]
  dt[, is_primary := as.integer(grepl("-01$", sample_id))]
  setorder(dt, patient, -is_primary, sample_id)
  unique(dt, by = "patient")
}

flow <- list(
  clinical_rows = nrow(clin),
  survival_rows = nrow(surv_small),
  mutation_samples = length(mut_ids),
  methylation450_samples = length(meth_ids)
)

base <- merge(surv_small, mut_wide, by = "sample_id", all = FALSE)
flow$surv_mut_overlap <- nrow(base)
base <- merge(base, meth_global, by = "sample_id", all.x = TRUE)
base <- merge(base, clin_keep, by = "sample_id", all.x = TRUE)
base <- prefer_primary(base)
flow$after_patient_dedup <- nrow(base)

base <- base[!is.na(OS_time) & is.finite(OS_time) & OS_time > 0 & !is.na(OS_event)]
flow$after_survival_qc <- nrow(base)
flow$events <- sum(base$OS_event == 1)
flow$censored <- sum(base$OS_event == 0)

multi <- base[!is.na(mean_methylation)]
flow$multiomics_n <- nrow(multi)
flow$multiomics_events <- sum(multi$OS_event == 1)
flow$multiomics_censored <- sum(multi$OS_event == 0)
if ("IDH1_mut" %in% names(multi)) {
  flow$multiomics_idh1_mut <- sum(multi$IDH1_mut == 1, na.rm = TRUE)
  flow$multiomics_idh1_wt <- sum(multi$IDH1_mut == 0, na.rm = TRUE)
}

mutclin <- base
flow$mutclin_n <- nrow(mutclin)
flow$mutclin_events <- sum(mutclin$OS_event == 1)

fwrite(mutclin, file.path(proc_dir, "tcga_gbm_mutclin_survival.csv"))
fwrite(multi, file.path(proc_dir, "tcga_gbm_multiomics_survival.csv"))
writeLines(toJSON(flow, pretty = TRUE, auto_unbox = TRUE),
           file.path(proc_dir, "cohort_flowchart.json"))

message("Cohort flowchart:")
print(flow)
message("Wrote: ", proc_dir)
