#!/usr/bin/env Rscript
# Extend cohorts with MGMT-STP27 promoter methylation (450k + 27k).
suppressPackageStartupMessages({
  library(data.table)
  library(jsonlite)
})

normalize_id <- function(x) {
  x <- gsub("\\.", "-", as.character(x))
  ifelse(nchar(x) >= 15, substr(x, 1, 15), x)
}
patient_id <- function(id) substr(id, 1, 12)

beta_to_M <- function(b) {
  b <- pmin(pmax(b, 1e-6), 1 - 1e-6)
  log2(b / (1 - b))
}

stp27_from_betas <- function(b1, b2) {
  # Bady et al. Acta Neuropathol 2012 / JMDx sensitivity papers
  m1 <- beta_to_M(b1)
  m2 <- beta_to_M(b2)
  logit <- 4.3215 + 0.5271 * m1 + 0.9265 * m2
  prob <- 1 / (1 + exp(-logit))
  list(prob = prob, methylated = as.integer(prob >= 0.358))
}

extract_probe_matrix <- function(path, probes) {
  message("Reading ", path)
  # Read only needed probes efficiently: first pass probe index
  # For simplicity fread all then subset (450k ~ manageable)
  meth <- fread(path)
  probe_col <- names(meth)[1]
  setnames(meth, probe_col, "probe")
  hit <- meth[probe %in% probes]
  if (nrow(hit) < length(probes)) {
    message("Found probes: ", paste(hit$probe, collapse = ", "))
  }
  samples <- setdiff(names(hit), "probe")
  ids <- normalize_id(samples)
  # drop duplicate IDs
  keep <- !duplicated(ids)
  mat <- as.matrix(hit[, samples[keep], with = FALSE])
  storage.mode(mat) <- "numeric"
  colnames(mat) <- ids[keep]
  rownames(mat) <- hit$probe
  mat
}

probes <- c("cg12434587", "cg12981137")
mat450 <- extract_probe_matrix("rebuild/data/raw/xena/TCGA.GBM.sampleMap/HumanMethylation450.gz", probes)
mat27 <- extract_probe_matrix("rebuild/data/raw/xena/TCGA.GBM.sampleMap/HumanMethylation27.gz", probes)

make_mgmt_dt <- function(mat, platform) {
  if (!all(probes %in% rownames(mat))) stop("Missing MGMT probes on ", platform)
  b1 <- mat["cg12434587", ]
  b2 <- mat["cg12981137", ]
  s <- stp27_from_betas(b1, b2)
  data.table(
    sample_id = colnames(mat),
    platform = platform,
    MGMT_cg12434587 = as.numeric(b1),
    MGMT_cg12981137 = as.numeric(b2),
    MGMT_STP27_prob = as.numeric(s$prob),
    MGMT_methylated = as.integer(s$methylated)
  )
}

mgmt450 <- make_mgmt_dt(mat450, "HM450")
mgmt27 <- make_mgmt_dt(mat27, "HM27")

# Prefer 450k when both available
mgmt <- rbind(mgmt450, mgmt27[!sample_id %in% mgmt450$sample_id])
fwrite(mgmt450, "rebuild/data/processed/mgmt_stp27_hm450.csv")
fwrite(mgmt27, "rebuild/data/processed/mgmt_stp27_hm27.csv")
fwrite(mgmt, "rebuild/data/processed/mgmt_stp27_combined.csv")

# Attach to existing matrices
mutclin <- fread("rebuild/data/processed/tcga_gbm_mutclin_survival.csv")
multi450 <- fread("rebuild/data/processed/tcga_gbm_multiomics_survival.csv")

mutclin2 <- merge(mutclin, mgmt, by = "sample_id", all.x = TRUE)
multi4502 <- merge(multi450, mgmt450, by = "sample_id", all.x = TRUE)

# Build HM27 multiomics sensitivity cohort from mutclin + mgmt27
multi27 <- merge(mutclin, mgmt27, by = "sample_id", all = FALSE)
multi27 <- multi27[!is.na(MGMT_STP27_prob)]

# Also attach global mean from 27k if useful for sensitivity (optional quick colMeans is heavy);
# for MGMT-focused analyses STP27 is enough.

flow <- list(
  hm450_mgmt_samples = nrow(mgmt450),
  hm27_mgmt_samples = nrow(mgmt27),
  mutclin_with_mgmt_any = sum(!is.na(mutclin2$MGMT_STP27_prob)),
  multiomics_hm450_n = nrow(multi4502[!is.na(MGMT_STP27_prob)]),
  multiomics_hm27_n = nrow(multi27),
  multiomics_hm450_events = sum(multi4502[!is.na(MGMT_STP27_prob)]$OS_event == 1),
  multiomics_hm27_events = sum(multi27$OS_event == 1),
  mgmt_meth_rate_hm450 = mean(multi4502[!is.na(MGMT_methylated)]$MGMT_methylated),
  mgmt_meth_rate_hm27 = mean(multi27$MGMT_methylated)
)

fwrite(mutclin2, "rebuild/data/processed/tcga_gbm_mutclin_with_mgmt.csv")
fwrite(multi4502[!is.na(MGMT_STP27_prob)], "rebuild/data/processed/tcga_gbm_multiomics_hm450_mgmt.csv")
fwrite(multi27, "rebuild/data/processed/tcga_gbm_multiomics_hm27_mgmt.csv")
writeLines(toJSON(flow, pretty = TRUE, auto_unbox = TRUE),
           "rebuild/data/processed/mgmt_cohort_flowchart.json")
print(flow)
message("MGMT cohorts written.")
