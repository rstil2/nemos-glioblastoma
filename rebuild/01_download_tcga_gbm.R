#!/usr/bin/env Rscript
# Download TCGA-GBM (and optional GBMLGG meth) from UCSC Xena via UCSCXenaTools.
suppressPackageStartupMessages({
  library(UCSCXenaTools)
  library(data.table)
  library(jsonlite)
})

out_dir <- "rebuild/data/raw/xena"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

data("XenaData", package = "UCSCXenaTools")

wanted <- c(
  "TCGA.GBM.sampleMap/GBM_clinicalMatrix",
  "survival/GBM_survival.txt",
  "mc3_gene_level/GBM_mc3_gene_level.txt",
  "TCGA.GBM.sampleMap/HumanMethylation450",
  "TCGA.GBM.sampleMap/HumanMethylation27"
)

targets <- XenaData[XenaData$XenaDatasets %in% wanted, ]
if (nrow(targets) != length(wanted)) {
  missing <- setdiff(wanted, targets$XenaDatasets)
  stop("Missing datasets: ", paste(missing, collapse = ", "))
}

message("Generating hub for:\n", paste(targets$XenaDatasets, collapse = "\n"))
hub <- XenaGenerate(XenaData = targets)
query <- XenaQuery(hub)
dl <- XenaDownload(query, destdir = out_dir, force = FALSE)

# Prefer loading into R objects and writing clean CSVs for downstream Python/R
xe <- XenaPrepare(dl)

# XenaPrepare may return a list of data.frames/data.tables
saveRDS(xe, file.path(out_dir, "xena_prepared.rds"))

manifest <- list(
  timestamp = as.character(Sys.time()),
  datasets = targets$XenaDatasets,
  sample_counts = targets$SampleCount,
  files = list.files(out_dir, full.names = TRUE)
)
writeLines(toJSON(manifest, pretty = TRUE, auto_unbox = TRUE),
           file.path(out_dir, "download_manifest.json"))
message("Done. Files in ", normalizePath(out_dir))
print(manifest$files)
