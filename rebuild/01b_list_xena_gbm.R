library(UCSCXenaTools)
data("XenaData")
idx <- grepl("GBM", XenaData$XenaDatasets) | grepl("Glioblastoma", XenaData$XenaCohorts)
x <- XenaData[idx, c("XenaHostNames", "XenaDatasets", "SampleCount", "DataSubtype", "XenaCohorts")]
keep <- grepl("clinical|survival|mutect|mc3|somatic|methylation|phenotype", x$XenaDatasets, ignore.case = TRUE) |
  grepl("clinical|survival|mutation|methylation", x$DataSubtype, ignore.case = TRUE)
out <- as.data.frame(x[keep, ])
print(out, row.names = FALSE)
write.csv(out, "rebuild/data/xena_gbm_catalog.csv", row.names = FALSE)
