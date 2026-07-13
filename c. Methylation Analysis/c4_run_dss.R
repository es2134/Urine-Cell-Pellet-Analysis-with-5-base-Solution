#!/usr/bin/env Rscript

library(DSS)
library(bsseq)
library(data.table)
library(BiocParallel)

register(SerialParam())

# =============================================================================
# PARAMETERS
# =============================================================================

MIN_COV_ALL    <- 5     # min coverage across ALL samples
MIN_COV_SAMPLE <- 5    # min coverage per sample — set to missing if below
DELTA          <- 0.1   # min methylation difference
DML_PVAL       <- 0.01  # DML p-value threshold
DMR_MIN_LEN    <- 50    # min DMR length in bp
DMR_MIN_CG     <- 3     # min CpGs per DMR
DMR_DIS_MERGE  <- 100   # merge DMRs within this distance
DMR_PCT_SIG    <- 0.5   # fraction of CpGs that must be significant

# =============================================================================
# PATHS
# =============================================================================

data_dir <- "/home/es2134/5-base-analysis/methylation/run2/methylation_autosomes"
out_dir  <- "/home/es2134/5-base-analysis/methylation/run2/results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# =============================================================================
# LOAD SAMPLES
# =============================================================================

message("Loading samples...")

load_sample <- function(file, min_cov_sample) {
  message("  Loading: ", basename(file))
  dt <- fread(file, col.names = c("chr", "pos", "N", "X"))
  # Set sites below per-sample threshold to missing
  message("    Sites loaded: ", format(nrow(dt), big.mark = ","))
  return(as.data.frame(dt))
}

# Controls
sample2_cont  <- load_sample(file.path(data_dir, "ACED-CAM-0033a.methylation.txt"), MIN_COV_SAMPLE)
sample6_cont  <- load_sample(file.path(data_dir, "ACED-CAM-021a.methylation.txt"),  MIN_COV_SAMPLE)
sample10_cont <- load_sample(file.path(data_dir, "ACED-CAM-030a.methylation.txt"),  MIN_COV_SAMPLE)
sample11_cont <- load_sample(file.path(data_dir, "ACED-CAM-032a.methylation.txt"),  MIN_COV_SAMPLE)

# Cases
sample1_case <- load_sample(file.path(data_dir, "ACED-CAM-0026a.methylation.txt"), MIN_COV_SAMPLE)
sample4_case <- load_sample(file.path(data_dir, "ACED-CAM-014a.methylation.txt"),  MIN_COV_SAMPLE)
sample5_case <- load_sample(file.path(data_dir, "ACED-CAM-0206.methylation.txt"),  MIN_COV_SAMPLE)
sample7_case <- load_sample(file.path(data_dir, "ACED-CAM-0236.methylation.txt"),  MIN_COV_SAMPLE)
sample8_case <- load_sample(file.path(data_dir, "ACED-CAM-028a.methylation.txt"),  MIN_COV_SAMPLE)
sample9_case <- load_sample(file.path(data_dir, "ACED-CAM-029a.methylation.txt"),  MIN_COV_SAMPLE)

message("All samples loaded")

# =============================================================================
# CREATE BSSEQ OBJECT
# =============================================================================

message("Creating BSseq object...")

BSobj <- makeBSseqData(
  list(sample2_cont,  sample6_cont,  sample10_cont, sample11_cont,
       sample1_case, sample4_case, sample5_case,
       sample7_case, sample8_case, sample9_case),
  c("Sample2_cont",  "Sample6_cont",  "Sample10_cont", "Sample11_cont",
    "Sample1_case", "Sample4_case", "Sample5_case",
    "Sample7_case", "Sample8_case", "Sample9_case")
)

message("BSseq object created")
BSobj

# =============================================================================
# FILTER: MIN COVERAGE ACROSS ALL SAMPLES
# =============================================================================

message("Filtering sites with coverage < ", MIN_COV_ALL, "x in any sample...")

cov_matrix <- getCoverage(BSobj)
keep       <- rowSums(cov_matrix >= MIN_COV_ALL) == ncol(cov_matrix)
BSobj      <- BSobj[keep, ]

message("  Sites after filter: ", format(nrow(BSobj), big.mark = ","))

saveRDS(BSobj, file.path(out_dir, "BSobj_filtered.rds"))
message("BSobj saved!")

# =============================================================================
# SMOOTHING
# =============================================================================

message("Running BSmooth...")

BSobj_smooth <- BSmooth(
  BSobj,
  BPPARAM = SerialParam(),
  verbose = TRUE
)

saveRDS(BSobj_smooth, file.path(out_dir, "BSobj_smooth.rds"))
message("Smoothed BSobj saved")

# =============================================================================
# DML TEST
# =============================================================================

message("Running DMLtest...")

dmlTest <- DMLtest(
  BSobj_smooth,
  group1    = c("Sample1_case", "Sample4_case", "Sample5_case",
                "Sample7_case", "Sample8_case", "Sample9_case"),
  group2    = c("Sample2_cont", "Sample6_cont",
                "Sample10_cont", "Sample11_cont"),
  smoothing = TRUE,
  ncores    = 1
)

saveRDS(dmlTest, file.path(out_dir, "dmlTest.rds"))
message("dmlTest saved")

# =============================================================================
# CALL DMLs
# =============================================================================

message("Calling DMLs...")

dmls <- callDML(
  dmlTest,
  delta       = DELTA,
  p.threshold = DML_PVAL
)

message("DMLs found: ", nrow(dmls))
message("  Hyper in cases: ", nrow(dmls[dmls$diff > 0, ]))
message("  Hypo in cases:  ", nrow(dmls[dmls$diff < 0, ]))

write.csv(dmls, file.path(out_dir, "DMLs_all.csv"), row.names = FALSE)
message("DMLs saved")

# =============================================================================
# CALL DMRs
# =============================================================================

message("Calling DMRs...")

dmrs <- callDMR(
  dmlTest,
  delta       = DELTA,
  p.threshold = DML_PVAL,
  minlen      = DMR_MIN_LEN,
  minCG       = DMR_MIN_CG,
  dis.merge   = DMR_DIS_MERGE,
  pct.sig     = DMR_PCT_SIG
)

message("DMRs found: ", nrow(dmrs))
message("  Hyper in cases: ", nrow(dmrs[dmrs$diff.Methy > 0, ]))
message("  Hypo in cases:  ", nrow(dmrs[dmrs$diff.Methy < 0, ]))

write.csv(dmrs, file.path(out_dir, "DMRs_all.csv"), row.names = FALSE)

# Save BED file
dmr_bed <- data.frame(
  chr       = dmrs$chr,
  start     = dmrs$start - 1,
  end       = dmrs$end,
  name      = paste0("DMR_", seq_len(nrow(dmrs))),
  score     = round(abs(dmrs$areaStat)),
  direction = ifelse(dmrs$diff.Methy > 0, "hyper", "hypo")
)
write.table(dmr_bed,
            file.path(out_dir, "DMRs.bed"),
            sep       = "\t",
            quote     = FALSE,
            row.names = FALSE,
            col.names = FALSE)

message("DMRs and BED file saved")

# =============================================================================
# VISUALISE TOP 20 DMRs
# =============================================================================

message("Plotting top 20 DMRs...")

plot_dir <- file.path(out_dir, "DMR_plots")
dir.create(plot_dir, showWarnings = FALSE)

top20 <- dmrs[order(abs(dmrs$areaStat), decreasing = TRUE), ][1:min(20, nrow(dmrs)), ]

for (i in seq_len(nrow(top20))) {
  tryCatch({
    fname <- file.path(plot_dir,
                       sprintf("DMR_%02d_%s_%s_%s.png",
                               i,
                               top20$chr[i],
                               top20$start[i],
                               ifelse(top20$diff.Methy[i] > 0, "hyper", "hypo")))
    png(fname, width = 1400, height = 900, res = 150)
    showOneDMR(top20[i, ], BSobj_smooth)
    dev.off()
    message("  Saved DMR ", i, ": ", basename(fname))
  }, error = function(e) {
    message("  Failed DMR ", i, ": ", e$message)
    dev.off()
  })
}

# =============================================================================
# SUMMARY
# =============================================================================

message("\n=== Analysis complete ===")
message("Output directory: ", out_dir)
message("Total DMRs:       ", nrow(dmrs))
message("Hyper in cases:   ", nrow(dmrs[dmrs$diff.Methy > 0, ]))
message("Hypo in cases:    ", nrow(dmrs[dmrs$diff.Methy < 0, ]))
message("Median length:    ", median(dmrs$length), " bp")
message("Median nCG:       ", median(dmrs$nCG))
message("Plots saved in:   ", plot_dir)
