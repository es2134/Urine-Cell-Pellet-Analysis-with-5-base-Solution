#!/usr/bin/env Rscript

options(repos = c(CRAN = "https://cloud.r-project.org"))

library(ggplot2)
library(ggrepel)
library(data.table)
library(DSS)
library(bsseq)
library(BiocParallel)

register(SerialParam())

# =============================================================================
# PATHS
# =============================================================================

data_dir <- "/home/es2134/5-base-analysis/methylation/run1/methylation_autosomes"
out_dir  <- "/home/es2134/5-base-analysis/methylation/run1/results"

# =============================================================================
# STEP 1: Load DMRs from unfiltered run
# =============================================================================

message("Loading DMRs...")
dmrs <- fread(file.path(out_dir, "DMRs_all.csv"))
dmrs[, dmr_id := paste(chr, start, end, sep = "_")]
setkey(dmrs, chr, start, end)
message("  DMRs: ", nrow(dmrs))

# =============================================================================
# STEP 2: Define all 10 samples
# =============================================================================

samples <- c(
  Sample2_cont  = "ACED-CAM-0033a.methylation.txt",
  Sample6_cont  = "ACED-CAM-021a.methylation.txt",
  Sample10_cont = "ACED-CAM-030a.methylation.txt",
  Sample11_cont = "ACED-CAM-032a.methylation.txt",
  Sample1_case  = "ACED-CAM-0026a.methylation.txt",
  Sample4_case  = "ACED-CAM-014a.methylation.txt",
#  Sample5_case  = "ACED-CAM-0206.methylation.txt",
  Sample7_case  = "ACED-CAM-0236.methylation.txt",
  Sample8_case  = "ACED-CAM-028a.methylation.txt",
  Sample9_case  = "ACED-CAM-029a.methylation.txt"
)

control_samples <- c("Sample2_cont", "Sample6_cont",
                     "Sample10_cont", "Sample11_cont")
case_samples    <- c("Sample1_case", "Sample4_case",
                     "Sample7_case", "Sample8_case", "Sample9_case")

# =============================================================================
# STEP 3: Compute mean methylation per DMR per sample
# =============================================================================

meth_list <- list()

for (name in names(samples)) {
  message("  ", name)

  dt <- fread(file.path(data_dir, samples[name]),
              col.names = c("chr", "pos", "N", "X"))
  dt[, methylation := X / N]
  dt[, end := pos]
  setkey(dt, chr, pos, end)

  overlap <- foverlaps(dt,
                       dmrs[, .(chr, start, end, dmr_id)],
                       by.x    = c("chr", "pos", "end"),
                       by.y    = c("chr", "start", "end"),
                       nomatch = 0L)

  dmr_meth <- overlap[, .(methylation = mean(methylation, na.rm = TRUE)),
                      by = dmr_id]

  meth_list[[name]] <- dmr_meth
}

# =============================================================================
# STEP 4: Build matrix
# =============================================================================

meth_combined <- Reduce(
  function(a, b) merge(a, b, by = "dmr_id", all = FALSE),
  lapply(names(meth_list), function(n) {
    dt <- meth_list[[n]]
    setnames(dt, "methylation", n)
    dt
  })
)

meth_matrix <- as.matrix(meth_combined[, -1, with = FALSE])
rownames(meth_matrix) <- meth_combined$dmr_id
meth_matrix <- meth_matrix[complete.cases(meth_matrix), ]

message("  DMR sites used for PCA: ", nrow(meth_matrix))

# =============================================================================
# STEP 5: PCA
# =============================================================================

pca           <- prcomp(t(meth_matrix), scale. = TRUE, center = TRUE)
var_explained <- summary(pca)$importance[2, ] * 100

pca_df <- data.frame(
  sample = names(samples),
  PC1    = pca$x[, 1],
  PC2    = pca$x[, 2],
  group  = c(rep("Control", length(control_samples)),
             rep("Case",    length(case_samples)))
)

message("PC1: ", round(var_explained[1], 1), "%")
message("PC2: ", round(var_explained[2], 1), "%")
print(pca_df)

# =============================================================================
# STEP 6: Plot
# =============================================================================

p <- ggplot(pca_df, aes(x = PC1, y = PC2, color = group, label = sample)) +
  geom_point(size = 6, alpha = 0.9) +
  geom_text_repel(size = 3.5, show.legend = FALSE) +
  scale_color_manual(values = c("Control" = "#00897B",   # teal
                                "Case"    = "#E87722")) + # orange
  labs(
    title    = "PCA of CpG Methylation at DMRs",
    subtitle = paste0("PC1 explains ", round(var_explained[1], 1),
                      "% and PC2 explains ", round(var_explained[2], 1),
                      "% of variance  |  Unfiltered  |  All samples included"),
    x        = paste0("PC1 (", round(var_explained[1], 1), "%)"),
    y        = paste0("PC2 (", round(var_explained[2], 1), "%)"),
    color    = "Group"
  ) +
  theme_bw(base_size = 13) +
  theme(
    plot.title      = element_text(face = "bold", size = 14),
    plot.subtitle   = element_text(size = 9, color = "grey40"),
    legend.position = "right"
  ) +
  guides(color = guide_legend(override.aes = list(size = 5)))

ggsave(
  file.path(out_dir, "PCA_DMR_unfiltered_no_Sample5.png"),
  p, width = 8, height = 6, dpi = 150
)

message("Done! Saved to: ", file.path(out_dir, "PCA_DMR_unfiltered.png"))
