# ============================================================
# Script 02: Quality Control
# ============================================================

library(Seurat)
library(ggplot2)
library(tidyverse)

setwd("~/Desktop/scRNAseq-liver-analysis")

merged <- readRDS("data/processed/merged_seurat.rds")

# ------------------------------------------------------------
# 1. Calculate mitochondrial percentage
# ------------------------------------------------------------
merged[["percent.mt"]] <- PercentageFeatureSet(merged, pattern = "^MT-")

# Summary before filtering
cat("Before QC filtering:\n")
cat("Cells:", ncol(merged), "\n")
summary(merged$nFeature_RNA)
summary(merged$nCount_RNA)
summary(merged$percent.mt)

# ------------------------------------------------------------
# 2. QC violin plots
# ------------------------------------------------------------
p1 <- VlnPlot(merged, 
              features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
              group.by = "condition",
              ncol = 3, pt.size = 0) &
  theme_minimal()

ggsave("outputs/figures/01_qc_violin.png", p1, 
       width = 12, height = 5, dpi = 300)

# ------------------------------------------------------------
# 3. Scatter plots to detect outliers
# ------------------------------------------------------------
p2 <- FeatureScatter(merged, feature1 = "nCount_RNA", 
                     feature2 = "nFeature_RNA",
                     group.by = "condition") +
  theme_minimal()

ggsave("outputs/figures/02_qc_scatter.png", p2,
       width = 8, height = 6, dpi = 300)

# ------------------------------------------------------------
# 4. Filter cells
# ------------------------------------------------------------
merged_filtered <- subset(merged,
                          subset = nFeature_RNA > 200 &
                            nFeature_RNA < 4000 &
                            nCount_RNA < 20000 &
                            percent.mt < 20
)

cat("\nAfter QC filtering:\n")
cat("Cells remaining:", ncol(merged_filtered), "\n")
cat("Cells removed:", ncol(merged) - ncol(merged_filtered), "\n")
table(merged_filtered$condition)

# ------------------------------------------------------------
# 5. Save
# ------------------------------------------------------------
saveRDS(merged_filtered, "data/processed/seurat_filtered.rds")
cat("Filtered object saved.\n")




rm(merged, seurat_list, test)
gc()

