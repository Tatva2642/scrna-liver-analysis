# ============================================================
# Script 03: Normalisation, Dimensionality Reduction, Clustering
# ============================================================

library(Seurat)
library(ggplot2)
library(tidyverse)

setwd("~/Desktop/scRNAseq-liver-analysis")

seurat <- readRDS("data/processed/seurat_filtered.rds")

# ------------------------------------------------------------
# 1. Normalise
# ------------------------------------------------------------
seurat <- NormalizeData(seurat)
seurat <- FindVariableFeatures(seurat, nfeatures = 2000)

# Plot top variable features
top20 <- head(VariableFeatures(seurat), 20)
p1 <- VariableFeaturePlot(seurat)
p1 <- LabelPoints(plot = p1, points = top20, repel = TRUE)
ggsave("outputs/figures/03_variable_features.png", p1,
       width = 10, height = 6, dpi = 300)

# ------------------------------------------------------------
# 2. Scale and PCA
# ------------------------------------------------------------
seurat <- ScaleData(seurat)
seurat <- RunPCA(seurat, npcs = 30)

# Elbow plot
p2 <- ElbowPlot(seurat, ndims = 30) + theme_minimal()
ggsave("outputs/figures/04_elbow_plot.png", p2,
       width = 8, height = 5, dpi = 300)

# ------------------------------------------------------------
# 3. Cluster
# ------------------------------------------------------------
seurat <- FindNeighbors(seurat, dims = 1:20)
seurat <- FindClusters(seurat, resolution = 0.5)
seurat <- RunUMAP(seurat, dims = 1:20)

cat("Number of clusters:", length(unique(seurat$seurat_clusters)), "\n")
table(seurat$seurat_clusters)

# ------------------------------------------------------------
# 4. UMAP plots
# ------------------------------------------------------------
p3 <- DimPlot(seurat, reduction = "umap", group.by = "seurat_clusters",
              label = TRUE) +
  labs(title = "UMAP by Cluster") +
  theme_minimal()

ggsave("outputs/figures/05_umap_clusters.png", p3,
       width = 8, height = 7, dpi = 300)

p4 <- DimPlot(seurat, reduction = "umap", group.by = "condition",
              cols = c("Cirrhotic" = "#E84646", "Healthy" = "#2C7BB6")) +
  labs(title = "UMAP by Condition") +
  theme_minimal()

ggsave("outputs/figures/06_umap_condition.png", p4,
       width = 8, height = 7, dpi = 300)

# ------------------------------------------------------------
# 5. Save
# ------------------------------------------------------------
saveRDS(seurat, "data/processed/seurat_clustered.rds")
cat("Clustering complete.\n")