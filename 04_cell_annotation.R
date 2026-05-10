# ============================================================
# Script 04: Cell Type Annotation and Differential Expression
# ============================================================

library(Seurat)
library(ggplot2)
library(tidyverse)
library(SingleR)
library(celldex)

setwd("~/Desktop/scRNAseq-liver-analysis")

seurat <- readRDS("data/processed/seurat_clustered.rds")

# ------------------------------------------------------------
# 1. Find marker genes per cluster
# ------------------------------------------------------------
markers <- FindAllMarkers(seurat, 
                          only.pos = TRUE,
                          min.pct = 0.25,
                          logfc.threshold = 0.25)

# Top 5 markers per cluster
top5 <- markers %>%
  group_by(cluster) %>%
  slice_max(avg_log2FC, n = 5)

write.csv(markers, "outputs/tables/cluster_markers.csv", row.names = FALSE)
cat("Marker genes identified.\n")

# ------------------------------------------------------------
# 2. Automated cell type annotation with SingleR
# ------------------------------------------------------------
ref <- celldex::HumanPrimaryCellAtlasData()

expr_matrix <- GetAssayData(seurat, assay = "RNA", layer = "data")

singler_results <- SingleR(test = expr_matrix,
                           ref = ref,
                           labels = ref$label.main)

seurat$cell_type <- singler_results$labels

cat("Cell types identified:\n")
print(table(seurat$cell_type))

# ------------------------------------------------------------
# 3. UMAP with cell type annotations
# ------------------------------------------------------------
p5 <- DimPlot(seurat, reduction = "umap", 
              group.by = "cell_type",
              label = TRUE, repel = TRUE,
              label.size = 3) +
  labs(title = "UMAP by Cell Type") +
  theme_minimal() +
  theme(legend.position = "bottom",
        legend.text = element_text(size = 7))

ggsave("outputs/figures/07_umap_celltypes.png", p5,
       width = 12, height = 9, dpi = 300)

# ------------------------------------------------------------
# 4. Cell type composition by condition
# ------------------------------------------------------------
comp_df <- seurat@meta.data %>%
  group_by(condition, cell_type) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(condition) %>%
  mutate(proportion = n / sum(n))

p6 <- ggplot(comp_df, aes(x = condition, y = proportion, fill = cell_type)) +
  geom_col() +
  labs(title = "Cell Type Composition by Condition",
       x = "Condition", y = "Proportion", fill = "Cell Type") +
  theme_minimal() +
  theme(legend.text = element_text(size = 7))

ggsave("outputs/figures/08_composition.png", p6,
       width = 10, height = 7, dpi = 300)

# ------------------------------------------------------------
# 5. Save
# ------------------------------------------------------------
saveRDS(seurat, "data/processed/seurat_annotated.rds")
cat("Annotation complete.\n")






# Free memory first
rm(merged_filtered, samples, seurat_list)
gc()

# Join layers for Seurat v5
seurat <- JoinLayers(seurat)

# Now find markers
markers <- FindAllMarkers(seurat,
                          only.pos = TRUE,
                          min.pct = 0.25,
                          logfc.threshold = 0.25)

top5 <- markers %>%
  group_by(cluster) %>%
  slice_max(avg_log2FC, n = 5)

write.csv(markers, "outputs/tables/cluster_markers.csv", row.names = FALSE)
cat("Marker genes identified.\n")
cat("Total markers found:", nrow(markers), "\n")




library(SingleR)
library(celldex)

ref <- celldex::HumanPrimaryCellAtlasData()

expr_matrix <- GetAssayData(seurat, assay = "RNA", layer = "data")

singler_results <- SingleR(test = expr_matrix,
                           ref = ref,
                           labels = ref$label.main)

seurat$cell_type <- singler_results$labels

cat("Cell types identified:\n")
print(table(seurat$cell_type))



p5 <- DimPlot(seurat, reduction = "umap",
              group.by = "cell_type",
              label = TRUE, repel = TRUE,
              label.size = 3) +
  labs(title = "UMAP by Cell Type") +
  theme_minimal() +
  theme(legend.position = "bottom",
        legend.text = element_text(size = 7))

ggsave("outputs/figures/07_umap_celltypes.png", p5,
       width = 12, height = 9, dpi = 300)

comp_df <- seurat@meta.data %>%
  group_by(condition, cell_type) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(condition) %>%
  mutate(proportion = n / sum(n))

p6 <- ggplot(comp_df, aes(x = condition, y = proportion, fill = cell_type)) +
  geom_col() +
  labs(title = "Cell Type Composition by Condition",
       x = "Condition", y = "Proportion", fill = "Cell Type") +
  theme_minimal() +
  theme(legend.text = element_text(size = 7))

ggsave("outputs/figures/08_composition.png", p6,
       width = 10, height = 7, dpi = 300)

saveRDS(seurat, "data/processed/seurat_annotated.rds")
cat("Annotation complete.\n")







