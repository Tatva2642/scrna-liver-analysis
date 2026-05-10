# ============================================================
# Script 05: Differential Expression Healthy vs Cirrhotic
# ============================================================

library(Seurat)
library(ggplot2)
library(tidyverse)

setwd("~/Desktop/scRNAseq-liver-analysis")

seurat <- readRDS("data/processed/seurat_annotated.rds")
seurat <- JoinLayers(seurat)

# ------------------------------------------------------------
# 1. DE in T cells
# ------------------------------------------------------------
Idents(seurat) <- "cell_type"
t_cells <- subset(seurat, idents = "T_cells")
Idents(t_cells) <- "condition"

de_tcells <- FindMarkers(t_cells,
                         ident.1 = "Cirrhotic",
                         ident.2 = "Healthy",
                         min.pct = 0.25,
                         logfc.threshold = 0.25)

de_tcells$gene <- rownames(de_tcells)
de_tcells <- de_tcells %>% arrange(p_val_adj)

cat("DE genes in T cells (Cirrhotic vs Healthy):", nrow(de_tcells), "\n")
cat("Significant (padj < 0.05):", sum(de_tcells$p_val_adj < 0.05), "\n")

write.csv(de_tcells, "outputs/tables/de_tcells.csv", row.names = FALSE)

# ------------------------------------------------------------
# 2. Volcano plot for T cells
# ------------------------------------------------------------
de_tcells <- de_tcells %>%
  mutate(
    Significant = p_val_adj < 0.05 & abs(avg_log2FC) > 0.5,
    Label = ifelse(Significant & abs(avg_log2FC) > 1, gene, NA)
  )

p7 <- ggplot(de_tcells, aes(x = avg_log2FC, y = -log10(p_val_adj),
                            colour = Significant)) +
  geom_point(alpha = 0.7, size = 1.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey50") +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", colour = "grey50") +
  ggrepel::geom_text_repel(aes(label = Label), size = 3, max.overlaps = 15,
                           na.rm = TRUE) +
  scale_colour_manual(values = c("FALSE" = "grey60", "TRUE" = "#E84646")) +
  labs(title = "Differential Expression in T Cells: Cirrhotic vs Healthy",
       x = "Log2 Fold Change", y = "-log10(Adjusted p-value)") +
  theme_minimal()

ggsave("outputs/figures/09_volcano_tcells.png", p7,
       width = 9, height = 7, dpi = 300)

# ------------------------------------------------------------
# 3. DE in NK cells
# ------------------------------------------------------------
nk_cells <- subset(seurat, idents = "NK_cell")
Idents(nk_cells) <- "condition"

de_nk <- FindMarkers(nk_cells,
                     ident.1 = "Cirrhotic",
                     ident.2 = "Healthy",
                     min.pct = 0.25,
                     logfc.threshold = 0.25)

de_nk$gene <- rownames(de_nk)
de_nk <- de_nk %>% arrange(p_val_adj)

cat("DE genes in NK cells:", nrow(de_nk), "\n")
cat("Significant (padj < 0.05):", sum(de_nk$p_val_adj < 0.05), "\n")

write.csv(de_nk, "outputs/tables/de_nkcells.csv", row.names = FALSE)

cat("Differential expression complete.\n")