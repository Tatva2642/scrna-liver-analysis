# ============================================================
# Script 01: Load and merge healthy vs cirrhotic liver data
# ============================================================

library(Seurat)
library(ggplot2)
library(tidyverse)

setwd("~/Desktop/scRNAseq-liver-analysis")

# ------------------------------------------------------------
# 1. Define sample files
# ------------------------------------------------------------
raw_path <- "data/raw"

samples <- list(
  healthy1 = list(
    mtx     = file.path(raw_path, "GSM4041150_healthy1_cd45+_matrix.mtx.gz"),
    cells   = file.path(raw_path, "GSM4041150_healthy1_cd45+_barcodes.tsv.gz"),
    genes   = file.path(raw_path, "GSM4041150_healthy1_cd45+_genes.tsv.gz")
  ),
  healthy2 = list(
    mtx     = file.path(raw_path, "GSM4041153_healthy2_cd45+_matrix.mtx.gz"),
    cells   = file.path(raw_path, "GSM4041153_healthy2_cd45+_barcodes.tsv.gz"),
    genes   = file.path(raw_path, "GSM4041153_healthy2_cd45+_genes.tsv.gz")
  ),
  healthy3 = list(
    mtx     = file.path(raw_path, "GSM4041155_healthy3_cd45+_matrix.mtx.gz"),
    cells   = file.path(raw_path, "GSM4041155_healthy3_cd45+_barcodes.tsv.gz"),
    genes   = file.path(raw_path, "GSM4041155_healthy3_cd45+_genes.tsv.gz")
  ),
  cirrhotic1 = list(
    mtx     = file.path(raw_path, "GSM4041161_cirrhotic1_cd45+_matrix.mtx.gz"),
    cells   = file.path(raw_path, "GSM4041161_cirrhotic1_cd45+_barcodes.tsv.gz"),
    genes   = file.path(raw_path, "GSM4041161_cirrhotic1_cd45+_genes.tsv.gz")
  ),
  cirrhotic2 = list(
    mtx     = file.path(raw_path, "GSM4041164_cirrhotic2_cd45+_matrix.mtx.gz"),
    cells   = file.path(raw_path, "GSM4041164_cirrhotic2_cd45+_barcodes.tsv.gz"),
    genes   = file.path(raw_path, "GSM4041164_cirrhotic2_cd45+_genes.tsv.gz")
  ),
  cirrhotic3 = list(
    mtx     = file.path(raw_path, "GSM4041166_cirrhotic3_cd45+_matrix.mtx.gz"),
    cells   = file.path(raw_path, "GSM4041166_cirrhotic3_cd45+_barcodes.tsv.gz"),
    genes   = file.path(raw_path, "GSM4041166_cirrhotic3_cd45+_genes.tsv.gz")
  )
)

# ------------------------------------------------------------
# 2. Load each sample into a Seurat object
# ------------------------------------------------------------
seurat_list <- lapply(names(samples), function(sample_name) {
  s <- samples[[sample_name]]
  mat <- ReadMtx(mtx = s$mtx, cells = s$cells, features = s$genes)
  obj <- CreateSeuratObject(counts = mat, project = sample_name, 
                            min.cells = 3, min.features = 200)
  obj$sample <- sample_name
  obj$condition <- ifelse(grepl("healthy", sample_name), "Healthy", "Cirrhotic")
  return(obj)
})

names(seurat_list) <- names(samples)

# ------------------------------------------------------------
# 3. Merge all samples
# ------------------------------------------------------------
merged <- merge(seurat_list[[1]], 
                y = seurat_list[2:length(seurat_list)],
                add.cell.ids = names(samples),
                project = "LiverDisease")

cat("Total cells after merge:", ncol(merged), "\n")
cat("Total genes:", nrow(merged), "\n")
table(merged$condition)

# ------------------------------------------------------------
# 4. Save
# ------------------------------------------------------------
saveRDS(merged, "data/processed/merged_seurat.rds")
cat("Merged object saved.\n")