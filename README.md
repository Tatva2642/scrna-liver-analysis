# Single-Cell RNA-seq Analysis of Human Liver Disease

## Overview
End-to-end scRNA-seq pipeline analysing immune cell populations in healthy 
vs cirrhotic human liver tissue using public data from the University of Edinburgh.

**Dataset:** GSE136103 — 18,898 cells, 6 donors (3 healthy, 3 cirrhotic)  
**Tools:** R, Seurat v5, SingleR, celldex, ggplot2

## Scripts
| Script | Description |
|--------|-------------|
| 01_load_data.R | Load and merge 10x Genomics samples into Seurat object |
| 02_qc.R | QC filtering, mitochondrial percentage, cell filtering |
| 03_normalise_cluster.R | Normalisation, PCA, UMAP, clustering |
| 04_cell_annotation.R | SingleR automated cell type annotation |
| 05_differential_expression.R | DE analysis between healthy and cirrhotic conditions |

## Key Results
- 24 distinct cell clusters identified across 18,898 cells
- Major populations: T cells (36%), NK cells (26%), Monocytes (13%)
- Cirrhotic liver shows NK cell depletion and myeloid expansion vs healthy
- 421 significant DE genes in NK cells between conditions
- Cytotoxic T cell markers (NKG7, CD8A, CCL4) downregulated in cirrhotic T cells

## Requirements
R packages: Seurat, SingleR, celldex, ggplot2, tidyverse, ggrepel