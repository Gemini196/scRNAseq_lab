# Lab Data Analysis

This directory contains analysis scripts for the lab-provided single-cell RNA-seq datasets stored in `data/lab_data`.

## Files

- `main.py` - Python Scanpy pipeline for loading, QC, filtering, normalization, dimensionality reduction, clustering, and sample-level differential expression of `NE-PL7` and `Sh-PL4`.
- `lab_data_seurat_pipeline.R` - R Seurat pipeline for sample QC, integration, clustering, marker detection, differential expression and GO enrichment analysis.

## Data sources

- `data/lab_data/NE-PL7/filtered_feature_bc_matrix`
- `data/lab_data/Sh-PL4/filtered_feature_bc_matrix`

## Usage

### Python Scanpy pipeline

Run the pipeline from the repository root:

```bash
python lab_data_analysis/main.py
```

This will write output files to `lab_data_analysis/output/`.

### R Seurat pipeline

Run the R script from the repository root:

```bash
Rscript lab_data_analysis/lab_data_seurat_pipeline.R
```

This will write output files to `lab_data_analysis/output/` and plots to `lab_data_analysis/plots/`.

## Requirements

- Python dependencies: `scanpy`, `pandas`, and other Scanpy ecosystem packages used in `main.py`
- R dependencies: `Seurat`, `dplyr`, `patchwork`, `ggplot2`, `clusterProfiler`, `org.Hs.eg.db`, `enrichplot`

## Outputs

Expected outputs include:

- `lab_data_integrated_seurat.rds`
- `lab_data_cluster_markers.csv`
- `lab_data_top_cluster_markers.csv`
- `lab_data_cluster_annotation_by_markers.csv`
- `NEPL7_vs_ShPL4_diffexpr.csv`
- `NEPL7_vs_ShPL4_significant_genes.csv`
- `NEPL7_vs_ShPL4_GO_enrichment.csv`
- UMAP and GO enrichment plots in `lab_data_analysis/plots/`
