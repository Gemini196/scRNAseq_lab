# Lab data Seurat analysis pipeline for NEPL7 (noise exposed) and ShPL4 (sham)
#
# This script performs QC, integration, clustering, differential expression,
# cluster marker identification, and GO enrichment analysis.

library(Seurat)
library(dplyr)
library(patchwork)
library(ggplot2)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)

#' Resolve script/project/data/output paths
#'
#' get_paths() determines the script directory and computes the
#' project root, data root, output directory, and plots directory.
#'
#' Returns a named list: `script_dir`, `project_root`, `data_root`,
#' `output_dir`, `plots_dir`.
#'
#' Function start: get_paths
get_paths <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("--file=", args, value = TRUE)
  script_dir <- NULL
  if (length(file_arg) > 0) {
    script_dir <- dirname(normalizePath(sub("^--file=", "", file_arg), winslash = "/"))
  }
  if (is.null(script_dir)) {
    source_file <- tryCatch(sys.frames()[[1]]$ofile, error = function(e) NULL)
    if (!is.null(source_file)) {
      script_dir <- dirname(normalizePath(source_file, winslash = "/"))
    }
  }
  if (is.null(script_dir) && requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    script_dir <- dirname(normalizePath(rstudioapi::getActiveDocumentContext()$path, winslash = "/"))
  }
  if (is.null(script_dir)) {
    script_dir <- getwd()
  }

  project_root <- normalizePath(file.path(script_dir, ".."), winslash = "/")
  data_root <- normalizePath(file.path(project_root, "data", "lab_data"), winslash = "/")
  if (!dir.exists(data_root)) {
    candidates <- c(
      file.path(getwd(), "scRNAseq_lab"),
      file.path(getwd(), "repos", "scRNAseq_lab"),
      file.path(getwd(), "..", "repos", "scRNAseq_lab")
    )
    for (cand in candidates) {
      cand <- tryCatch(normalizePath(cand, winslash = "/"), error = function(e) NULL)
      if (!is.null(cand) && dir.exists(file.path(cand, "data", "lab_data"))) {
        project_root <- cand
        data_root <- file.path(project_root, "data", "lab_data")
        break
      }
    }
  }

  if (!dir.exists(data_root)) {
    stop("Data directory not found: ", data_root, "\nscript_dir=", script_dir, "\nproject_root=", project_root)
  }

  output_dir <- file.path(project_root, "lab_data_analysis", "output", "seurat_pipe")
  plots_dir <- file.path(output_dir, "plots")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)

  list(
    script_dir = script_dir,
    project_root = project_root,
    data_root = data_root,
    output_dir = output_dir,
    plots_dir = plots_dir
  )
# close function
}

# End of get_paths

# Resolve paths via helper
paths <- get_paths()
script_dir <- paths$script_dir
project_root <- paths$project_root
data_root <- paths$data_root
output_dir <- paths$output_dir
plots_dir <- paths$plots_dir

sample_paths <- list(
  "NE-PL7" = file.path(data_root, "NE-PL7", "filtered_feature_bc_matrix"),
  "Sh-PL4" = file.path(data_root, "Sh-PL4", "filtered_feature_bc_matrix")
)

# Load each sample as a Seurat object and annotate metadata
seurat_list <- lapply(names(sample_paths), function(sample_name) {
  data_path <- sample_paths[[sample_name]]
  if (!dir.exists(data_path)) {
    stop("Data directory not found: ", data_path)
  }

  message("Loading sample: ", sample_name)
  counts <- Read10X(data.dir = data_path)
  obj <- CreateSeuratObject(counts = counts, project = sample_name, min.cells = 3, min.features = 200)
  obj$sample <- sample_name
  obj
})
names(seurat_list) <- names(sample_paths)

# QC and SCTransform on each sample
seurat_list <- lapply(seurat_list, function(obj) {
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
  obj <- subset(obj, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 15)
  
  obj <- SCTransform(obj, vars.to.regress = "percent.mt", verbose = FALSE)
  obj
})

# Integration workflow with SCT normalization
features <- SelectIntegrationFeatures(object.list = seurat_list, nfeatures = 3000)
seurat_list <- PrepSCTIntegration(object.list = seurat_list, anchor.features = features, verbose = FALSE)
anchors <- FindIntegrationAnchors(object.list = seurat_list, normalization.method = "SCT", anchor.features = features, verbose = FALSE)
combined <- IntegrateData(anchorset = anchors, normalization.method = "SCT", verbose = FALSE)

# Standard processing on integrated object
DefaultAssay(combined) <- "integrated"
combined <- ScaleData(combined, verbose = FALSE)
combined <- RunPCA(combined, verbose = FALSE)
combined <- RunUMAP(combined, dims = 1:30, verbose = FALSE)
combined <- FindNeighbors(combined, dims = 1:30, verbose = FALSE)
combined <- FindClusters(combined, resolution = 0.5, verbose = FALSE)

combined$sample <- factor(combined$sample, levels = c("NE-PL7", "Sh-PL4"))

# Save integrated Seurat object
saveRDS(combined, file = file.path(output_dir, "lab_data_integrated_seurat.rds"))

# Basic visualization plots
p1 <- DimPlot(combined, reduction = "umap", group.by = "sample", pt.size = 0.5) + ggtitle("UMAP by Sample")
p2 <- DimPlot(combined, reduction = "umap", label = TRUE, pt.size = 0.5) + ggtitle("UMAP by Cluster")
ggsave(filename = file.path(plots_dir, "lab_data_umap_sample.png"), plot = p1, width = 8, height = 6)
ggsave(filename = file.path(plots_dir, "lab_data_umap_clusters.png"), plot = p2, width = 8, height = 6)

# Find cluster markers for annotation
DefaultAssay(combined) <- "SCT"
# FIXED: Required step prior to running differential expression on an SCT-integrated object
combined <- PrepSCTFindMarkers(combined)

cluster_markers <- FindAllMarkers(combined, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
cluster_markers %>% group_by(cluster) %>% slice_max(avg_log2FC, n = 10) -> top_cluster_markers
write.csv(cluster_markers, file = file.path(output_dir, "lab_data_cluster_markers.csv"), row.names = FALSE)
write.csv(top_cluster_markers, file = file.path(output_dir, "lab_data_top_cluster_markers.csv"), row.names = FALSE)

# Annotate clusters by their top marker genes
cluster_annotation <- top_cluster_markers %>%
    group_by(cluster) %>%
    summarize(top_markers = paste(unique(gene)[1:5], collapse = ", "), .groups = "drop")
write.csv(cluster_annotation, file = file.path(output_dir, "lab_data_cluster_annotation_by_markers.csv"), row.names = FALSE)

# Differential testing between NE-PL7 and Sh-PL4
Idents(combined) <- combined$sample
sample_diff <- FindMarkers(combined, ident.1 = "NE-PL7", ident.2 = "Sh-PL4", min.pct = 0.1, logfc.threshold = 0.25, test.use = "wilcox")

sample_diff %>%
    tibble::rownames_to_column(var = "gene") %>%
    arrange(p_val_adj, desc(avg_log2FC)) -> sample_diff_df
write.csv(sample_diff_df, file = file.path(output_dir, "NE-PL7_vs_Sh-PL4_diffexpr.csv"), row.names = FALSE)

significant_genes <- sample_diff_df %>% filter(p_val_adj < 0.05)
write.csv(significant_genes, file = file.path(output_dir, "NE-PL7_vs_Sh-PL4_significant_genes.csv"), row.names = FALSE)

# Run GO enrichment on significant gene set
if (nrow(significant_genes) > 0) {
    entrez_map <- bitr(significant_genes$gene, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
    if (nrow(entrez_map) > 0) {
        ego <- enrichGO(
            gene = entrez_map$ENTREZID,
            OrgDb = org.Hs.eg.db,
            keyType = "ENTREZID",
            ont = "BP",
            pAdjustMethod = "BH",
            pvalueCutoff = 0.05,
            qvalueCutoff = 0.05,
            readable = TRUE
        )

        if (nrow(as.data.frame(ego)) > 0) {
            write.csv(as.data.frame(ego), file = file.path(output_dir, "NE-PL7_vs_Sh-PL4_GO_enrichment.csv"), row.names = FALSE)
            ggsave(filename = file.path(plots_dir, "NE-PL7_vs_Sh-PL4_GO_dotplot.png"), plot = dotplot(ego, showCategory = 20) + ggtitle("GO Enrichment for NE-PL7 vs Sh-PL4"), width = 10, height = 7)
            ggsave(filename = file.path(plots_dir, "NE-PL7_vs_Sh-PL4_GO_cnetplot.png"), plot = cnetplot(ego, showCategory = 10, foldChange = NULL) + ggtitle("GO Cnetplot"), width = 10, height = 8)
        } else {
            message("No significant GO terms identified for the NE-PL7 vs Sh-PL4 gene set.")
        }
    } else {
        message("No gene symbols from the differential set could be mapped to Entrez IDs.")
    }
} else {
    message("No significant genes detected between NEPL7 and ShPL4 at adjusted p < 0.05.")
}

message("Seurat lab_data pipeline finished. Outputs written to: ", output_dir)
