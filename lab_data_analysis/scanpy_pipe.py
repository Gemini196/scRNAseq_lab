from __future__ import annotations

from pathlib import Path
import scanpy as sc
import pandas as pd

sc.set_figure_params(dpi=80, facecolor="white")


def load_lab_sample(matrix_dir: Path, sample_name: str) -> sc.AnnData:
    """Load a 10X matrix directory and tag it with the sample name."""
    if not matrix_dir.exists():
        raise FileNotFoundError(f"Lab data directory not found: {matrix_dir}")

    adata = sc.read_10x_mtx(matrix_dir, var_names="gene_symbols", cache=True)
    adata.var_names_make_unique()
    adata.obs["sample"] = sample_name
    adata.obs_names = [f"{sample_name}_{cell}" for cell in adata.obs_names]
    return adata


def summarize_qc(adata: sc.AnnData) -> pd.DataFrame:
    """Summarize QC metrics by sample for comparison."""
    summary = adata.obs.groupby("sample")[
        ["n_genes_by_counts", "total_counts", "pct_counts_mt"]
    ].agg(["count", "median", "mean", "std"])
    summary.columns = ["_".join(col).strip() for col in summary.columns.values]
    return summary


def main() -> None:
    script_dir = Path(__file__).resolve().parent
    project_root = script_dir.parent
    data_root = project_root / "data" / "lab_data"

    samples = {
        "NE-PL7": data_root / "NE-PL7" / "filtered_feature_bc_matrix",
        "Sh-PL4": data_root / "Sh-PL4" / "filtered_feature_bc_matrix",
    }

    # Load lab samples and concatenate into a single AnnData object
    adatas = [load_lab_sample(path, name) for name, path in samples.items()]
    adata = sc.concat(
        adatas,
        label="sample",
        keys=list(samples.keys()),
        join="outer",
        index_unique=None,
    )
    adata.obs_names_make_unique()

    # Annotate gene categories used for QC
    adata.var["mt"] = adata.var_names.str.upper().str.startswith("MT-")
    adata.var["ribo"] = adata.var_names.str.upper().str.startswith(("RPS", "RPL"))

    sc.pp.calculate_qc_metrics(
        adata,
        qc_vars=["mt", "ribo"],
        inplace=True,
    )

    print("\n=== Raw dataset summary ===")
    print(adata)
    print("\nCell counts by sample:")
    print(adata.obs["sample"].value_counts())

    print("\n=== QC summary by sample ===")
    print(summarize_qc(adata))

    # Remove low-quality cells and lowly expressed genes
    sc.pp.filter_cells(adata, min_genes=200)
    sc.pp.filter_genes(adata, min_cells=3)

    print("\n=== After filtering ===")
    print(adata)
    print("\nCell counts by sample after filtering:")
    print(adata.obs["sample"].value_counts())

    # Normalize, log-transform, and identify highly variable genes
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=2000, batch_key="sample")

    # Dimension reduction and clustering
    sc.tl.pca(adata, svd_solver="arpack")
    sc.pp.neighbors(adata) # nearest neighbor graph based on PCA
    sc.tl.umap(adata) # 2d visualization embedding
    sc.tl.leiden(adata, key_added="leiden", resolution=0.5) #cluster
    print("\n=== Cluster counts by sample ===")
    print(pd.crosstab(adata.obs["leiden"], adata.obs["sample"]))

    # Compare the two samples directly using differential expression
    # e.g "If I randomly pick one cell from Sample A and one cell from Sample B,
    #  is one sample consistently more likely to have higher expression for this gene?"
    sc.tl.rank_genes_groups(
        adata,
        groupby="sample",
        method="wilcoxon",
        pts=True,
    )

    # This retrieves the top 10 genes that are more highly expressed in NE-PL7 compared to Sh-PL4. (FC = control/treatment)
    markers = sc.get.rank_genes_groups_df(adata, group="NE-PL7").head(10)
    print("\nTop markers for NE-PL7 vs Sh-PL4:")
    print(markers[["names", "logfoldchanges", "pvals_adj"]])
    
    # This retrieves the top 10 genes that are more highly expressed in Sh-PL4 compared to NE-PL7.
    markers2 = sc.get.rank_genes_groups_df(adata, group="Sh-PL4").head(10)
    print("\nTop markers for Sh-PL4 vs NE-PL7:")
    print(markers2[["names", "logfoldchanges", "pvals_adj"]])

    # Save comparison tables for review
    out_dir = project_root / "lab_data_analysis" / "output" / "scanpy_pipe"
    out_dir.mkdir(parents=True, exist_ok=True)
    summary_file = out_dir / "lab_data_qc_summary.csv"
    markers_file = out_dir / "lab_data_rank_genes.csv"

    summarize_qc(adata).to_csv(summary_file)

    group_names = list(adata.uns["rank_genes_groups"]["names"].dtype.names)
    marker_frames = []
    for group in group_names:
        df = sc.get.rank_genes_groups_df(adata, group=group)
        df["group"] = group
        marker_frames.append(df)
    pd.concat(marker_frames, ignore_index=True).to_csv(
        markers_file,
        index=False,
        float_format="%.5f", # pval 5 number precision
    )

    print(f"\nSaved QC summary to: {summary_file}")
    print(f"Saved ranked marker genes to: {markers_file}")


if __name__ == "__main__":
    main()
