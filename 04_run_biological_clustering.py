"""
04_run_biological_clustering.py

This script processes the merged and demultiplexed snRNA-seq atlas. It applies 
strict biological quality control filters, performs normalization, highly variable 
gene selection, dimensionality reduction (PCA, UMAP), and unsupervised Leiden 
clustering to define distinct biological populations.

Repository: [https://github.com/bhavik299/flex-ocm-snrnaseq-pilot2]
(https://github.com/bhavik299/flex-ocm-snrnaseq-pilot2)
"""

import os
import warnings
import numpy as np
import scanpy as sc
import scipy.sparse as sparse

warnings.filterwarnings("ignore")

# =============================================================================
# 1. SETUP & CONFIGURATION
# =============================================================================
INPUT_H5AD_PATH = "data/processed/hSCA_Final_Biological_Atlas_Restored.h5ad"
SAVE_DIR = "data/processed"

os.makedirs(SAVE_DIR, exist_ok=True)

# Dataset Column Definitions
BIO_SAMPLE_COL = "Biological_Sample"
REPLICATE_COL = "Sample"

# Target biological samples to retain
SAMPLE_ORDER = ["CM14t", "hSCA06 Normal", "hSCA06 Hypo", "hPSCA02"]

# Quality Control Thresholds
QC_MIN_GENES = 500
QC_MIN_UMIS = 1000
QC_MAX_GENES = 10000
QC_MAX_MT = 5.0

# Clustering Hyperparameters
HVG_N_TOP = 3000
PCA_N_COMPS = 50
NEIGHBORS_N = 15
LEIDEN_RES = 0.8
RNG_SEED = 0

# =============================================================================
# 2. MAIN WORKFLOW
# =============================================================================
def main():
    print("\n--- 1. LOADING RESTORED ATLAS ---")
    try:
        adata = sc.read_h5ad(INPUT_H5AD_PATH)
    except FileNotFoundError:
        print(f"Error: {INPUT_H5AD_PATH} not found. Run previous scripts first.")
        return

    # Recover raw integer UMI counts (prioritize layers['counts'] over log-normalized adata.raw)
    if "counts" in adata.layers:
        print("Recovering raw integer counts from adata.layers['counts']...")
        adata.X = adata.layers["counts"].copy()
    elif adata.raw is not None:
        print("Recovering counts from adata.raw...")
        raw_adata = adata.raw.to_adata()
        raw_adata.obs = adata.obs.copy()
        adata = raw_adata

    # Ensure strictly integers
    if sparse.issparse(adata.X):
        adata.X.data = np.round(adata.X.data)
    else:
        adata.X = np.round(adata.X)

    # Restrict to target biological samples
    samples_present = [s for s in SAMPLE_ORDER if s in adata.obs[BIO_SAMPLE_COL].astype(str).unique()]
    adata = adata[adata.obs[BIO_SAMPLE_COL].isin(samples_present)].copy()
    print(f"Biological samples retained: {samples_present}")

    # Calculate QC metrics if missing
    if "total_counts" not in adata.obs.columns:
        adata.obs["total_counts"] = np.asarray(adata.X.sum(axis=1)).flatten()
    if "n_genes_by_counts" not in adata.obs.columns:
        adata.obs["n_genes_by_counts"] = np.asarray((adata.X > 0).sum(axis=1)).flatten()
    if "pct_counts_mt" not in adata.obs.columns:
        adata.var["mt"] = adata.var_names.str.upper().str.startswith("MT-")
        sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)

    print("\n--- 2. APPLYING QC FILTERS ---")
    initial = adata.n_obs
    keep = (
        (adata.obs["n_genes_by_counts"] >= QC_MIN_GENES) & 
        (adata.obs["n_genes_by_counts"] <= QC_MAX_GENES) & 
        (adata.obs["total_counts"] >= QC_MIN_UMIS) & 
        (adata.obs["pct_counts_mt"] < QC_MAX_MT)
    )
    adata = adata[keep].copy()
    print(f"Kept: {adata.n_obs:,} / {initial:,} cells ({100 * adata.n_obs / initial:.1f}%)")

    print("\n--- 3. CLUSTERING PIPELINE ---")
    # Preserve raw counts in a layer and .raw attribute for downstream tools
    adata.layers["counts"] = adata.X.copy()
    adata.raw = adata.copy()

    print("Normalizing and log-transforming...")
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    
    print(f"Selecting top {HVG_N_TOP} highly variable genes...")
    sc.pp.highly_variable_genes(adata, n_top_genes=HVG_N_TOP, flavor="seurat_v3", layer="counts")
    
    print("Scaling data...")
    sc.pp.scale(adata, max_value=10)
    
    print(f"Running PCA (n_comps = {PCA_N_COMPS})...")
    sc.tl.pca(adata, n_comps=PCA_N_COMPS, random_state=RNG_SEED)
    
    print(f"Computing neighbor graph (k = {NEIGHBORS_N})...")
    sc.pp.neighbors(adata, n_neighbors=NEIGHBORS_N, n_pcs=PCA_N_COMPS, random_state=RNG_SEED)
    
    print("Running UMAP...")
    sc.tl.umap(adata, random_state=RNG_SEED)
    
    print(f"Running Leiden clustering (resolution = {LEIDEN_RES})...")
    sc.tl.leiden(adata, resolution=LEIDEN_RES, random_state=RNG_SEED, flavor="igraph", n_iterations=2, directed=False)

    n_clusters = adata.obs["leiden"].nunique()
    print(f"Detected {n_clusters} distinct Leiden clusters.")

    # ---------------------------------------------------------
    # SAVE OUTPUT
    # ---------------------------------------------------------
    print("\n--- 4. SAVING RESULTS ---")
    clustered_path = os.path.join(SAVE_DIR, "hSCA_N1N2_Combined_Clustered.h5ad")
    adata.write(clustered_path)
    print(f"SUCCESS: Clustered atlas saved to {clustered_path}")

if __name__ == "__main__":
    main()