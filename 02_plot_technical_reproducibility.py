"""
02_plot_technical_reproducibility.py

This script concatenates the QC-passed matrices for technical replicates, 
performs linear and non-linear dimensionality reduction (PCA, UMAP) without 
batch integration, and generates a multi-panel figure demonstrating technical 
reproducibility and macroscopic lineage parity.

Repository: [https://github.com/bhavik299/flex-ocm-snrnaseq-pilot2]
(https://github.com/bhavik299/flex-ocm-snrnaseq-pilot2)
"""

import os
import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import pearsonr

# =============================================================================
# 1. SETUP & CONFIGURATION
# =============================================================================
sc.settings.verbosity = 0

# Directory paths
INPUT_DIR = "data/processed"
PLOT_DIR = "results/figures"
os.makedirs(PLOT_DIR, exist_ok=True)

# Aesthetics
plt.rcParams.update({
    'font.size': 12, 'axes.titlesize': 14, 'axes.labelsize': 12,
    'xtick.labelsize': 10, 'ytick.labelsize': 10,
    'figure.dpi': 300, 'savefig.dpi': 300, 'savefig.bbox': 'tight',
    'pdf.fonttype': 42
})
PALETTE = {'N1': '#1f77b4', 'N2': '#ff7f0e'} 

# Clustering & Target config
TARGET_CLUSTER = '0'
LEIDEN_RESOLUTION = 0.5

# =============================================================================
# 2. MAIN WORKFLOW
# =============================================================================
def main():
    print("Loading QC'd data...")
    try:
        adata_n1 = sc.read_h5ad(os.path.join(INPUT_DIR, "hSCA_N1_Only_QC_Raw.h5ad"))
        adata_n2 = sc.read_h5ad(os.path.join(INPUT_DIR, "hSCA_N2_Only_QC_Raw.h5ad"))
    except FileNotFoundError as e:
        print(f"Error loading files. Ensure script 01 was run first. Details: {e}")
        return

    adata_n1.obs_names_make_unique()
    adata_n2.obs_names_make_unique()

    # Ensure raw counts are utilized
    adata_n1.X = adata_n1.layers['counts'].copy()
    adata_n2.X = adata_n2.layers['counts'].copy()

    # Find shared genes to avoid dimension errors during concatenation
    shared_genes = np.intersect1d(adata_n1.var_names, adata_n2.var_names)
    adata_n1 = adata_n1[:, shared_genes].copy()
    adata_n2 = adata_n2[:, shared_genes].copy()

    # Concatenate
    adata = sc.concat({'N1': adata_n1, 'N2': adata_n2}, label='Sample', index_unique='-')
    adata.layers['counts'] = adata.X.copy()

    # --- 3. PRE-PROCESSING (STRICTLY NO INTEGRATION) ---
    print("Running PCA, UMAP, and Clustering (No Integration)...")
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, min_mean=0.0125, max_mean=3, min_disp=0.5)

    # Save normalized state
    adata.raw = adata 

    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, svd_solver='arpack', random_state=0)
    sc.pp.neighbors(adata, n_neighbors=10, n_pcs=30, random_state=0)
    sc.tl.umap(adata, random_state=0)

    # Cluster the cells
    sc.tl.leiden(adata, resolution=LEIDEN_RESOLUTION, key_added='leiden', random_state=0)

    # --- 4. BUILD THE MULTI-PANEL FIGURE ---
    print("Generating Plots...")
    fig = plt.figure(figsize=(18, 6))
    gs = fig.add_gridspec(1, 3, width_ratios=[1, 1.2, 1.2])

    # PANEL A: Unintegrated UMAP Intermingling
    ax1 = fig.add_subplot(gs[0])
    sc.pl.umap(
        adata, color='Sample', ax=ax1, show=False, 
        palette=PALETTE, title='Unintegrated Co-embedding\n(Checking for Batch Effects)'
    )
    for collection in ax1.collections:
        collection.set_alpha(0.6)

    # PANEL B: Cell Type Composition (% of Sample)
    ax2 = fig.add_subplot(gs[1])
    counts = pd.crosstab(adata.obs['leiden'], adata.obs['Sample'])
    props = counts.div(counts.sum(axis=0), axis=1) * 100
    props.plot(kind='bar', ax=ax2, color=[PALETTE['N1'], PALETTE['N2']], width=0.8)
    
    ax2.set_title('Cell Type Composition Consistency\n(% of Total Cells per Cluster)')
    ax2.set_ylabel('% of Sample Total')
    ax2.set_xlabel('Leiden Cluster')
    ax2.tick_params(axis='x', rotation=0)
    ax2.grid(axis='y', linestyle='--', alpha=0.7)
    ax2.legend(title='Sample')

    # PANEL C: Sub-population Correlation
    ax3 = fig.add_subplot(gs[2])
    cells_n1 = adata.obs[(adata.obs['Sample'] == 'N1') & (adata.obs['leiden'] == TARGET_CLUSTER)].index
    cells_n2 = adata.obs[(adata.obs['Sample'] == 'N2') & (adata.obs['leiden'] == TARGET_CLUSTER)].index

    # Sum the RAW COUNTS for only these cells
    pb_n1 = np.ravel(adata[cells_n1].layers['counts'].sum(axis=0))
    pb_n2 = np.ravel(adata[cells_n2].layers['counts'].sum(axis=0))

    # Filter zero-expression genes and log transform
    mask = (pb_n1 > 0) | (pb_n2 > 0)
    pb_n1_log = np.log1p(pb_n1[mask])
    pb_n2_log = np.log1p(pb_n2[mask])

    # Pearson Correlation
    r, p_val = pearsonr(pb_n1_log, pb_n2_log)

    hb = ax3.hexbin(
        pb_n1_log, pb_n2_log, gridsize=50, cmap='viridis', mincnt=1, bins='log'
    )
    ax3.plot(
        [0, max(pb_n1_log.max(), pb_n2_log.max())], 
        [0, max(pb_n1_log.max(), pb_n2_log.max())], 
        color='red', linestyle='--', linewidth=1.5
    )

    ax3.set_xlabel('N1 Log1p(Summed UMIs)')
    ax3.set_ylabel('N2 Log1p(Summed UMIs)')
    ax3.set_title(f'Micro-Level Transcriptomic Correlation\n(Only Cells in Cluster {TARGET_CLUSTER})')

    ax3.text(
        0.05, 0.95, f'Pearson $r = {r:.3f}$', 
        transform=ax3.transAxes, fontsize=12, 
        verticalalignment='top', bbox=dict(boxstyle='round', facecolor='white', alpha=0.9)
    )

    cb = fig.colorbar(hb, ax=ax3, label='Log(Count of Genes)')

    # --- 5. SAVE AND DISPLAY ---
    plt.tight_layout()
    pdf_path = os.path.join(PLOT_DIR, 'Advanced_Technical_Reproducibility.pdf')
    plt.savefig(pdf_path, format='pdf')
    plt.savefig(pdf_path.replace('.pdf', '.png'))
    print(f"\nPlots saved successfully to: {PLOT_DIR}")
    
    out_h5ad = os.path.join(INPUT_DIR, 'hSCA_Combined_QC_Analyzed.h5ad')
    adata.write(out_h5ad)
    print(f"Saved combined object to: {out_h5ad}")

if __name__ == "__main__":
    main()