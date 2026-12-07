"""
01_run_initial_qc_filtering.py

This script processes raw Cell Ranger MEX matrices (matrix, features, barcodes) 
for independent technical replicates. It applies standard quality control filters 
(mitochondrial fraction, minimum genes/cells), secures the raw UMI counts in a 
separate layer, and saves the QC-passed matrices for downstream analysis.

Repository: [https://github.com/bhavik299/flex-ocm-snrnaseq-pilot2]
(https://github.com/bhavik299/flex-ocm-snrnaseq-pilot2)
"""

import os
import scanpy as sc

# =============================================================================
# 1. SETUP & CONFIGURATION
# =============================================================================
sc.settings.verbosity = 3

# Define relative paths pointing to the FOLDERS containing the 3 MEX files
DATA_PATHS = {
    'N1': "data/raw/N1_matrix/",
    'N2': "data/raw/N2_matrix/"
}

SAVE_DIR = "data/processed"
os.makedirs(SAVE_DIR, exist_ok=True)

# Quality Control Thresholds
MIN_GENES = 200
MIN_CELLS = 3
MAX_MT_PCT = 5.0

# Optional: Genes to spot-check for maximum raw UMI capture
GENES_TO_CHECK = ['MAP2', 'PRPH']

# =============================================================================
# 2. PROCESSING PIPELINE
# =============================================================================
def main():
    for sample_name, folder_path in DATA_PATHS.items():
        print(f"\n{'='*50}")
        print(f" PROCESSING SAMPLE: {sample_name}")
        print(f"{'='*50}")
        
        # --- 1. LOAD DATA ---
        print(f"Loading MEX data from: {folder_path}")
        try:
            # sc.read_10x_mtx looks for the matrix.mtx, barcodes.tsv, and features.tsv inside the folder
            adata = sc.read_10x_mtx(folder_path, var_names='gene_symbols', cache=False)
        except FileNotFoundError:
            print(f"Error: Could not find MEX files in {folder_path}")
            continue

        adata.var_names_make_unique()
        adata.obs['Sample'] = sample_name
        print(f"Initial raw cells loaded for {sample_name}: {adata.n_obs}")

        # --- 2. CALCULATE QC METRICS ---
        print("\nCalculating QC metrics...")
        adata.var['mt'] = adata.var_names.str.startswith('MT-') 
        sc.pp.calculate_qc_metrics(adata, qc_vars=['mt'], percent_top=None, log1p=False, inplace=True)

        # --- 3. FILTERING WITH DIAGNOSTICS ---
        print("\n--- Applying Filters ---")
        
        cells_before = adata.n_obs
        sc.pp.filter_cells(adata, min_genes=MIN_GENES)
        print(f"Cells remaining after min_genes >= {MIN_GENES}: {adata.n_obs} (Lost: {cells_before - adata.n_obs})")
        
        sc.pp.filter_genes(adata, min_cells=MIN_CELLS)
        
        cells_before = adata.n_obs
        adata = adata[adata.obs.pct_counts_mt < MAX_MT_PCT, :].copy()
        print(f"Cells remaining after pct_counts_mt < {MAX_MT_PCT}%: {adata.n_obs} (Lost: {cells_before - adata.n_obs})")
        
        if adata.n_obs < 1000:
            print(f"WARNING: {sample_name} has very few cells left. Consider adjusting the MAX_MT_PCT threshold.")

        # --- 4. SECURE THE RAW COUNTS ---
        print("\nSecuring raw counts in adata.layers['counts']...")
        adata.layers['counts'] = adata.X.copy() 

        # --- 5. CHECK GENES OF INTEREST ---
        print(f"\n=== EXACT TRANSCRIPT COUNTS (Raw UMIs) FOR {sample_name} ===")
        for gene in GENES_TO_CHECK:
            if gene in adata.var_names:
                max_umi = adata[:, gene].X.max()
                print(f"Max raw UMI count for {gene} in {sample_name}: {max_umi}")
            else:
                print(f"{gene} not found in {sample_name}.")

        # --- 6. SAVE CHECKPOINT ---
        save_path = os.path.join(SAVE_DIR, f"hSCA_{sample_name}_Only_QC_Raw.h5ad")
        adata.write(save_path)
        print(f"\nSaved secure raw {sample_name} checkpoint to: {save_path}")

if __name__ == "__main__":
    main()