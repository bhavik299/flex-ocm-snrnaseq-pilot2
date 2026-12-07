"""
03_assign_demultiplexing_metadata.py

This script maps Cell Ranger multiplexing assignments (from cells_per_tag.json) 
to a pre-filtered Scanpy single-nucleus RNA-seq atlas (.h5ad). It aligns the 
barcodes using batch suffixes and appends the correct biological identities 
based on the custom oligo tag mapping.

Repository: [https://github.com/bhavik299/flex-ocm-snrnaseq-pilot2]
(https://github.com/bhavik299/flex-ocm-snrnaseq-pilot2)
"""

import json
import scanpy as sc
import pandas as pd

# =============================================================================
# 1. SETUP & CONFIGURATION
# =============================================================================
# Update these paths relative to your local repository structure
INPUT_H5AD_PATH = "data/processed/hSCA_Combined_QC_Analyzed.h5ad"
OUTPUT_H5AD_PATH = "data/processed/hSCA_Final_Biological_Atlas_Restored.h5ad"

N1_JSON_PATH = "data/raw/N1_cells_per_tag.json"
N2_JSON_PATH = "data/raw/N2_cells_per_tag.json"

# Define the mapping of Cell Ranger output tags to biological model names
TAG_TO_NAME = {
    'OB1': 'hSCA06 Normal',
    'OB2': 'CM14t',
    'OB3': 'hSCA06 Hypo',
    'OB4': 'hPSCA02',
    'Unassigned': 'Unassigned',
    'Multiplet': 'Multiplet'
}

# =============================================================================
# 2. LOAD & FORMAT LOOKUP TABLES
# =============================================================================
def build_lookup(json_path, suffix):
    """
    Parses a Cell Ranger cells_per_tag.json file and appends a batch suffix
    to the barcodes to match Scanpy's concatenated index format.
    """
    with open(json_path) as f:
        data = json.load(f)
    
    lookup = {}
    for tag, bclist in data.items():
        if isinstance(bclist, list):
            for bc in bclist:
                # Format: "Barcode-1" -> "Barcode-1-N1"
                formatted_bc = f"{bc.strip()}-{suffix}"
                lookup[formatted_bc] = tag
    return lookup

def main():
    print("Loading pristine atlas...")
    try:
        adata = sc.read_h5ad(INPUT_H5AD_PATH)
        print(f"Atlas loaded successfully: {adata.n_obs:,} cells.")
    except FileNotFoundError:
        print(f"Error: Could not find input file at {INPUT_H5AD_PATH}")
        return

    print("\nBuilding lookup dictionaries with suffix alignment...")
    try:
        n1_lookup = build_lookup(N1_JSON_PATH, "N1")
        n2_lookup = build_lookup(N2_JSON_PATH, "N2")
    except FileNotFoundError as e:
        print(f"Error loading JSON file: {e}")
        return

    # Combine technical replicates into one master dictionary
    full_lookup = {**n1_lookup, **n2_lookup}

    # =============================================================================
    # 3. APPLY ASSIGNMENTS
    # =============================================================================
    print("Mapping biological samples to cells...")
    
    # Map raw tags (OB1, OB2, etc.) to barcodes
    adata.obs['Assignment'] = adata.obs_names.map(full_lookup).fillna('Unassigned')

    # Translate raw tags to biological names
    adata.obs['Biological_Sample'] = adata.obs['Assignment'].map(TAG_TO_NAME).fillna('Unassigned')

    # =============================================================================
    # 4. VERIFY AND SAVE
    # =============================================================================
    print("\n" + "="*50)
    print("FINAL RESTORED BREAKDOWN")
    print("="*50)
    
    # Group by 'Sample' (N1/N2) and 'Biological_Sample'
    summary = adata.obs.groupby(['Sample', 'Biological_Sample'], observed=True).size().unstack(fill_value=0)
    print(summary)

    # Calculate mapping success rate for N1
    n1_total = (adata.obs['Sample'] == 'N1').sum()
    n1_mapped = ((adata.obs['Sample'] == 'N1') & (adata.obs['Biological_Sample'] != 'Unassigned')).sum()
    print(f"\nN1 Mapping Success: {n1_mapped:,} / {n1_total:,} ({n1_mapped/n1_total:.1%})")

    # Save output
    print(f"\nSaving fully restored atlas to: {OUTPUT_H5AD_PATH}")
    adata.write(OUTPUT_H5AD_PATH)
    print("SUCCESS: Data fully rescued and saved.")

if __name__ == "__main__":
    main()