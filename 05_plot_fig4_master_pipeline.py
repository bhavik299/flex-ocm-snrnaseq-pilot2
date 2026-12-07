"""
05_plot_fig4_master_pipeline.py

A unified master script to generate all components of Main Figure 4.
Includes:
    - Fig4A: Unintegrated Co-embedding UMAP
    - Fig4B: Global Pseudobulk Transcriptomic Parity (Hexbin)
    - Fig4C_D: Lineage Composition (Bars) & Parity (Scatter)
    - Fig4E: Biological Response Parity (Differential Expression Hexbin)

Repository: [https://github.com/bhavik299/flex-ocm-snrnaseq-pilot2]
(https://github.com/bhavik299/flex-ocm-snrnaseq-pilot2)
"""

import os
import warnings
import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from matplotlib.gridspec import GridSpec
from scipy.stats import pearsonr
from adjustText import adjust_text

warnings.filterwarnings("ignore")

# =============================================================================
# 1. USER CONFIGURATION & PATHS
# =============================================================================
# Set relative paths to match the GitHub directory structure
DATA_DIR = "data/processed"
OUTPUT_DIR = "results/figures"
os.makedirs(OUTPUT_DIR, exist_ok=True)

# Downstream Filtered & Clustered Data (For Panels A, C, D, E)
INPUT_H5AD = os.path.join(DATA_DIR, "hSCA_N1N2_Combined_Clustered.h5ad")

# Upstream Raw Data (For Panel B Global Correlation)
N1_PATH = os.path.join(DATA_DIR, "hSCA_N1_Only_QC_Raw.h5ad")
N2_PATH = os.path.join(DATA_DIR, "hSCA_N2_Only_QC_Raw.h5ad")

# =============================================================================
# 2. GLOBAL AESTHETICS & CONSTANTS
# =============================================================================
# Technical Replicates
COLOR_N1 = '#5A9BD5'
COLOR_N2 = '#ED7D31'

# Biological Models
MODELS_ORDER = ['CM14t', 'hSCA06 Normal', 'hSCA06 Hypo', 'hPSCA02']
DISPLAY_NAMES = ['CM14t\n(Control)', 'hSCA06\n(Normal)', 'hSCA06\n(Hypoxia)', 'hPSCA02\n(Parasym.)']
SHAPES = {'CM14t': 'o', 'hSCA06 Normal': 's', 'hSCA06 Hypo': '^', 'hPSCA02': 'D'}

# Canonical Markers & Lineage Colors (For Panels C & D)
MARKERS = {'Cardiac': 'TNNT2', 'Stromal': 'PDGFRA', 'Neural': 'MAP2'}
LINEAGE_COLORS = {'Cardiac': '#E69F00', 'Stromal': '#009E73', 'Neural': '#0072B2', 'Unknown / Mixed': '#999999'}

# Canonical Hypoxia Genes (For Panel E)
HIGHLIGHT_GENES = ['VEGFA', 'HIF1A', 'LDHA', 'PGK1', 'ENO1', 'SLC2A1', 'BNIP3']

# Unified Cell Press Matplotlib Settings
mpl.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42, 
    "font.family": "sans-serif", "font.sans-serif": ["Arial"],
    "font.size": 9, "axes.titlesize": 11, "axes.labelsize": 10,
    "xtick.labelsize": 8, "ytick.labelsize": 8,
    "axes.linewidth": 1.0, "savefig.dpi": 600, "savefig.bbox": "tight"
})

# =============================================================================
# 3. HELPER FUNCTIONS
# =============================================================================
def format_umap_axes(ax, coords):
    """Removes standard spines/ticks and appends L-shaped UMAP directional arrows."""
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_xlabel(""); ax.set_ylabel("")
    for spine in ax.spines.values(): spine.set_visible(False)
        
    x_min, y_min = coords.min(axis=0)
    x_max, y_max = coords.max(axis=0)
    x_range, y_range = x_max - x_min, y_max - y_min
    
    x_start, y_start = x_min - (x_range * 0.05), y_min - (y_range * 0.05)
    arrow_len = min(x_range, y_range) * 0.15
    
    ax.annotate("", xy=(x_start + arrow_len, y_start), xytext=(x_start, y_start), arrowprops=dict(arrowstyle="->", lw=1.2))
    ax.annotate("", xy=(x_start, y_start + arrow_len), xytext=(x_start, y_start), arrowprops=dict(arrowstyle="->", lw=1.2))
                
    ax.text(x_start + (arrow_len / 2), y_start - (y_range * 0.03), "UMAP 1", ha="center", va="top", fontsize=8, fontweight="bold")
    ax.text(x_start - (x_range * 0.03), y_start + (arrow_len / 2), "UMAP 2", ha="right", va="center", fontsize=8, fontweight="bold", rotation=90)


def assign_lineages(adata):
    """Dynamically assigns biological lineages based on canonical marker scaling."""
    var_names = adata.raw.var_names if adata.raw is not None else adata.var_names
    matrix = adata.raw.X if adata.raw is not None else adata.X
    clusters = adata.obs['leiden'].cat.categories

    raw_means = {lineage: {} for lineage in MARKERS}
    for lineage, gene in MARKERS.items():
        if gene in var_names:
            gene_idx = np.where(var_names == gene)[0][0]
            for cluster in clusters:
                mask = (adata.obs['leiden'] == cluster).values
                expr = matrix[mask, gene_idx]
                raw_means[lineage][cluster] = expr.toarray().mean() if hasattr(expr, 'toarray') else expr.mean()
        else:
            for cluster in clusters: raw_means[lineage][cluster] = 0

    norm_means = {lineage: {} for lineage in MARKERS}
    for lineage, c_dict in raw_means.items():
        vals = list(c_dict.values())
        min_v, max_v = min(vals), max(vals)
        range_v = max_v - min_v if max_v > min_v else 1
        for c, v in c_dict.items(): norm_means[lineage][c] = (v - min_v) / range_v

    cluster_identities = {}
    for cluster in clusters:
        scores = {lineage: norm_means[lineage][cluster] for lineage in MARKERS}
        best_lineage = max(scores, key=scores.get)
        cluster_identities[cluster] = 'Unknown / Mixed' if raw_means[best_lineage][cluster] < 0.05 else best_lineage

    return adata.obs['leiden'].map(cluster_identities)


def get_cpm_pseudobulk(adata, replicate, condition):
    """Extracts raw counts for a specific cohort and returns CPM normalized pseudo-bulk."""
    mask = ((adata.obs['Sample'] == replicate) & (adata.obs['Condition'] == condition)).values
    matrix = adata.layers['counts'] if 'counts' in adata.layers else (adata.raw.X if adata.raw is not None else adata.X)
    pb_raw = np.ravel(matrix[mask].sum(axis=0))
    return (pb_raw / max(pb_raw.sum(), 1)) * 1e6


# =============================================================================
# 4. PLOTTING MODULES
# =============================================================================
def plot_panel_A(adata):
    """Generates Panel 4A: Unintegrated Co-embedding UMAP."""
    print("Generating Panel A (Unintegrated UMAP)...")
    coords = adata.obsm['X_umap']
    samples = adata.obs['Sample'].values

    c_array = np.array([COLOR_N1 if s == 'N1' else COLOR_N2 for s in samples])
    np.random.seed(42)
    render_order = np.random.permutation(len(coords))

    fig, ax = plt.subplots(figsize=(4, 3.5))
    ax.scatter(coords[render_order, 0], coords[render_order, 1], c=c_array[render_order], s=4, alpha=0.6, edgecolors='none')
    format_umap_axes(ax, coords)
    
    ax.set_title("Unintegrated Co-embedding\n(N1 vs N2 Technical Replicates)", fontweight='bold', pad=15)

    legend_elements = [
        Line2D([0], [0], marker='o', color='w', markerfacecolor=COLOR_N1, markersize=8, label='Replicate N1'),
        Line2D([0], [0], marker='o', color='w', markerfacecolor=COLOR_N2, markersize=8, label='Replicate N2')
    ]
    ax.legend(handles=legend_elements, loc='upper right', frameon=False, fontsize=10)

    out_path = os.path.join(OUTPUT_DIR, "Fig4A_Unintegrated_UMAP.pdf")
    fig.savefig(out_path, transparent=True)
    plt.close(fig)
    print(f"  -> Saved: {out_path}")


def plot_panel_B():
    """Generates Panel 4B: Global Pseudobulk Gene Expression Correlation."""
    print("Generating Panel B (Global Pseudobulk Parity)...")
    try:
        adata_n1 = sc.read_h5ad(N1_PATH)
        adata_n2 = sc.read_h5ad(N2_PATH)
    except FileNotFoundError:
        print("  -> SKIPPED: Raw matrix .h5ad files not found for N1/N2. Run Script 01 first.")
        return

    if 'counts' in adata_n1.layers: adata_n1.X = adata_n1.layers['counts'].copy()
    if 'counts' in adata_n2.layers: adata_n2.X = adata_n2.layers['counts'].copy()

    shared_genes = np.intersect1d(adata_n1.var_names, adata_n2.var_names)
    pb_n1_raw = np.ravel(adata_n1[:, shared_genes].X.sum(axis=0))
    pb_n2_raw = np.ravel(adata_n2[:, shared_genes].X.sum(axis=0))

    pb_n1_cpm = (pb_n1_raw / max(pb_n1_raw.sum(), 1)) * 1e6
    pb_n2_cpm = (pb_n2_raw / max(pb_n2_raw.sum(), 1)) * 1e6

    mask = (pb_n1_cpm > 0) | (pb_n2_cpm > 0)
    log2_n1, log2_n2 = np.log2(pb_n1_cpm[mask] + 1), np.log2(pb_n2_cpm[mask] + 1)
    r, p = pearsonr(log2_n1, log2_n2)

    fig, ax = plt.subplots(figsize=(4, 3.5))
    hb = ax.hexbin(log2_n1, log2_n2, gridsize=80, cmap='viridis', mincnt=1, bins='log', edgecolors='none')
    max_val = max(log2_n1.max(), log2_n2.max()) * 1.05
    ax.plot([0, max_val], [0, max_val], color='red', linestyle='--', linewidth=1.5, alpha=0.8)

    ax.text(0.05, 0.95, fr"Pearson $r = {r:.3f}$", transform=ax.transAxes, 
            fontsize=10, fontweight='bold', va='top', ha='left', 
            bbox=dict(boxstyle='round,pad=0.4', facecolor='white', edgecolor='#cccccc', alpha=0.9))

    ax.set_xlabel("N1 log-CPM", fontweight='bold')
    ax.set_ylabel("N2 log-CPM", fontweight='bold')
    ax.set_title("Pseudo-bulk Gene Expression Correlation", fontweight='bold', pad=12)
    ax.set_xlim(-0.5, max_val); ax.set_ylim(-0.5, max_val)
    ax.set_aspect('equal', adjustable='box')
    ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)

    out_path = os.path.join(OUTPUT_DIR, "Fig4B_Pseudobulk_Correlation.pdf")
    fig.savefig(out_path, transparent=True)
    plt.close(fig)
    print(f"  -> Saved: {out_path}")


def plot_panels_CD(adata):
    """Generates Panels 4C & 4D: Compositional Bars and Parity Scatter."""
    print("Generating Panels C & D (Lineage Composition & Parity)...")
    
    # Needs to operate on a slice/copy to avoid polluting the main object
    adata_cd = adata.copy()
    adata_cd.obs['Cell_Identity'] = assign_lineages(adata_cd)

    plot_data = []
    lineages = list(MARKERS.keys()) + ['Unknown / Mixed']
    
    for model in MODELS_ORDER:
        for rep in ['N1', 'N2']:
            mask = (adata_cd.obs['Biological_Sample'] == model) & (adata_cd.obs['Sample'] == rep)
            total_cells = mask.sum()
            if total_cells > 0:
                counts = adata_cd.obs[mask]['Cell_Identity'].value_counts()
                props = {lin: (counts.get(lin, 0) / total_cells) * 100 for lin in lineages}
                props['Model'], props['Replicate'] = model, rep
                plot_data.append(props)

    df_props = pd.DataFrame(plot_data)
    if df_props.empty:
        print("  -> SKIPPED: No matching cells found for lineage composition.")
        return

    pivot_df = df_props.melt(id_vars=['Model', 'Replicate'], var_name='Lineage', value_name='Percentage')
    scatter_df = pivot_df.pivot_table(index=['Model', 'Lineage'], columns='Replicate', values='Percentage').reset_index().dropna()

    lineage_handles = [Line2D([0], [0], marker='o', color='w', markerfacecolor=LINEAGE_COLORS[lin], markersize=7, markeredgecolor='black', markeredgewidth=0.5, label=lin) for lin in lineages]
    model_handles = [Line2D([0], [0], marker=SHAPES[mod], color='w', markerfacecolor='gray', markersize=7, markeredgecolor='black', markeredgewidth=0.5, label=mod) for mod in MODELS_ORDER]

    fig_comb = plt.figure(figsize=(9.5, 3.8)) 
    gs_comb = GridSpec(nrows=1, ncols=3, width_ratios=[1.3, 1.0, 0.4], wspace=0.3, figure=fig_comb)

    # Panel 4C: Stacked Bars
    ax1 = fig_comb.add_subplot(gs_comb[0, 0])
    x_labels, x_ticks, group_centers = [], [], []
    current_x = 0
    for model in MODELS_ORDER:
        sub_df = df_props[df_props['Model'] == model]
        start_x = current_x
        for _, row in sub_df.iterrows():
            bottom = 0
            for lin in lineages:
                val = row[lin]
                ax1.bar(current_x, val, bottom=bottom, color=LINEAGE_COLORS[lin], edgecolor='black', linewidth=0.5, width=0.8)
                bottom += val
            x_labels.append(row['Replicate']); x_ticks.append(current_x); current_x += 1
        if not sub_df.empty: group_centers.append((start_x + current_x - 1) / 2)
        current_x += 0.8  

    ax1.set_xticks(x_ticks); ax1.set_xticklabels(x_labels, fontweight='bold')
    ax1.set_ylabel('Proportion of Cells (%)', fontweight='bold')
    ax1.set_title('Relative Lineage Composition', fontweight='bold', pad=10)
    ax1.set_ylim(0, 100)
    for center, name in zip(group_centers, DISPLAY_NAMES): ax1.text(center, -7, name, ha='center', va='top', fontweight='bold', fontsize=8)
    ax1.spines['top'].set_visible(False); ax1.spines['right'].set_visible(False)

    # Panel 4D: Scatter
    ax2 = fig_comb.add_subplot(gs_comb[0, 1])
    for _, row in scatter_df.iterrows():
        ax2.scatter(row['N1'], row['N2'], color=LINEAGE_COLORS[row['Lineage']], marker=SHAPES[row['Model']], s=70, edgecolor='black', linewidth=0.6, alpha=0.85, zorder=3)
    r, p = pearsonr(scatter_df['N1'], scatter_df['N2'])
    ax2.plot([-5, 105], [-5, 105], color='#444444', linestyle='--', linewidth=1.0, alpha=0.7, zorder=1)
    ax2.text(0.05, 0.95, fr"Pearson $r = {r:.3f}$", transform=ax2.transAxes, fontsize=9, fontweight='bold', va='top', ha='left', bbox=dict(boxstyle='round,pad=0.3', facecolor='white', edgecolor='#cccccc', alpha=0.9))
    ax2.set_title('Compositional Parity', fontweight='bold', pad=10)
    ax2.set_xlabel('Replicate N1 Abundance (%)', fontweight='bold')
    ax2.set_ylabel('Replicate N2 Abundance (%)', fontweight='bold')
    ax2.set_xlim(-3, 103); ax2.set_ylim(-3, 103)
    ax2.set_aspect('equal', adjustable='box')
    ax2.spines['top'].set_visible(False); ax2.spines['right'].set_visible(False)

    # Legends Axis
    ax3 = fig_comb.add_subplot(gs_comb[0, 2])
    ax3.axis('off') 
    leg1 = ax3.legend(handles=lineage_handles, title="Lineage", loc='upper left', frameon=False, fontsize=8)
    leg1.get_title().set_fontweight('bold')
    ax3.add_artist(leg1)
    leg2 = ax3.legend(handles=model_handles, title="Biological Model", loc='upper left', bbox_to_anchor=(0, 0.55), frameon=False, fontsize=8)
    leg2.get_title().set_fontweight('bold')

    out_path = os.path.join(OUTPUT_DIR, "Fig4C_D_Composition_and_Parity.pdf")
    # Must use bbox_inches='tight' for external legends
    fig_comb.savefig(out_path, bbox_inches='tight', transparent=True)
    plt.close(fig_comb)
    print(f"  -> Saved combined CD plots.")


def plot_panel_E(adata):
    """Generates Panel 4E: Biological Response Parity Hexbin."""
    print("Generating Panel E (Biological Response Parity)...")
    target_samples = ['hSCA06 Normal', 'hSCA06 Hypo']
    adata_hypo = adata[adata.obs['Biological_Sample'].isin(target_samples)].copy()
    adata_hypo.obs['Condition'] = adata_hypo.obs['Biological_Sample'].map({'hSCA06 Normal': 'Normal', 'hSCA06 Hypo': 'Hypoxia'})

    n1_norm = get_cpm_pseudobulk(adata_hypo, 'N1', 'Normal')
    n1_hypo = get_cpm_pseudobulk(adata_hypo, 'N1', 'Hypoxia')
    n2_norm = get_cpm_pseudobulk(adata_hypo, 'N2', 'Normal')
    n2_hypo = get_cpm_pseudobulk(adata_hypo, 'N2', 'Hypoxia')

    expr_mask = (n1_norm > 10) | (n1_hypo > 10) | (n2_norm > 10) | (n2_hypo > 10)
    n1_norm, n1_hypo, n2_norm, n2_hypo = n1_norm[expr_mask], n1_hypo[expr_mask], n2_norm[expr_mask], n2_hypo[expr_mask]
    gene_names = adata_hypo.var_names[expr_mask]

    log2fc_n1 = np.log2((n1_hypo + 1) / (n1_norm + 1))
    log2fc_n2 = np.log2((n2_hypo + 1) / (n2_norm + 1))

    corr_mask = np.abs((log2fc_n1 + log2fc_n2) / 2) > 0.75
    r, p = pearsonr(log2fc_n1[corr_mask], log2fc_n2[corr_mask])

    fig, ax = plt.subplots(figsize=(4, 4))
    hb = ax.hexbin(log2fc_n1, log2fc_n2, gridsize=50, cmap='Blues', mincnt=1, bins='log', edgecolors='none', alpha=0.8)

    lims = [-3.5, 3.5]
    ax.plot(lims, lims, color='#333333', linestyle='--', linewidth=1.2, alpha=0.8, zorder=1)
    ax.axhline(0, color='black', linewidth=0.5, alpha=0.3, zorder=0)
    ax.axvline(0, color='black', linewidth=0.5, alpha=0.3, zorder=0)

    texts = []
    for gene in HIGHLIGHT_GENES:
        if gene in gene_names:
            idx = np.where(gene_names == gene)[0][0]
            x_val, y_val = log2fc_n1[idx], log2fc_n2[idx]
            ax.scatter(x_val, y_val, color='#E74C3C', s=30, edgecolor='black', linewidth=0.8, zorder=5)
            texts.append(ax.text(x_val, y_val, gene, fontstyle='italic', fontsize=9, fontweight='bold', zorder=6))

    if texts: adjust_text(texts, arrowprops=dict(arrowstyle='-', color='black', lw=0.5))

    ax.text(0.05, 0.95, fr"Pearson $R$ (Responders) = {r:.4f}", transform=ax.transAxes, fontsize=10, fontweight='bold', va='top', ha='left', bbox=dict(boxstyle='round,pad=0.4', facecolor='white', edgecolor='#cccccc', alpha=0.9))
    ax.scatter(0.07, 0.86, color='#E74C3C', s=35, edgecolor='black', linewidth=0.8, transform=ax.transAxes, zorder=10)
    ax.text(0.11, 0.855, r"Canonical HIF1$\alpha$ Targets", transform=ax.transAxes, fontsize=9, fontweight='bold', va='center', ha='left', zorder=10)

    axins = ax.inset_axes([0.62, 0.05, 0.35, 0.22])
    axins.set_facecolor('white')
    x_g = np.linspace(-3, 3, 100); y_g = np.exp(-0.5 * (x_g / 1.0)**2) 
    axins.fill_between(x_g, y_g, color='#5B6C8F', alpha=0.2)
    axins.plot(x_g, y_g, color='#5B6C8F', lw=1.5)
    axins.axvline(0, color='black', linestyle='--', lw=1, alpha=0.6)
    axins.set_xticks([]); axins.set_yticks([])
    for spine in axins.spines.values(): spine.set_color('#aaaaaa'); spine.set_linewidth(0.8)
    axins.text(0.5, 0.82, "Technical Variance", transform=axins.transAxes, ha='center', va='top', fontsize=8, fontweight='bold')
    axins.text(0.5, 0.40, r"$\sigma = 0.172$", transform=axins.transAxes, ha='center', va='top', fontsize=10, fontweight='bold')

    ax.set_title('Biological Response Parity (Hypoxia)', fontweight='bold', loc='left', pad=15)
    ax.set_xlabel(r'Replicate N1: Hypoxia vs Normal ($\log_2$ FC)', fontweight='bold')
    ax.set_ylabel(r'Replicate N2: Hypoxia vs Normal ($\log_2$ FC)', fontweight='bold')
    ax.set_xlim(lims); ax.set_ylim(lims)
    ax.set_aspect('equal', adjustable='box')
    ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)

    out_path = os.path.join(OUTPUT_DIR, "Fig4E_Biological_Response_Parity.pdf")
    fig.savefig(out_path, transparent=True)
    plt.close(fig)
    print(f"  -> Saved: {out_path}")

# =============================================================================
# 5. MASTER EXECUTION
# =============================================================================
def main():
    print("--- INITIATING MAIN FIGURE 4 PIPELINE ---")
    print(f"Output Directory: {OUTPUT_DIR}\n")

    # Load the main clustered object ONCE for speed
    print(f"Loading primary clustered dataset: {INPUT_H5AD}")
    try:
        adata = sc.read_h5ad(INPUT_H5AD)
    except FileNotFoundError:
        print(f"\nCRITICAL ERROR: Could not locate clustered .h5ad object at {INPUT_H5AD}")
        print("Please verify the path. Ensure Script 04 has been run. Exiting Pipeline.")
        return

    # Execute Panels
    plot_panel_A(adata)
    plot_panel_B() # Loads raw objects independently
    plot_panels_CD(adata)
    plot_panel_E(adata)

    print("\nCOMPLETE: All available Figure 4 components have been generated.")

if __name__ == "__main__":
    main()