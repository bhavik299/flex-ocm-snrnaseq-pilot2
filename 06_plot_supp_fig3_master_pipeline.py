"""
06_plot_supp_fig3_master_pipeline.py

A unified master script to generate all panels of Supplementary Figure S3
(Pilot 2: Nuclei isolation, library quality control, and per-nucleus metrics
for automated 5' OCM technical replicates N1 and N2, related to Figure 4).

Outputs:
    - FigS3_Master_Legend.pdf    : Horizontal biological model legend
    - FigS3_AB_Nuclei_QC.pdf     : Panels A & B (Total nuclei yield & lysis efficiency)
    - FigS3C_Library_QC.pdf      : Panel C (Fragment size & total library mass)
    - FigS3D_Barcode_Rank.pdf    : Panel D (Gene-based barcode-rank plot; >= 500 genes)
    - FigS3_EF_Violins.pdf       : Panels E & F (Genes & UMIs per retained nucleus; n = 15,657)
    - FigS3_GHI_Scatters.pdf     : Panels G-I (Per-model recovery, median genes, median UMIs)
    - FigS3_Diagnostic_MA_Plot.pdf : Diagnostic MA plot for replicate-to-replicate variance (sigma)

Repository: [https://github.com/bhavik299/flex-ocm-snrnaseq-pilot2]
(https://github.com/bhavik299/flex-ocm-snrnaseq-pilot2)
"""

import os
import warnings
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sparse
import seaborn as sns
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.lines import Line2D
from scipy.stats import pearsonr

warnings.filterwarnings("ignore")

# =============================================================================
# 1. USER CONFIGURATION & RELATIVE PATHS
# =============================================================================
RAW_DIR = "data/raw"
DATA_DIR = "data/processed"
OUTPUT_DIR = "results/figures/supplements"
os.makedirs(OUTPUT_DIR, exist_ok=True)

# Downstream Filtered & Clustered Data (15,657 retained nuclei: 7,622 N1; 8,035 N2)
H5AD_COMBINED = os.path.join(DATA_DIR, "hSCA_N1N2_Combined_Clustered.h5ad")

# Upstream Initial QC Checkpoints (Optional diagnostic MA plot)
H5AD_N1_QC = os.path.join(DATA_DIR, "hSCA_N1_Only_QC_Raw.h5ad")
H5AD_N2_QC = os.path.join(DATA_DIR, "hSCA_N2_Only_QC_Raw.h5ad")

# Biological Cutoff
CUSTOM_GENE_CUTOFF = 500

# =============================================================================
# 2. GLOBAL AESTHETICS & CONSTANTS
# =============================================================================
MODEL_COLORS = {
    'CM14t': '#7F8C8D',         # Grey
    'hSCA06 Normal': '#3498DB', # Blue
    'hSCA06 Hypo': '#E74C3C',   # Red
    'hPSCA02': '#9B59B6'        # Purple
}
MODELS_ORDER = ['CM14t', 'hSCA06 Normal', 'hSCA06 Hypo', 'hPSCA02']

REP_COLORS_HEX = {'N1': '#2980b9', 'N2': '#d35400'}
REP_COLORS_LIST = ['#2980b9', '#d35400']

mpl.rcParams.update({
    'pdf.fonttype': 42, 'ps.fonttype': 42,
    'font.family': 'sans-serif', 'font.sans-serif': ['Arial'],
    'axes.linewidth': 1.5, 'xtick.major.width': 1.5, 'ytick.major.width': 1.5,
    'axes.labelweight': 'bold', 'axes.titleweight': 'bold',
    'savefig.dpi': 600, 'savefig.bbox': 'tight'
})
sns.set_style("ticks")


# =============================================================================
# 3. DATA LOADING HELPERS
# =============================================================================
def load_raw_matrix(replicate):
    """Loads Cell Ranger filtered H5 matrix if present; otherwise falls back to MEX folder."""
    h5_path = os.path.join(RAW_DIR, f"{replicate}_sample_filtered_feature_bc_matrix.h5")
    mex_path = os.path.join(RAW_DIR, f"{replicate}_matrix")
    if os.path.exists(h5_path):
        return sc.read_10x_h5(h5_path)
    if os.path.exists(mex_path):
        return sc.read_10x_mtx(mex_path, cache=False)
    return None


def load_clustered_adata():
    """Loads the final clustered .h5ad object and recovers true raw integer UMI counts."""
    if not os.path.exists(H5AD_COMBINED):
        return None

    adata = sc.read_h5ad(H5AD_COMBINED)

    # Prioritize layers['counts'] over adata.raw to guarantee raw integer UMI counts
    if "counts" in adata.layers:
        adata.X = adata.layers["counts"].copy()
    elif adata.raw is not None:
        raw_adata = adata.raw.to_adata()
        raw_adata.obs = adata.obs.copy()
        adata = raw_adata

    if sparse.issparse(adata.X):
        adata.X.data = np.round(adata.X.data)
    else:
        adata.X = np.round(adata.X)

    if 'total_counts' not in adata.obs.columns:
        adata.obs['total_counts'] = np.asarray(adata.X.sum(axis=1)).flatten()
    if 'n_genes_by_counts' not in adata.obs.columns:
        adata.obs['n_genes_by_counts'] = np.asarray((adata.X > 0).sum(axis=1)).flatten()

    adata.obs['replicate'] = pd.Categorical(adata.obs['Sample'], categories=['N1', 'N2'], ordered=True)
    return adata


# =============================================================================
# 4. PLOTTING FUNCTIONS (PANELS A-I + MASTER LEGEND)
# =============================================================================
def generate_master_legend():
    """Generates a standalone horizontal legend for multi-panel assembly."""
    print("Generating Horizontal Master Legend...")
    fig, ax = plt.subplots(figsize=(10, 0.5))
    ax.axis('off')

    legend_elements = [
        Line2D([0], [0], marker='o', color='w', markerfacecolor=MODEL_COLORS[m],
               markersize=12, markeredgecolor='black', markeredgewidth=1.5, label=m)
        for m in MODELS_ORDER
    ]

    ax.legend(handles=legend_elements, loc='center', frameon=False, ncol=4,
              prop={'size': 11, 'weight': 'bold'}, columnspacing=3.0, handletextpad=0.5)

    out_path = os.path.join(OUTPUT_DIR, "FigS3_Master_Legend.pdf")
    fig.savefig(out_path, transparent=True)
    plt.close(fig)
    print(f"  -> Saved: {out_path}")


def plot_panels_AB():
    """Generates Panels A & B: Total Nuclei Yield and Lysis Efficiency (n = 4 models)."""
    print("Generating Panels A & B (Nuclei Isolation QC)...")
    df_nuclei = pd.DataFrame({
        'Sample': ['hSCA06 Normal', 'CM14t', 'hSCA06 Hypo', 'hPSCA02'],
        'Yield': [11.08, 2.09, 22.29, 14.77],
        'Lysis': [91.9, 96.6, 94.6, 98.2]
    })

    boxprops = {'facecolor': 'white', 'edgecolor': 'black', 'linewidth': 1.5}
    whisker_caps = {'color': 'black', 'linewidth': 1.5}

    np.random.seed(42)
    x_jitter = np.random.normal(0, 0.04, size=len(df_nuclei))
    colors = [MODEL_COLORS[s] for s in df_nuclei['Sample']]

    fig, axes = plt.subplots(1, 2, figsize=(6, 4.5))
    plt.subplots_adjust(wspace=0.4)

    # Panel A: Total Nuclei Yield (Tukey 1.5x IQR whiskers; all points fall within range = min-max)
    axA = axes[0]
    sns.boxplot(y=df_nuclei['Yield'], ax=axA, width=0.4, whis=1.5, boxprops=boxprops,
                medianprops=whisker_caps, whiskerprops=whisker_caps, capprops=whisker_caps, fliersize=0)
    axA.scatter(x_jitter, df_nuclei['Yield'], c=colors, s=100, edgecolors='black', linewidths=1.2, zorder=5)
    axA.set_title("A  Total Nuclei Yield", loc='left', pad=15)
    axA.set_ylabel(r"Total Nuclei ($\times 10^6$ / mL)")
    axA.set_xlim(-0.5, 0.5)
    axA.set_xticks([0])
    axA.set_xticklabels(["n=4"])
    axA.set_ylim(0, 25)
    axA.spines['top'].set_visible(False)
    axA.spines['right'].set_visible(False)

    # Panel B: Lysis Efficiency
    axB = axes[1]
    sns.boxplot(y=df_nuclei['Lysis'], ax=axB, width=0.4, whis=1.5, boxprops=boxprops,
                medianprops=whisker_caps, whiskerprops=whisker_caps, capprops=whisker_caps, fliersize=0)
    axB.scatter(x_jitter, df_nuclei['Lysis'], c=colors, s=100, edgecolors='black', linewidths=1.2, zorder=5)
    axB.set_title("B  Lysis Efficiency", loc='left', pad=15)
    axB.set_ylabel("Successfully Lysed Cells (%)")
    axB.set_xlim(-0.5, 0.5)
    axB.set_xticks([0])
    axB.set_xticklabels(["n=4"])
    axB.set_ylim(85, 100)
    axB.axhline(90, color='#E74C3C', linestyle='--', linewidth=1.5, zorder=0)
    axB.spines['top'].set_visible(False)
    axB.spines['right'].set_visible(False)

    out_path = os.path.join(OUTPUT_DIR, "FigS3_AB_Nuclei_QC.pdf")
    fig.savefig(out_path, transparent=True)
    plt.close(fig)
    print(f"  -> Saved: {out_path}")


def plot_panel_C():
    """Generates Panel C: Post-Pooling Library QC (Fragment Size & Total Mass)."""
    print("Generating Panel C (Library QC)...")
    data_frag = {'N1': 671, 'N2': 745}
    data_mass = {'N1': 23.29, 'N2': 29.58}

    fig, axes = plt.subplots(2, 1, figsize=(3, 4.5), sharex=True, gridspec_kw={'height_ratios': [1, 1]})
    plt.subplots_adjust(hspace=0.15)

    # Top: Fragment Size (10x Genomics target range: 400-800 bp)
    ax1 = axes[0]
    ax1.bar([0, 1], [data_frag['N1'], data_frag['N2']], color=REP_COLORS_LIST,
            edgecolor='black', linewidth=1.5, width=0.5, zorder=3)
    ax1.axhspan(400, 800, color='#5CB85C', alpha=0.2, zorder=1)
    ax1.text(1.3, 600, "10x Spec", color='#4CAE4C', fontsize=9, fontweight='bold', va='center')
    ax1.set_title("C  Post-Pooling Library QC", loc='left', pad=15)
    ax1.set_ylabel("Fragment Size (bp)")
    ax1.set_ylim(0, 1000)
    ax1.set_xlim(-0.5, 2.0)
    ax1.spines['top'].set_visible(False)
    ax1.spines['right'].set_visible(False)

    # Bottom: Total Mass
    ax2 = axes[1]
    ax2.bar([0, 1], [data_mass['N1'], data_mass['N2']], color=REP_COLORS_LIST,
            edgecolor='black', linewidth=1.5, width=0.5, zorder=3)
    ax2.set_ylabel("Total Mass (ng)")
    ax2.set_ylim(0, 40)
    ax2.set_xticks([0, 1])
    ax2.set_xticklabels(['Replicate N1', 'Replicate N2'], fontweight='bold')
    ax2.spines['top'].set_visible(False)
    ax2.spines['right'].set_visible(False)

    out_path = os.path.join(OUTPUT_DIR, "FigS3C_Library_QC.pdf")
    fig.savefig(out_path, transparent=True)
    plt.close(fig)
    print(f"  -> Saved: {out_path}")


def plot_panel_D():
    """Generates Panel D: Gene-based Barcode Rank Plot."""
    print("Generating Panel D (Gene Barcode Rank)...")
    adata_n1 = load_raw_matrix('N1')
    adata_n2 = load_raw_matrix('N2')

    if adata_n1 is None or adata_n2 is None:
        print(f"  -> SKIPPED: Raw/filtered Cell Ranger matrices not found in {RAW_DIR}.")
        return

    counts_n1 = np.sort(np.asarray((adata_n1.X > 0).sum(axis=1)).flatten())[::-1]
    counts_n2 = np.sort(np.asarray((adata_n2.X > 0).sum(axis=1)).flatten())[::-1]
    counts_n1 = counts_n1[counts_n1 > 0]
    counts_n2 = counts_n2[counts_n2 > 0]

    fig, ax = plt.subplots(figsize=(5.0, 4.5))
    ax.plot(np.arange(1, len(counts_n1) + 1), counts_n1, color=REP_COLORS_HEX['N1'], linewidth=2.5, label='Replicate N1', zorder=4)
    ax.plot(np.arange(1, len(counts_n2) + 1), counts_n2, color=REP_COLORS_HEX['N2'], linewidth=2.5, label='Replicate N2', zorder=3)

    ax.set_xscale('log')
    ax.set_yscale('log')

    floor_y = max(1, min(counts_n1.min(), counts_n2.min()) * 0.6)
    max_y = max(counts_n1.max(), counts_n2.max())

    ax.set_xlim(left=1, right=max(len(counts_n1), len(counts_n2)) * 1.5)
    ax.set_ylim(bottom=floor_y, top=max_y * 1.5)
    ax.set_title("D  Gene Detection Rank", pad=15, loc='left')
    ax.set_xlabel("Barcodes (Ranked by Gene Count)")
    ax.set_ylabel("Total Unique Genes Detected")

    ax.grid(True, which="major", axis="both", linestyle="-", color="#d3d3d3", alpha=0.8, zorder=1)
    ax.grid(True, which="minor", axis="both", linestyle=":", color="#e0e0e0", alpha=0.5, zorder=1)
    ax.axhline(y=CUSTOM_GENE_CUTOFF, color='#c0392b', linestyle='--', linewidth=1.5, zorder=2)
    ax.axhspan(ymin=floor_y, ymax=CUSTOM_GENE_CUTOFF, color='#f2f2f2', zorder=0)

    text_kwargs = dict(fontweight='bold', color='#c0392b', fontsize=10,
                       path_effects=[pe.withStroke(linewidth=3, foreground="white")])
    ax.text(2, CUSTOM_GENE_CUTOFF * 1.15, rf"Nuclei Cutoff ($\geq$ {CUSTOM_GENE_CUTOFF} Genes)", **text_kwargs, zorder=5)

    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.legend(loc='lower left', bbox_to_anchor=(0.02, 0.02), frameon=True,
              framealpha=0.95, edgecolor='#cccccc', fontsize=10).set_zorder(6)

    out_path = os.path.join(OUTPUT_DIR, "FigS3D_Barcode_Rank.pdf")
    fig.savefig(out_path, transparent=False, facecolor='white')
    plt.close(fig)
    print(f"  -> Saved: {out_path}")


def plot_panels_EF(adata):
    """Generates Panels E & F: Detected Genes and UMIs per Retained Nucleus (n = 15,657)."""
    print("Generating Panels E & F (Post-QC Violins & Boxplots)...")
    fig, axes = plt.subplots(1, 2, figsize=(7, 4.5))
    plt.subplots_adjust(wspace=0.35)

    metrics = [
        ('n_genes_by_counts', 'E  Number of Genes Detected', 'Genes per Nucleus', axes[0]),
        ('total_counts', 'F  Total UMI Capture', 'UMIs per Nucleus', axes[1])
    ]

    for metric, title, ylabel, ax in metrics:
        sns.violinplot(data=adata.obs, x='replicate', y=metric, palette=REP_COLORS_HEX,
                       ax=ax, inner=None, cut=0, linewidth=1.5, bw_adjust=0.4, density_norm='width', zorder=1)
        for pc in ax.collections:
            pc.set_edgecolor('black')
            pc.set_alpha(0.15)

        sns.stripplot(data=adata.obs, x='replicate', y=metric, palette=REP_COLORS_HEX,
                      ax=ax, size=1.5, alpha=0.30, jitter=0.3, zorder=2, edgecolor='none', rasterized=True)

        # Standard Tukey whiskers (1.5 x IQR)
        sns.boxplot(data=adata.obs, x='replicate', y=metric, width=0.15, color='white',
                    whis=1.5, showfliers=False, ax=ax, linewidth=1.5,
                    boxprops={'edgecolor': 'black', 'facecolor': 'white', 'alpha': 0.9},
                    medianprops={'color': 'black', 'linewidth': 2}, zorder=3)

        ax.set_title(title, pad=15, loc='left')
        ax.set_ylabel(ylabel)
        ax.set_xlabel("")
        ax.set_yscale('log')
        ax.yaxis.set_major_formatter(mpl.ticker.ScalarFormatter())
        ax.set_ylim(max(1, adata.obs[metric].min() * 0.8), adata.obs[metric].max() * 1.5)

        med_n1 = adata.obs.loc[adata.obs['replicate'] == 'N1', metric].median()
        med_n2 = adata.obs.loc[adata.obs['replicate'] == 'N2', metric].median()

        y_pos = ax.get_ylim()[1] * 0.90
        text_kwargs = dict(fontweight='bold', ha='center', va='center', fontsize=11,
                           path_effects=[pe.withStroke(linewidth=3, foreground="white")])

        ax.text(0, y_pos, f"Med: {int(med_n1):,}", color=REP_COLORS_HEX['N1'], **text_kwargs)
        ax.text(1, y_pos, f"Med: {int(med_n2):,}", color=REP_COLORS_HEX['N2'], **text_kwargs)

        ax.tick_params(axis='x', rotation=0)
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)

    out_path = os.path.join(OUTPUT_DIR, "FigS3_EF_Violins.pdf")
    fig.savefig(out_path, transparent=True)
    plt.close(fig)
    print(f"  -> Saved: {out_path}")


def plot_panels_GHI(adata):
    """Generates Panels G, H & I: Per-Model Recovery, Median Genes, and Median UMIs."""
    print("Generating Panels G, H & I (Per-Model Parity Scatters)...")
    adata_filtered = adata[adata.obs['Biological_Sample'].isin(MODELS_ORDER)].copy()

    counts = adata_filtered.obs.groupby(['Biological_Sample', 'Sample'], observed=True).size().unstack(fill_value=0).reindex(MODELS_ORDER)
    med_genes = adata_filtered.obs.groupby(['Biological_Sample', 'Sample'], observed=True)['n_genes_by_counts'].median().unstack().reindex(MODELS_ORDER)
    med_umis = adata_filtered.obs.groupby(['Biological_Sample', 'Sample'], observed=True)['total_counts'].median().unstack().reindex(MODELS_ORDER)

    fig, axes = plt.subplots(1, 3, figsize=(10.5, 4.2))
    plt.subplots_adjust(wspace=0.35)

    plot_configs = [
        (axes[0], counts, "G  Post-QC Cell Recovery", "Replicate N1 (Nuclei Count)", "Replicate N2 (Nuclei Count)"),
        (axes[1], med_genes, "H  Median Genes per Nucleus", "Replicate N1", "Replicate N2"),
        (axes[2], med_umis, "I  Median UMIs per Nucleus", "Replicate N1", "Replicate N2")
    ]

    for ax, data_df, title, xlab, ylab in plot_configs:
        for model in MODELS_ORDER:
            if model in data_df.index and not np.isnan(data_df.loc[model, 'N1']):
                ax.scatter(data_df.loc[model, 'N1'], data_df.loc[model, 'N2'],
                           color=MODEL_COLORS[model], label=model, s=120, edgecolor='black', linewidth=1.5, zorder=3)

        max_val = max(data_df['N1'].max(), data_df['N2'].max()) * 1.15
        ax.plot([0, max_val], [0, max_val], color='#777777', linestyle='--', linewidth=1.5, zorder=1)

        r, _ = pearsonr(data_df['N1'].dropna(), data_df['N2'].dropna())
        ax.text(0.05, 0.95, fr"Pearson $r = {r:.3f}$", transform=ax.transAxes,
                fontsize=11, fontweight='bold', va='top', ha='left',
                bbox=dict(boxstyle='round,pad=0.4', facecolor='white', edgecolor='#cccccc'))

        ax.set_title(title, fontweight='bold', pad=15, loc='left')
        ax.set_xlabel(xlab, fontweight='bold')
        ax.set_ylabel(ylab, fontweight='bold')
        ax.set_xlim(0, max_val)
        ax.set_ylim(0, max_val)
        ax.set_aspect('equal', adjustable='box')
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)

    out_path = os.path.join(OUTPUT_DIR, "FigS3_GHI_Scatters.pdf")
    fig.savefig(out_path, transparent=True)
    plt.close(fig)
    print(f"  -> Saved: {out_path}")


def plot_ma_technical_variance():
    """Generates diagnostic MA plot quantifying replicate-to-replicate log2 expression variance."""
    print("Generating Diagnostic MA Plot (Technical Variance)...")
    if not (os.path.exists(H5AD_N1_QC) and os.path.exists(H5AD_N2_QC)):
        print("  -> SKIPPED: Initial QC .h5ad checkpoints not found for MA plot.")
        return

    adata_n1 = sc.read_h5ad(H5AD_N1_QC)
    adata_n2 = sc.read_h5ad(H5AD_N2_QC)

    if 'counts' in adata_n1.layers:
        adata_n1.X = adata_n1.layers['counts'].copy()
    if 'counts' in adata_n2.layers:
        adata_n2.X = adata_n2.layers['counts'].copy()

    shared = np.intersect1d(adata_n1.var_names, adata_n2.var_names)
    pb_n1_raw = np.ravel(adata_n1[:, shared].X.sum(axis=0))
    pb_n2_raw = np.ravel(adata_n2[:, shared].X.sum(axis=0))
    pb_n1_cpm = (pb_n1_raw / max(1, pb_n1_raw.sum())) * 1e6
    pb_n2_cpm = (pb_n2_raw / max(1, pb_n2_raw.sum())) * 1e6

    mask = (pb_n1_cpm > 0) | (pb_n2_cpm > 0)
    log1 = np.log2(pb_n1_cpm[mask] + 1)
    log2 = np.log2(pb_n2_cpm[mask] + 1)
    M, A = log2 - log1, (log2 + log1) / 2.0
    std_diff = float(np.std(M))

    fig, ax = plt.subplots(figsize=(6, 5))
    hb = ax.hexbin(A, M, gridsize=60, cmap='magma', mincnt=1, bins='log')
    ax.axhline(0, color='black', linestyle='-', linewidth=1.2, alpha=0.8)

    bins = np.linspace(A.min(), A.max(), 41)
    bin_centers = 0.5 * (bins[:-1] + bins[1:])
    medians, q25, q75 = [], [], []
    for i in range(40):
        in_bin = M[(A >= bins[i]) & (A < bins[i + 1])]
        medians.append(np.median(in_bin) if len(in_bin) else np.nan)
        q25.append(np.percentile(in_bin, 25) if len(in_bin) else np.nan)
        q75.append(np.percentile(in_bin, 75) if len(in_bin) else np.nan)

    valid = ~np.isnan(medians)
    ax.plot(bin_centers[valid], np.array(medians)[valid], color='white', lw=2.0, label=r'Median $\log_2$(N2/N1)')
    ax.fill_between(bin_centers[valid], np.array(q25)[valid], np.array(q75)[valid], color='white', alpha=0.25, label='IQR')

    ax.axhline(2 * std_diff, color='red', ls='--', lw=1.2, alpha=0.7, label=r'$\pm 2\sigma$ Bounds')
    ax.axhline(-2 * std_diff, color='red', ls='--', lw=1.2, alpha=0.7)
    ax.text(0.03, 0.96, fr'Std Dev ($\sigma$) = {std_diff:.3f}', transform=ax.transAxes,
            fontweight='bold', va='top', bbox=dict(boxstyle='round', facecolor='white', alpha=0.85))

    max_abs = max(abs(M.min()), abs(M.max()))
    ax.set(ylim=(-max_abs * 1.1, max_abs * 1.1), xlabel=r'Average expression ($\log_2$ CPM)',
           ylabel=r'$\log_2$(N2 / N1)', title='Technical Parity: N1 vs N2')
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    fig.colorbar(hb, ax=ax, label=r'$\log_{10}$(count of genes)')
    ax.legend(loc='lower right', frameon=False)

    out_path = os.path.join(OUTPUT_DIR, 'FigS3_Diagnostic_MA_Plot.pdf')
    fig.savefig(out_path)
    plt.close(fig)
    print(f"  -> Saved: {out_path} (sigma = {std_diff:.3f})")


# =============================================================================
# 5. MASTER EXECUTION
# =============================================================================
def main():
    print("--- INITIATING SUPPLEMENTARY FIGURE S3 PIPELINE ---")
    print(f"Output Directory: {OUTPUT_DIR}\n")

    generate_master_legend()
    plot_panels_AB()
    plot_panel_C()
    plot_panel_D()

    adata = load_clustered_adata()
    if adata is None:
        print(f"\n  -> SKIPPED Panels E-I: Could not locate clustered .h5ad object at {H5AD_COMBINED}")
    else:
        print(f"Loaded clustered dataset: {adata.n_obs:,} retained nuclei x {adata.n_vars:,} genes.")
        plot_panels_EF(adata)
        plot_panels_GHI(adata)

    plot_ma_technical_variance()
    print("\nCOMPLETE: All available Supplementary Figure S3 panels have been generated.")


if __name__ == "__main__":
    main()