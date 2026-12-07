\# Pilot 2 Analysis Pipeline: A Semi-Automated Workflow for Multiplexed Single-Nucleus RNA-seq



Computational analysis and figure-generation pipeline for \*\*Pilot 2\*\* (human pluripotent stem cell–derived cardiac mixoids; 10x Genomics GEM-X Universal 5′ OCM v3; parallel Opentrons Flex technical replicates `N1` and `N2`) accompanying the manuscript:



> \*\*A semi-automated workflow for multiplexed single-nucleus RNA-seq\*\*

> Lia Ann Gale\\\*, Christine Alyssia Bowen\\\*, Bhavik Dalal\\\*, Christina James, Jennifer Art, Manikandan Samidurai, Anumantha Kanthasamy, Nadja Zeltner, Nathan E. Lewis†, and Chen-Lin Hsieh†

> (\\\*Co-first authors; †Co-senior authors)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24941781.svg)](https://doi.org/10.5281/zenodo.24941781)

\- \*\*Lab:\*\* Zeltner Lab, Center for Molecular Medicine, University of Georgia

\- **Pilot 2 Code Archive (Zenodo DOI):** https://doi.org/10.5281/zenodo.24941781

\- \*\*Pilot 1 \& Opentrons Flex Protocols Repository:\*\* `\[Insert CELL Labs GitHub URL]` (Zenodo DOI: `\[Insert CELL Labs Zenodo DOI]`)

\- \*\*Sequencing Data (GEO):\*\* \[GSE341502](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE341502)



\---



\## Overview



This repository reproduces the single-nucleus RNA-sequencing (snRNA-seq) preprocessing, OCM demultiplexing integration, quality control, unintegrated clustering, lineage assignment, technical reproducibility benchmarking, and hypoxia-response parity analyses for Pilot 2 (`N1` vs. `N2`) across four human cardiac mixoid models:



\- \*\*CM14t:\*\* Cardiomyocyte-only controls

\- \*\*hSCA06 Normal:\*\* Normoxic sympathetic cardiac mixoids

\- \*\*hSCA06 Hypo (hSCA06 Hypoxia):\*\* Hypoxic sympathetic cardiac mixoids

\- \*\*hPSCA02:\*\* Parasympathetic cardiac mixoids



After Cell Ranger `multi` (v9.0.1; `GRCh38-2024-A`) demultiplexing (0.90 singlet assignment confidence threshold) and final quality-control filtering (`≥ 500` and `≤ 10,000` detected genes, `≥ 1,000` UMIs, `< 5%` mitochondrial UMIs), the final retained dataset comprises \*\*15,657 high-quality singlet nuclei\*\* (\*\*7,622\*\* in `N1`; \*\*8,035\*\* in `N2`).



\---



\## Repository Structure



```text

.

├── 01\_run\_initial\_qc\_filtering.py         # Initial QC (>=200 genes, >=3 cells, <5% MT) on raw MEX matrices

├── 02\_plot\_technical\_reproducibility.py   # Concatenation without integration \& exploratory replicate check

├── 03\_assign\_demultiplexing\_metadata.py   # Maps Cell Ranger multi OCM tags (cells\_per\_tag.json) to barcodes

├── 04\_run\_biological\_clustering.py        # Final QC (15,657 singlets), HVGs, PCA, UMAP, \& Leiden clustering

├── 05\_plot\_fig4\_master\_pipeline.py        # Generates Main Figure 4 panels (A–E)

├── 06\_plot\_supp\_fig4\_master\_pipeline.py   # Generates Supplementary Figure S3 panels (A–I) \& diagnostic MA plot

├── requirements.txt                       # Python dependencies

├── README.md                              # Repository documentation

├── LICENSE                                # MIT License

├── data/

│   ├── raw/

│   │   ├── N1\_matrix/                     # Cell Ranger MEX files (matrix.mtx.gz, barcodes.tsv.gz, features.tsv.gz)

│   │   ├── N2\_matrix/                     # Cell Ranger MEX files (matrix.mtx.gz, barcodes.tsv.gz, features.tsv.gz)

│   │   ├── N1\_cells\_per\_tag.json          # Cell Ranger multi OCM tag assignments for N1

│   │   └── N2\_cells\_per\_tag.json          # Cell Ranger multi OCM tag assignments for N2

│   └── processed/                         # Intermediate and final .h5ad checkpoints saved here

└── results/

&#x20;   └── figures/

&#x20;       └── supplements/                   # Generated PDF/PNG figure panels saved here

```



\---



\## System Requirements \& Installation



All scripts were developed and executed in \*\*Python 3.10\*\*.



1\. \*\*Clone the repository:\*\*

&#x20;  ```bash

&#x20;  git clone \[https://github.com/bhavik299/flex-ocm-snrnaseq-pilot2.git](https://github.com/bhavik299/flex-ocm-snrnaseq-pilot2.git)

&#x20;  cd flex-ocm-snrnaseq-pilot2

&#x20;  ```



2\. \*\*Create and activate a virtual environment (recommended):\*\*

&#x20;  ```bash

&#x20;  python -m venv snrnaseq\_env

&#x20;  # macOS / Linux:

&#x20;  source snrnaseq\_env/bin/activate

&#x20;  # Windows (PowerShell):

&#x20;  .\\snrnaseq\_env\\Scripts\\Activate.ps1

&#x20;  ```



3\. \*\*Install dependencies:\*\*

&#x20;  ```bash

&#x20;  pip install -r requirements.txt

&#x20;  ```



\---



\## Data Availability



Raw FASTQ files and processed Cell Ranger `multi` (v9.0.1) outputs for Pilot 2 are available in the NCBI Gene Expression Omnibus under accession \*\*GSE341502\*\*.



To reproduce the analyses locally:

1\. Download the filtered feature-barcode MEX files (`matrix.mtx.gz`, `barcodes.tsv.gz`, `features.tsv.gz`) and `cells\_per\_tag.json` files for replicates `N1` and `N2` from \*\*GSE341502\*\*.

2\. Place the MEX files into `data/raw/N1\_matrix/` and `data/raw/N2\_matrix/`.

3\. Place `N1\_cells\_per\_tag.json` and `N2\_cells\_per\_tag.json` directly into `data/raw/`.



\*(Optional: If using `.h5` filtered matrices for the barcode-rank plot in Script 06, place `N1\_sample\_filtered\_feature\_bc\_matrix.h5` and `N2\_sample\_filtered\_feature\_bc\_matrix.h5` in `data/raw/`; otherwise Script 06 automatically reads the MEX folders.)\*



\---



\## Execution Order



Run all scripts sequentially from the repository root directory:



1\. \*\*Initial Quality Control \& Raw Count Preservation\*\*

&#x20;  ```bash

&#x20;  python 01\_run\_initial\_qc\_filtering.py

&#x20;  ```

&#x20;  Loads raw MEX matrices for `N1` and `N2`, applies initial QC (`≥ 200` genes, `≥ 3` cells/gene, `< 5%` mitochondrial UMIs), stores raw integer counts in `adata.layers\['counts']`, and writes `hSCA\_N1\_Only\_QC\_Raw.h5ad` and `hSCA\_N2\_Only\_QC\_Raw.h5ad`.



2\. \*\*Concatenation \& Exploratory Technical Reproducibility\*\*

&#x20;  ```bash

&#x20;  python 02\_plot\_technical\_reproducibility.py

&#x20;  ```

&#x20;  Concatenates `N1` and `N2` without batch integration, performs exploratory PCA/UMAP/Leiden clustering, and saves `hSCA\_Combined\_QC\_Analyzed.h5ad`.



3\. \*\*OCM Demultiplexing Metadata Assignment\*\*

&#x20;  ```bash

&#x20;  python 03\_assign\_demultiplexing\_metadata.py

&#x20;  ```

&#x20;  Aligns replicate-suffixed barcodes with `N1\_cells\_per\_tag.json` and `N2\_cells\_per\_tag.json`, maps `OB1`–`OB4` to biological models (`hSCA06 Normal`, `CM14t`, `hSCA06 Hypo`, `hPSCA02`), and saves `hSCA\_Final\_Biological\_Atlas\_Restored.h5ad`.



4\. \*\*Final QC Filtering \& Unintegrated Biological Clustering\*\*

&#x20;  ```bash

&#x20;  python 04\_run\_biological\_clustering.py

&#x20;  ```

&#x20;  Retains confident singlets passing final QC (`500–10,000` genes, `≥ 1,000` UMIs, `< 5%` mitochondrial UMIs; \*\*15,657 nuclei total\*\*), selects 3,000 HVGs (`seurat\_v3` on raw counts), runs PCA (50 PCs, `random\_state=0`), neighbor graph (`k=15`), UMAP, and Leiden clustering (`resolution=0.8`), and saves `hSCA\_N1N2\_Combined\_Clustered.h5ad`.



5\. \*\*Main Figure 4 Generation\*\*

&#x20;  ```bash

&#x20;  python 05\_plot\_fig4\_master\_pipeline.py

&#x20;  ```

&#x20;  Generates Figure 4 panels: unintegrated UMAP (4A), global pseudobulk correlation (4B), lineage composition and parity (4C–D), and hypoxia-response parity (4E).



6\. \*\*Supplementary Figure S3 Generation\*\*

&#x20;  ```bash

&#x20;  python 06\_plot\_supp\_fig4\_master\_pipeline.py

&#x20;  ```

&#x20;  Generates all Supplementary Figure S3 panels (A–I): nuclei isolation QC (A–B), post-pooling library QC (C), gene barcode-rank plot (D), per-nucleus gene and UMI distributions for the 15,657 retained nuclei (E–F), per-model recovery and median parity scatters (G–I), master legend, and diagnostic MA plot.



\---



\## Citation



If you use these scripts or datasets, please cite:

Code archive: [https://doi.org/10.5281/zenodo.24941781](https://doi.org/10.5281/zenodo.24941781)

> Gale, L.A., Bowen, C.A., Dalal, B., James, C., Art, J., Samidurai, M., Kanthasamy, A., Zeltner, N., Lewis, N.E., and Hsieh, C.-L. (2026). A semi-automated workflow for multiplexed single-nucleus RNA-seq. \*Cell Reports Methods\* (in review).



For the cardiac mixoid differentiation and hypoxia-modeling platform, please also cite:



> Wu, H.-F., James, C., Dalal, B., et al. (2026). Human cardiac organoids innervated by autonomic neurons using a mixoid approach model myocardial infarction under hypoxia. \*Cell Stem Cell\*. https://doi.org/10.1016/j.stem.2026.10.018



\---



\## License



This project is licensed under the MIT License—see the \[LICENSE](LICENSE) file for details.

