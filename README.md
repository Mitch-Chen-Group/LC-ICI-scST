# LC-ICI-scST

End-to-end analysis pipeline for CosMx spatial single-cell transcriptomics readout for precision immune checkpoint inhibition (ICI) in non-small cell lung cancer.

Code for Paper:

Sieh JYX, Viola P, Puccio I, Iles S, Cortellini A, Lambie N, Matthews N, Copley SJ, Pinato DJ, Aboagye EO, Chen M. Spatial single-cell analysis reveals macrophage microenvironment associated with immunotherapy resistance in non-small cell lung cancer. npj Precision Oncology, 2026 (In Press)

## Data availability

The processed data supporting this study will be deposited on Zenodo and the DOI added here. In the meantime, the data are available on reasonable request from the corresponding author, Mitch Chen (d.mitch.chen@gmail.com).

## Scripts

`script/` contains the analysis in the order it was run: each script reads the object saved by an earlier one. File locations are set at the top of every script (`/path/to/folder`); edit these before running.

| Script | What it does |
|---|---|
| `01_QC.R` | combine slides, FOV-border filter, cell QC, doublet removal, background-gene removal |
| `02_normalization_banksy_clustering_annotation.R` | normalisation, BANKSY, Harmony, clustering, major cell types |
| `03_celltype_proportions.R` | cell-type proportions per patient and response group |
| `04_macrophage_recluster.R` | macrophage re-clustering into 4 subtypes |
| `05_T_recluster.R` | T-cell re-clustering into 4 subtypes |
| `06_macrophage_composition_ratio.R` | macrophage composition and ratios (CXCL9_Mac as denominator) |
| `07_T_composition.R` | T-cell composition |
| `08_macrophage_T_colocalization.R` | macrophage and T-cell colocalisation (SPIAT mixing score, 50 µm) |
| `09_plot_fov_polygons.R` | cell-outline plots of selected FOVs |
| `10_ICI-scST_score.R` | ICI-scST score ((PD-L1 x CD8) / macrophage-epithelial colocalisation), PD vs PR, ROC |
| `11_PDsig_PRsig_survival.R` | macrophage PD and PR signatures; survival in this cohort and in SU2C-MARK |
| `12_GO_analysis.R` | GO enrichment of the signature genes |
| `13_CellChat.R` | spatial CellChat, PR vs PD (P7 excluded) |
| `14_SPP1_downstream_distance.R` | epithelial SPP1 downstream score vs distance to the nearest SPP1+ macrophage (mixed models) |

Scripts 11 and 12 also need `significant_genes_macrophage_associated.csv` (curated list of macrophage-associated genes), which is available in the Supplementary Materials of the manuscript.

## Software

Analyses were run in R. Versions of the main packages used to check these scripts:

| Package           | Version    | Package         | Version    |
|-------------------|------------|-----------------|------------|
| R                 | 4.6.1      | CellChat        | 2.2.0.9001 |
| Seurat            | 5.6.0      | SPIAT           | 1.14.0     |
| SeuratObject      | 5.4.0      | clusterProfiler | 4.20.3     |
| SeuratWrappers    | GitHub     | org.Hs.eg.db    | 3.23.1     |
| Banksy            | 1.8.1      | survival        | 3.8.6      |
| harmony           | 1.2.4      | survminer       | 0.5.2      |
| scDblFinder       | 1.26.9     | lme4            | 2.0.6      |
| SpatialExperiment | 1.22.0     | lmerTest        | 3.2.1      |
| pROC              | 1.19.1     | ggplot2         | 4.0.3      |

## Licence

Code released under the LC-ICI-scST Academic Research License v1.0.

✔ Free for academic research ✔ Free for educational use ✔ Free for non-commercial use ✘ Commercial use is prohibited without prior written permission.

For commercial licensing enquiries, please contact: d.mitch.chen@gmail.com
