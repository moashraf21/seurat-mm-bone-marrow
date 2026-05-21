# Single-Cell RNA-seq Analysis of Malignant Bone Marrow (GSM6710021)

A complete single-cell RNA-seq analysis pipeline applied to a malignant bone marrow sample from a multiple myeloma patient, using the Seurat framework in R. Completed as an individual assignment for the Single-Cell RNA-seq Analysis course, Postgraduate Bioinformatics Diploma at Nile University.

**Author:** Mohammed Ashraf

## Question

What cell types are present in the malignant bone marrow microenvironment of multiple myeloma, and what are their transcriptional signatures? Starting from raw 10X Genomics matrices, can we resolve cell populations, characterize their marker genes, and automatically annotate cell identities?

## Pipeline

The analysis runs on a single sample (GSM6710021) loaded with `Read10X` and wrapped in a Seurat object. Cell QC uses three metrics (library size, detected features, mitochondrial percentage) assessed with violin plots and histograms; outliers are identified using MAD-based thresholds via `scater::isOutlier` then refined manually after an initial clustering pass, with a final cutoff of 10% MT. Gene QC removes features expressed in fewer than 3 cells. The retained data undergoes `NormalizeData` + `FindVariableFeatures` + `ScaleData` followed by `SCTransform` (3,000 variable features) for variance-stabilized normalization. Cell-cycle phase is scored with `CellCycleScoring`. PCA is run on SCT residuals, with the top 20 PCs selected from the elbow plot. UMAP provides the 2-D embedding. Clustering uses `FindNeighbors` + `FindClusters` run at resolutions 0 to 1 in steps of 0.1, evaluated with `clustree`; a final resolution of 0.2 is chosen based on clustering tree stability. Cluster markers are identified with `FindAllMarkers` (log2FC > 0.25, FDR < 0.05) and visualized with `FeaturePlot`, `VlnPlot`, `DotPlot`, and `DoHeatmap`. Cell types are annotated automatically using `SingleR` against `HumanPrimaryCellAtlasData` from `celldex`.

## Results

Quality filtering retained 3,789 of 4,826 input cells and 14,768 of 17,217 detected genes. The 10% MT threshold removed a long high-mitochondrial tail visible in cluster 0, and tightening the library-size MAD to 2.5 removed an extreme-UMI subpopulation consistent with doublets. Clustering at resolution 0.2 produced 9 well-separated clusters that align with the stability peak in the clustering tree. SingleR identified 13 cell types: B cells, T cells, NK cells, monocytes, myelocytes, pro-myelocytes, neutrophils (GMP), HSCs (two subtypes), CMPs, MEPs, pre-B and pro-B cells. The hematopoietic progenitor compartment is well-represented alongside the lymphoid and myeloid lineages expected in a myeloma bone marrow sample.

## Tools

R with Seurat and SCpubr for the core pipeline; scater for MAD-based QC thresholds; glmGamPoi for accelerated SCTransform; clustree for clustering-resolution diagnostics; SingleR with celldex (HumanPrimaryCellAtlasData) for automated annotation; EnhancedVolcano for DEG visualization; tidyverse for data wrangling; SeuratDisk for I/O.

## Repository contents

- `Assignment1_GSM6710021.qmd`: full analysis (Quarto source)
- `Assignment1_GSM6710021_Report.html`: rendered HTML report with all visualizations
- `ClusterMarkers.csv`: FindAllMarkers output for all 9 clusters
- `README.md`
- `.gitignore`

## Data

The raw 10X matrices are publicly available from GEO under accession **GSM6710021**. Download the three files (`barcodes.tsv.gz`, `features.tsv.gz`, `matrix.mtx.gz`) and place them in an `assignment1/` folder at the project root. The download URLs are commented out at the top of the .qmd file and can be uncommented to re-download.

## Reproducibility

Open `Assignment1_GSM6710021.qmd` in RStudio with the working directory set to the project root. The script creates `write/figures/`, `write/tables/`, and `checkpoints/` on first run. Intermediate objects are saved as `.rds` checkpoints and reloaded in subsequent sections to avoid re-running slow steps.
