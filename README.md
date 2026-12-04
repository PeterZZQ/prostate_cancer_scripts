# CXCR7 Inhibits T-cell Infiltration and Promotes Prostate Cancer Progression — analysis code

This repository contains the code for the single-cell RNA-seq and MERFISH spatial transcriptomics analyses in the manuscript *"CXCR7 Inhibits T-cell infiltration and Promotes Prostate Cancer Progression"* (Shi, Zhang, et al.).

It compares prostate tumors from two genetically engineered mouse models:

- **PP**: prostate-specific deletion of *Pten* and *Trp53*
- **PPC**: prostate-specific deletion of *Pten*, *Trp53* and *Cxcr7* (*Ackr3*)

Histology, IHC, Cytek flow cytometry, the xenograft experiments and the CIBERSORTx analysis of TCGA data were analyzed outside this repository.

## Repository layout

```
utils.py                  shared plotting and spatial-analysis helpers
scripts_scrnaseq/         scRNA-seq analysis (PP12, PPC12, PP18, PPC18)
scripts_merfish/          MERFISH analysis (PP15, PPC15)
results_scrnaseq/         scRNA-seq figures and tables
results_merfish/          MERFISH figures and tables
dataset/                  input data
```

## Input data

The scripts expect the following under `dataset/`:

| Path | Contents |
|---|---|
| `dataset/data_scrnaseq/Cell_Ranger_output/` | Cell Ranger output for samples M1417-PP12, M1436-PPC12, M1416-PP18 and M1437-PPC18 |
| `dataset/reference_scrnaseq/` | Reference mouse prostate scRNA-seq atlas (Karthaus et al., *Science* 2020; GEO GSE146811), built into `reference_raw.h5ad` with `dataset/reference_scrnaseq/script_preprocess.py` |
| `dataset/merfish0617/region_0/` | MERFISH, PPC 15 weeks (109,189 cells), with Proseg output in `proseg_results/` |
| `dataset/merfish0617/region_1/` | MERFISH, PP 15 weeks (181,093 cells), with Proseg output in `proseg_results/` |
| `dataset/markers_info/` | Marker gene lists (`interest_genes.csv`, `ifng_markers.txt`, …) |
| `dataset/hallmark_mm.csv` | MSigDB Hallmark gene sets for mouse, written by `enrichment_clusterprofiler.R` |

The MERFISH counts were first denoised with [Proseg](https://github.com/dcjones/proseg) using its default parameters. The data are available upon request.

## Software

- **Python:** scanpy 1.10.3, anndata, scvi-tools (scVI and scANVI), numpy, pandas, scipy, scikit-learn, matplotlib, seaborn, adjustText
- **R:** Seurat v5 (with SeuratDisk), CellChat v2, clusterProfiler 4.14.6, msigdbr 10.0.1, org.Mm.eg.db, enrichplot, anndata, reticulate

## Before running

The scripts use hard-coded paths from the original compute environment. Before running, set them to your copy of the repository:

- Python scripts: `PROJECT_DIR` near the top of each file. Scripts without `PROJECT_DIR` use paths relative to their own folder (`../dataset/...`), so run them from inside `scripts_scrnaseq/` or `scripts_merfish/`.
- R scripts: `setwd(...)` at the top of each file (the project root), and `use_python(...)` in the CellChat scripts (a Python environment that has `anndata` installed).

## Pipeline

Run the steps in this order. Each step reads the outputs of the earlier ones.

### scRNA-seq (`scripts_scrnaseq/`)

| Step | Script | What it does | Manuscript figures |
|---|---|---|---|
| 1 | `script_preprocess.py` | Merge the Cell Ranger outputs and run QC: keep cells with 200–10,000 genes and under 20% mitochondrial reads, and genes detected in at least 3 cells. Writes the count matrix for Seurat. | – |
| 2 | `script_seurat.R` | Seurat v5 CCA integration on 2,000 highly variable genes, then clustering (`dims = 1:30`, resolution 0.3) and UMAP. Writes the integrated embeddings and cluster labels. | – |
| 3 | `script_annotation.py` | Annotate clusters from marker genes, check them by scANVI label transfer from the reference atlas, and relabel the DC population that clustering merged with macrophages. Computes the cell type composition with SV cells excluded. Writes `adata_intact_seurat_lt_correct.h5ad`. | Fig 2A, 2C, 2D; S2A |
| 4 | `script_immune_subtypes.py` | Combine our lymphoid and macrophage cells with those in the reference, integrate them with scVI and cluster with Leiden. Annotate CD4⁺ T, CD8⁺ T, DN T, NK and B cells, and M1-like and M2-like macrophages, and compute subtype proportions. Adds the subtype labels to `adata_intact_seurat_lt_correct.h5ad` and writes `reference_correct.h5ad`. | Fig 2E, 2F; S2C |
| 5 | `script_plots_markers.py` | Marker gene violin plots, and expression of genes of interest by cell type and genotype, including the *Ifng* and *Cxcr3* boxplots | Fig 2B, 5D; S5C |
| 6 | `script_de_analysis.py` | Wilcoxon DE between cell types (top-5 marker heatmap), and between genotypes (PPC vs PP) within each cell type, on genes expressed in at least 10% of cells; Benjamini–Hochberg adjusted. Also plots the GSEA results from step 7. | S2B |
| 7 | `enrichment_clusterprofiler.R` | GSEA of GO terms (`gseGO`) and Hallmark gene sets (`GSEA`) on genes ranked by log fold change, PPC vs PP, for each cell type | Methods (GSEA) |
| 8 | `script_ifng.py` | Expression of IFN-γ pathway and interferon-stimulated genes in each cell type, PPC vs PP | S5D |
| 9 | `script_cellchat_scRNAseq.R` | CellChat, run on each sample with the Secreted Signaling database, then compared between PP and PPC | Fig 5A–C; S5A–B |

Notes on order:

- `script_seurat.R` writes its embeddings to `dataset/data_scrnaseq/`, but `script_annotation.py` reads them from `dataset/data_scrnaseq/seurat_integration/`. Move the files there after step 2.
- Step 4 overwrites `adata_intact_seurat_lt_correct.h5ad` from step 3 with an annotated version, and the MERFISH steps read that version. Run step 3 before step 4.
- The GSEA plotting cells at the end of `script_de_analysis.py` read the output of `enrichment_clusterprofiler.R`. Run the DE cells of step 6 first, then step 7, then the GSEA plotting cells.

### MERFISH (`scripts_merfish/`)

| Step | Script | What it does | Manuscript figures |
|---|---|---|---|
| 10 | `script_reformat.py` | Load the Proseg output into AnnData and run QC: keep cells with 10–140 expressed genes. Run it once for each region. | – |
| 11 | `script_lt.py` | scANVI label transfer with three references: Ref1, the reference atlas; Ref2, our annotated scRNA-seq; and Ref1 and Ref2 combined. Keeps only cells that get the same label from all three. Writes `adata_merfish_combfilter.h5ad`. | S3B |
| 12 | `script_lt_lymphoid.py`, `script_lt_macrophage.py` | scANVI transfer of the lymphoid and macrophage subtype labels from step 4 to the MERFISH immune cells | – |
| 13 | `script_infiltration_lymphoid.py`, `script_infiltration_macrophage.py` | Classify each immune cell as infiltrated if more than 30 of its 40 nearest spatial neighbors are epithelial. Then test PPC vs PP with a 500 × 500 sliding window (step size 200) and a Wilcoxon rank-sum test. | Fig 3A–E |
| optional | `script_cellchat_merfish.R` | CellChat on the MERFISH data (described in Methods, not shown in a figure) | – |
| optional | `script_ifngamma.py` | Spatial and UMAP plots of IFN-γ pathway genes in MERFISH | – |

No script in this repository produces Fig 3F or Fig 5F, which show transcripts in the tumor center.

## Outputs

- `results_scrnaseq/annotation/`: UMAPs and cell type composition (Fig 2A, 2D)
- `results_scrnaseq/annot_immune_subtype/`: immune subtype annotation and proportions (Fig 2E–F, S2C)
- `results_scrnaseq/DE_CT/`, `results_scrnaseq/DE_GT/`: DE tables, volcano plots, heatmap and GSEA results
- `results_scrnaseq/ifn_gamma_genes/`: IFN-γ gene expression (S5D)
- `results_scrnaseq/results_cellchat/`: CellChat comparisons (Fig 5A–C, S5A–B)
- `results_merfish/results_merfish0617_proseg/`: MERFISH annotation, infiltration analysis and CellChat

