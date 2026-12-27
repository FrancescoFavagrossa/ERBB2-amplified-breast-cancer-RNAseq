# ERBB2-amplified breast cancer: RNA-seq analysis

R code comparing *ERBB2*-amplified and non-amplified breast tumours in TCGA (PanCancer Atlas 2018), with validation in METABRIC.

Author: Francesco Favagrossa, University College Dublin.

## Organisation

| Script | What it does |
|---|---|
| `scripts/01_differential_expression.R` | Imports and matches the TCGA data, defines *ERBB2* status (CNA > 0 = amplified), runs DESeq2 and the variance-stabilising transformation |
| `scripts/02_enrichment_pca_survival.R` | Volcano plot, pathway enrichment (GO, KEGG, Reactome, cytobands), PCA, heatmap, survival by *ERBB2* status, LASSO-Cox model |
| `scripts/03_validation.R` | Validates the differentially expressed genes, the 17q12 amplicon, the pathways and survival in METABRIC |

Main steps in script 02:

1. Volcano plot and top 10 differentially expressed genes (DEGs)
2. Pathway enrichment of up- and down-regulated DEGs separately, with all tested genes as background
3. PCA on the 500 most variable genes
4. Heatmap of the top 50 DEGs
5. Kaplan–Meier curves and Cox model by *ERBB2* status
6. LASSO-Cox model on the DEGs, tested on a held-out 30% of patients

Two folders are not in the repository: `Data/` (you download it) and `Results/` (the scripts create it, with tables as `.csv` and plots in `figures/`).

## How to reproduce

**1. Install the packages** (R 4.5.3, Bioconductor 3.22):

```r
install.packages(c("data.table", "ggplot2", "ggrepel", "ggpubr", "pheatmap",
                   "survival", "survminer", "glmnet", "BiocManager"))
BiocManager::install(c("DESeq2", "limma", "clusterProfiler", "enrichplot", "ReactomePA",
                       "org.Hs.eg.db", "AnnotationDbi", "GO.db"))
```

**2. Download the data** from cBioPortal and place the files like this:

| Study | Folder | Files |
|---|---|---|
| [TCGA BRCA](https://www.cbioportal.org/study/summary?id=brca_tcga_pan_can_atlas_2018) | `Data/tcga/` | `data_mrna_seq_v2_rsem.txt`, `data_cna.txt`, `data_clinical_patient.txt` |
| [METABRIC](https://www.cbioportal.org/study/summary?id=brca_metabric) | `Data/metabric/` | `data_mrna_illumina_microarray.txt`, `data_cna.txt`, `data_clinical_patient.txt` |

**3. Run the scripts in order**, from the repository folder:

```bash
Rscript scripts/01_differential_expression.R
Rscript scripts/02_enrichment_pca_survival.R
Rscript scripts/03_validation.R
```

This takes about 10–20 minutes and needs an internet connection, because KEGG is read online.

## Notes

- cBioPortal provides RSEM estimates, not raw counts, so they are rounded to integers for DESeq2.
- `set.seed(123)` makes the LASSO split and cross-validation reproducible.
