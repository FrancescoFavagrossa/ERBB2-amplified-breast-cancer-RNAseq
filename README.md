# Transcriptomic characterisation of ERBB2-amplified breast cancer

R code for the analysis of *ERBB2*-amplified versus non-amplified breast tumours in the TCGA BRCA PanCancer Atlas cohort, with independent validation in METABRIC. The analysis covers differential expression, pathway enrichment, PCA, a heatmap, survival analysis and a LASSO-regularised Cox model.

Author: Francesco Favagrossa, University College Dublin.

## Repository organisation

```
.
├── README.md
├── .gitignore
└── scripts/
    ├── 01_tcga_deseq2.R
    ├── 02_tcga_enrich_viz_lasso.R
    └── 03_metabric_validation.R
```

Two more folders are used but are **not** in the repository (they are listed in `.gitignore`):

- `Data/` — the raw cBioPortal files, which you download yourself (see below).
- `Results/` — created by the scripts: result tables (`.csv`), intermediate R objects (`.rds`) and `Results/figures/` (`.png`).

## The scripts

The scripts must be run **in order**: each one reads what the previous one saved in `Results/`.

### `01_tcga_deseq2.R` — data preparation and differential expression

1. Imports the TCGA RNA-seq (RSEM), copy-number (GISTIC) and clinical patient files.
2. Removes rows without a gene symbol and collapses duplicated symbols, keeping the row with the highest mean expression.
3. Matches samples across the expression and CNA files and adds the clinical data (patient ID = first 12 characters of the sample barcode).
4. Defines the groups: *ERBB2* CNA > 0 = amplified, all others = non-amplified.
5. Rounds the RSEM estimates to integer counts and keeps genes with at least 10 counts in at least 10% of samples.
6. Runs DESeq2 (`~ ERBB2_status`, Wald test, amplified vs non-amplified).
7. Defines DEGs (BH-adjusted P < 0.05 and |log2FC| > 1) and the top 10 DEGs by |log2FC|.
8. Computes the variance-stabilising transformation (`vst`, `blind = FALSE`).

Outputs: `tcga_deseq2_results.csv`, `tcga_DEGs.csv`, `tcga_top10_by_foldchange.csv`, `tcga_objects.rds`.

### `02_tcga_enrich_viz_lasso.R` — enrichment, visualisation and survival

1. Volcano plot and top-10 bar plot.
2. Pathway enrichment with clusterProfiler, separately for up- and down-regulated DEGs, using all tested genes as background:
   - GO Biological Process (`enrichGO`, redundant terms merged with `simplify()`),
   - KEGG (`enrichKEGG`, read online from the KEGG API),
   - Reactome (`enrichPathway`, ReactomePA),
   - chromosomal cytobands (`enricher` with cytoband annotation from org.Hs.eg.db), to test whether DEGs cluster at 17q12.
3. PCA on the 500 most variable VST genes, coloured by *ERBB2* status and PAM50 subtype; Welch t-test of PC1 and PC2 between groups.
4. Heatmap of the top 50 DEGs (row z-scores of VST values, Ward clustering).
5. Overall survival by *ERBB2* status (Kaplan–Meier, Cox).
6. LASSO-Cox model (glmnet) on the z-scored VST expression of all DEGs:
   - internal validation on a 70/30 split stratified by event (C-index and log-rank test on the 30%),
   - final model on the full cohort (λ chosen by 10-fold cross-validated C-index),
   - univariable Cox model for each DEG (BH-corrected) and the λ at which each gene enters the model,
   - risk score and risk groups (median split), with Kaplan–Meier curves.

Outputs: enrichment tables, LASSO tables, figures, `tcga_model.rds`.

### `03_metabric_validation.R` — validation in METABRIC

1. Imports METABRIC expression (Illumina HT-12, log2 intensities), CNA and clinical data; same *ERBB2* rule (CNA > 0).
2. **Validation 1 — direction of the DEGs:** limma (`eBayes`, `trend = TRUE`), then comparison of fold-change direction for the TCGA DEGs (Spearman correlation, binomial test).
3. **Validation 2 — 17q12 amplicon:** hypergeometric test of 17q12 genes among METABRIC up-regulated genes (adj. P < 0.05, log2FC > 0.5) and box plots of eight amplicon genes.
4. **Validation 3 — pathway enrichment:** the same GO, KEGG and Reactome tests on METABRIC DEGs; a TCGA term counts as replicated if it is also significant in METABRIC.
5. **Validation 4 — survival:** Cox model and Kaplan–Meier curves of overall survival by *ERBB2* status.

Outputs: `metabric_limma.csv`, `DEG_concordance_metabric.csv`, `top10_validation.csv`, `pathway_validation_metabric.csv`, figures.

## How to reproduce the analysis

### 1. Requirements

- R 4.5.3 with Bioconductor 3.22 (the versions used for the report).
- Internet connection for KEGG (read online) and for installing packages.
- Several GB of free memory: the METABRIC expression file is about 700 MB, and DESeq2 runs on about 16,000 genes × 1,068 tumours.

Install the packages once, from the R console:

```r
install.packages(c("data.table", "ggplot2", "ggrepel", "ggpubr", "pheatmap",
                   "survival", "survminer", "glmnet", "BiocManager"))
BiocManager::install(c("DESeq2", "limma", "clusterProfiler", "enrichplot", "ReactomePA",
                       "org.Hs.eg.db", "AnnotationDbi", "GO.db"))
```

Versions used: DESeq2 1.50.2, clusterProfiler 4.18.4, ReactomePA 1.54.0, enrichplot 1.30.5, org.Hs.eg.db 3.22.0, AnnotationDbi 1.72.0, GO.db 3.22.0, limma 3.66.0, glmnet 5.2, survival 3.8-13, survminer 0.5.2, ggplot2 4.0.5, ggrepel 0.9.8, ggpubr 1.0.0, pheatmap 1.0.13, data.table 1.18.6.1.

### 2. Download the data

Both datasets are public on cBioPortal. On each study page, use the download button to get the full study archive (a `.tar.gz` file), extract it (double-click on macOS), and copy the files below into `Data/`:

| Dataset | cBioPortal study | Files | Put them in |
|---|---|---|---|
| TCGA BRCA PanCancer Atlas 2018 | [brca_tcga_pan_can_atlas_2018](https://www.cbioportal.org/study/summary?id=brca_tcga_pan_can_atlas_2018) | `data_mrna_seq_v2_rsem.txt`, `data_cna.txt`, `data_clinical_patient.txt` | `Data/tcga/` |
| METABRIC | [brca_metabric](https://www.cbioportal.org/study/summary?id=brca_metabric) | `data_mrna_illumina_microarray.txt`, `data_cna.txt`, `data_clinical_patient.txt` | `Data/metabric/` |

The folder should then look like this:

```
Data/
├── tcga/
│   ├── data_mrna_seq_v2_rsem.txt
│   ├── data_cna.txt
│   └── data_clinical_patient.txt
└── metabric/
    ├── data_mrna_illumina_microarray.txt
    ├── data_cna.txt
    └── data_clinical_patient.txt
```

### 3. Run the scripts

All paths are relative to the repository folder (`GE <- "."` at the top of each script), so the **working directory must be the repository folder**.

From a terminal, in the repository folder:

```bash
Rscript scripts/01_tcga_deseq2.R
Rscript scripts/02_tcga_enrich_viz_lasso.R
Rscript scripts/03_metabric_validation.R
```

Or in RStudio: set the working directory to the repository folder (*Session → Set Working Directory*), then open and source each script in order.

The full workflow takes roughly 10–20 minutes on a laptop; script 01 (DESeq2) and the LASSO part of script 02 take most of the time. `Results/` and `Results/figures/` are created automatically.

### 4. Where to find the results

The scripts do not print to the console. Results are in the files in `Results/` and, if you run the scripts in RStudio, in these objects:

| Object | Script | Content |
|---|---|---|
| `res`, `sig`, `top10` | 01 | DESeq2 results, DEGs, top 10 |
| `go_up`, `go_dn`, `go_dn_s`, `kegg_up`, `kegg_dn`, `reac_up`, `reac_dn`, `cy_up`, `cy_dn` | 02 | Enrichment results |
| `ve`, `pc1_p`, `pc2_p`, `pam_tab` | 02 | PCA variance explained, t-test P values, PAM50 by group |
| `cl_tab` | 02 | Heatmap clusters vs *ERBB2* status |
| `km`, `cx` | 02 | Kaplan–Meier and Cox model by *ERBB2* status (`summary(cx)`) |
| `cvfit`, `coef_df`, `top_lasso`, `c_te`, `p_te` | 02 | LASSO model, selected genes, held-out C-index and log-rank P |
| `cx_r`, `cx_c` | 02 | Cox models of the risk groups and of the continuous risk score |
| `cmp`, `r`, `dir_tab`, `bt`, `t10` | 03 | DEG direction comparison, Spearman correlation, binomial test |
| `fold_17q12`, `p_17q12`, `amp_cor` | 03 | 17q12 enrichment and amplicon correlations |
| `pv`, `pv_tab` | 03 | Pathway replication |
| `cx` | 03 | METABRIC Cox model by *ERBB2* status |

### Figures and tables in the report

| File in `Results/figures/` | Report |
|---|---|
| `Fig1_volcano.png` | Figure 1 |
| `Fig2_top10.png` | Figure 2 |
| `Fig3e_cytoband_up.png`, `Fig3a_GO_down.png`, `Fig3c_KEGG_down.png`, `Fig3d_Reactome_down.png` | Figure 3a–d |
| `Fig4_PCA.png` | Figure 4 |
| `Fig5_heatmap.png` | Figure 5 |
| `FigS1_KM_ERBB2_TCGA.png` | Figure 6 |
| `Fig6a_lasso_cv.png`, `Fig6c_KM_risk_TCGA.png` | Figure 7a–b |
| `Fig7_validation_FC.png` | Figure 8 |
| `Fig8_metabric_17q12.png` | Figure 9 |
| `FigS2_KM_ERBB2_METABRIC.png` | Figure 10 |
| `Fig3b_GO_down_tree.png` | Figure 11 (appendix) |
| `FigS3_Reactome_up.png` | Figure 12 (appendix) |
| `Fig6b_lasso_path.png` | not in the report (LASSO coefficient paths) |

| File in `Results/` | Report |
|---|---|
| `tcga_top10_by_foldchange.csv` | Table 1 |
| `lasso_top_genes.csv` | Table 2 |
| `DEG_concordance_metabric.csv`, `cytoband_enrichment.csv`, `pathway_validation_metabric.csv` | Table 3 |

## Notes

- **RSEM rounding:** cBioPortal provides RSEM expected counts, not raw counts. They are rounded to integers for DESeq2, which is an approximation.
- **KEGG:** read online at run time, so a future KEGG release could change the KEGG terms slightly. GO and cytobands come from the installed org.Hs.eg.db, and Reactome from the installed reactome.db.
- **Random seeds:** `set.seed(123)` fixes the 70/30 split and the cross-validation folds of the LASSO model, and the positions of the gene labels in the plots (`geom_text_repel`).
- **Platforms:** METABRIC is microarray data (log2 intensities), so it is analysed with limma rather than DESeq2, and fold changes are smaller than in TCGA.
