library(data.table)
library(DESeq2)

GE       <- "."
dir_tcga <- file.path(GE, "Data", "tcga")
dir_out  <- file.path(GE, "Results")
dir_fig  <- file.path(dir_out, "figures")
dir.create(dir_fig, recursive = TRUE, showWarnings = FALSE)

rna  <- as.data.table(read.delim(file.path(dir_tcga, "data_mrna_seq_v2_rsem.txt"), check.names = FALSE))
cna  <- as.data.table(read.delim(file.path(dir_tcga, "data_cna.txt"), check.names = FALSE))
clin <- as.data.table(read.delim(file.path(dir_tcga, "data_clinical_patient.txt"), skip = 4))

rna <- rna[!is.na(Hugo_Symbol) & Hugo_Symbol != ""]
rna[, Entrez_Gene_Id := NULL]
rna[, rowmean := rowMeans(.SD, na.rm = TRUE), .SDcols = -"Hugo_Symbol"]
setorder(rna, Hugo_Symbol, -rowmean)
rna <- rna[!duplicated(Hugo_Symbol)][, rowmean := NULL]
expr <- as.matrix(rna[, -1])
rownames(expr) <- rna$Hugo_Symbol

erbb2_cna <- unlist(cna[Hugo_Symbol == "ERBB2", -(1:2)])
samples <- intersect(colnames(expr), names(erbb2_cna))

expr <- expr[, samples]
meta <- data.frame(sample_id  = samples,
                   patient_id = substr(samples, 1, 12),
                   ERBB2_CNA  = as.numeric(erbb2_cna[samples]))
meta$ERBB2_status <- factor(ifelse(meta$ERBB2_CNA > 0, "Amplified", "NotAmplified"),
                            levels = c("NotAmplified", "Amplified"))
meta <- cbind(meta, as.data.frame(clin)[match(meta$patient_id, clin$PATIENT_ID), ])
rownames(meta) <- meta$sample_id

counts <- round(expr)
keep   <- rowSums(counts >= 10) >= ceiling(0.10 * ncol(counts))
counts <- counts[keep, ]

dds <- DESeqDataSetFromMatrix(counts, colData = meta, design = ~ ERBB2_status)
dds <- DESeq(dds)
res <- results(dds, contrast = c("ERBB2_status", "Amplified", "NotAmplified"), alpha = 0.05)

res_df <- as.data.frame(res); res_df$gene <- rownames(res_df)
res_df <- res_df[order(res_df$padj), ]
fwrite(res_df, file.path(dir_out, "tcga_deseq2_results.csv"))

sig <- subset(res_df, !is.na(padj) & padj < 0.05 & abs(log2FoldChange) > 1)
top10 <- head(sig[order(-abs(sig$log2FoldChange)), ], 10)
fwrite(top10, file.path(dir_out, "tcga_top10_by_foldchange.csv"))
fwrite(sig,   file.path(dir_out, "tcga_DEGs.csv"))

vsd <- vst(dds, blind = FALSE)
saveRDS(list(dds = dds, vsd = vsd, meta = meta, res_df = res_df, sig = sig),
        file.path(dir_out, "tcga_objects.rds"))
