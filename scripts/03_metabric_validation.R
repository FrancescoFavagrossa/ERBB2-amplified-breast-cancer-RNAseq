library(data.table)
library(limma)
library(ggplot2)
library(ggrepel)
library(survival)
library(survminer)
library(AnnotationDbi)
library(org.Hs.eg.db)
library(clusterProfiler)
library(ReactomePA)
set.seed(123)

GE      <- "."
dir_mb  <- file.path(GE, "Data", "metabric")
dir_out <- file.path(GE, "Results")
dir_fig <- file.path(dir_out, "figures")
dir.create(dir_fig, recursive = TRUE, showWarnings = FALSE)

col_grp <- c(NotAmplified = "#257de0", Amplified = "#f47230")
theme_set(theme_classic(base_size = 12) + theme(plot.title = element_text(face = "bold")))
sig_tc <- fread(file.path(dir_out, "tcga_DEGs.csv"))
top10 <- head(sig_tc[order(-abs(log2FoldChange))], 10)

ex   <- fread(file.path(dir_mb, "data_mrna_illumina_microarray.txt"))
cna  <- fread(file.path(dir_mb, "data_cna.txt"))
clin <- fread(file.path(dir_mb, "data_clinical_patient.txt"), skip = 4)
ex <- ex[!is.na(Hugo_Symbol) & Hugo_Symbol != ""][, Entrez_Gene_Id := NULL]
ex[, m := rowMeans(.SD, na.rm = TRUE), .SDcols = -"Hugo_Symbol"]
setorder(ex, Hugo_Symbol, -m); ex <- ex[!duplicated(Hugo_Symbol)][, m := NULL]
E <- as.matrix(ex[, -1]); rownames(E) <- ex$Hugo_Symbol
erbb2 <- unlist(cna[Hugo_Symbol == "ERBB2", -(1:2)])
s <- intersect(intersect(colnames(E), names(erbb2)), clin$PATIENT_ID)
E <- E[, s]
E <- E[rowSums(is.na(E)) == 0, ]
meta <- data.frame(id = s, ERBB2_CNA = as.numeric(erbb2[s]))
meta$ERBB2_status <- factor(ifelse(meta$ERBB2_CNA > 0, "Amplified", "NotAmplified"),
                            levels = c("NotAmplified", "Amplified"))
meta <- cbind(meta, clin[match(s, clin$PATIENT_ID)])

design <- model.matrix(~ ERBB2_status, meta)
fit <- eBayes(lmFit(E, design), trend = TRUE)
mb <- topTable(fit, coef = "ERBB2_statusAmplified", number = Inf, sort.by = "none")
mb$gene <- rownames(mb); fwrite(mb[order(mb$adj.P.Val), ], file.path(dir_out, "metabric_limma.csv"))
cmp <- merge(sig_tc[, .(gene, log2FC_TCGA = log2FoldChange, padj_TCGA = padj)],
             data.table(gene = mb$gene, log2FC_MB = mb$logFC, padj_MB = mb$adj.P.Val), by = "gene")
cmp[, concordant := sign(log2FC_TCGA) == sign(log2FC_MB)]
cmp[, replicated := concordant & padj_MB < 0.05]
r <- cor.test(cmp$log2FC_TCGA, cmp$log2FC_MB, method = "spearman")
dir_tab <- cmp[, .(n = .N, concordant = mean(concordant), replicated = mean(replicated)), by = sign(log2FC_TCGA)]
bt <- binom.test(sum(cmp$concordant), nrow(cmp), 0.5)
t10 <- merge(top10[, .(gene, log2FC_TCGA = log2FoldChange, padj_TCGA = padj)],
             data.table(gene = mb$gene, log2FC_MB = mb$logFC, padj_MB = mb$adj.P.Val), by = "gene", all.x = TRUE)
t10 <- t10[order(-abs(log2FC_TCGA))]; fwrite(t10, file.path(dir_out, "top10_validation.csv"))
fwrite(cmp, file.path(dir_out, "DEG_concordance_metabric.csv"))

cmp[, lab := ifelse(gene %in% top10$gene, gene, NA)]
p <- ggplot(cmp, aes(log2FC_TCGA, log2FC_MB)) +
  geom_hline(yintercept = 0, colour = "#999999") + geom_vline(xintercept = 0, colour = "#999999") +
  geom_point(aes(colour = replicated), size = 1.6, alpha = 0.8) +
  scale_colour_manual(values = c(`TRUE` = "#f47230", `FALSE` = "#c4c4c4"),
                      labels = c(`TRUE` = "Concordant, METABRIC padj < 0.05", `FALSE` = "Not replicated")) +
  geom_smooth(method = "lm", se = FALSE, colour = "#191919", linewidth = 0.6) +
  geom_text_repel(aes(label = lab), size = 3.2, na.rm = TRUE, min.segment.length = 0) +
  labs(x = expression("TCGA DESeq2"~log[2]~"FC"), y = expression("METABRIC limma"~log[2]~"FC"), colour = NULL,
       title = sprintf("Validation of %d TCGA DEGs in METABRIC (Spearman rho = %.2f)", nrow(cmp), r$estimate)) +
  theme(legend.position = "top")
ggsave(file.path(dir_fig, "Fig7_validation_FC.png"), p, width = 7.5, height = 6.5, dpi = 300)

cyto <- as.data.table(suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = mb$gene, keytype = "SYMBOL", columns = "MAP")))
cyto <- unique(cyto[!is.na(MAP)])
mb_up <- mb$gene[mb$adj.P.Val < 0.05 & mb$logFC > 0.5]
N <- uniqueN(cyto$SYMBOL); band <- unique(cyto[grepl("^17q12", MAP), SYMBOL])
k <- length(intersect(mb_up, band)); n <- length(intersect(mb_up, cyto$SYMBOL))
fold_17q12 <- (k / n) / (length(band) / N)
p_17q12    <- phyper(k - 1, length(band), N - length(band), n, lower.tail = FALSE)
up_17q12   <- intersect(mb_up, band)
amp_genes <- c("ERBB2", "GRB7", "STARD3", "PGAP3", "TCAP", "PNMT", "MIEN1", "PPP1R1B")
amp_genes <- intersect(amp_genes, rownames(E))
amp_cor <- round(cor(t(E[amp_genes, ])), 2)[1, ]
long <- data.table(gene  = rep(amp_genes, each = ncol(E)),
                   expr  = as.vector(t(E[amp_genes, ])),
                   ERBB2 = rep(meta$ERBB2_status, length(amp_genes)))
p <- ggplot(long, aes(ERBB2, expr, fill = ERBB2)) + geom_boxplot(outlier.size = 0.4, width = 0.6) +
  facet_wrap(~ gene, scales = "free_y", nrow = 2) + scale_fill_manual(values = col_grp) +
  labs(x = NULL, y = expression(log[2]~"expression (Illumina)"), title = "METABRIC: 17q12 amplicon genes by ERBB2 CNA status") +
  theme(legend.position = "none", axis.text.x = element_text(angle = 30, hjust = 1))
ggsave(file.path(dir_fig, "Fig8_metabric_17q12.png"), p, width = 10, height = 5.5, dpi = 300)

mb_dn <- mb$gene[mb$adj.P.Val < 0.05 & mb$logFC < -0.5]
mb_all_eg <- bitr(mb$gene, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID
mb_up_eg  <- bitr(mb_up,   fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID
mb_dn_eg  <- bitr(mb_dn,   fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID

mb_go_dn   <- enrichGO(gene = mb_dn, universe = mb$gene, OrgDb = org.Hs.eg.db, keyType = "SYMBOL", ont = "BP",
                       pAdjustMethod = "BH", minGSSize = 10, maxGSSize = 500)
mb_kegg_dn <- enrichKEGG(gene = mb_dn_eg, organism = "hsa", universe = mb_all_eg, pAdjustMethod = "BH",
                         minGSSize = 10, maxGSSize = 500)
mb_reac_up <- enrichPathway(gene = mb_up_eg, universe = mb_all_eg, organism = "human", pAdjustMethod = "BH",
                            minGSSize = 10, maxGSSize = 500)
mb_reac_dn <- enrichPathway(gene = mb_dn_eg, universe = mb_all_eg, organism = "human", pAdjustMethod = "BH",
                            minGSSize = 10, maxGSSize = 500)

tc_go_dn   <- fread(file.path(dir_out, "GO_BP_down.csv"))[p.adjust < 0.05]
tc_kegg_dn <- fread(file.path(dir_out, "KEGG_down.csv"))[p.adjust < 0.05]
tc_reac_up <- fread(file.path(dir_out, "Reactome_up.csv"))[p.adjust < 0.05]
tc_reac_dn <- fread(file.path(dir_out, "Reactome_down.csv"))[p.adjust < 0.05]
pv <- rbind(
  data.table(database = "GO_BP", direction = "down", ID = tc_go_dn$ID, term = tc_go_dn$Description,
             padj_TCGA = tc_go_dn$p.adjust, padj_MB = as.data.frame(mb_go_dn)$p.adjust[match(tc_go_dn$ID, mb_go_dn$ID)]),
  data.table(database = "KEGG", direction = "down", ID = tc_kegg_dn$ID, term = tc_kegg_dn$Description,
             padj_TCGA = tc_kegg_dn$p.adjust, padj_MB = as.data.frame(mb_kegg_dn)$p.adjust[match(tc_kegg_dn$ID, mb_kegg_dn$ID)]),
  data.table(database = "Reactome", direction = "up", ID = tc_reac_up$ID, term = tc_reac_up$Description,
             padj_TCGA = tc_reac_up$p.adjust, padj_MB = as.data.frame(mb_reac_up)$p.adjust[match(tc_reac_up$ID, mb_reac_up$ID)]),
  data.table(database = "Reactome", direction = "down", ID = tc_reac_dn$ID, term = tc_reac_dn$Description,
             padj_TCGA = tc_reac_dn$p.adjust, padj_MB = as.data.frame(mb_reac_dn)$p.adjust[match(tc_reac_dn$ID, mb_reac_dn$ID)]))
pv[, replicated := !is.na(padj_MB) & padj_MB < 0.05]
fwrite(pv, file.path(dir_out, "pathway_validation_metabric.csv"))
pv_tab <- pv[, .(TCGA_terms = .N, replicated = sum(replicated)), by = .(database, direction)]

meta$OS_time <- as.numeric(meta$OS_MONTHS); meta$OS_event <- as.numeric(sub(":.*", "", meta$OS_STATUS))
keep <- !is.na(meta$OS_time) & !is.na(meta$OS_event) & meta$OS_time > 0
sm <- meta[keep, ]

cx <- coxph(Surv(OS_time, OS_event) ~ ERBB2_status, sm)
g <- ggsurvplot(survfit(Surv(OS_time, OS_event) ~ ERBB2_status, sm), data = sm, pval = TRUE, risk.table = TRUE,
                palette = unname(col_grp), legend.labs = c("Non-amplified", "ERBB2-amplified"),
                xlab = "Months", title = "METABRIC overall survival by ERBB2 CNA status", ggtheme = theme_classic())
png(file.path(dir_fig, "FigS2_KM_ERBB2_METABRIC.png"), width = 7, height = 6.5, units = "in", res = 300); print(g); dev.off()
