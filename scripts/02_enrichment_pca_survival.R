library(DESeq2)
library(data.table)
library(ggplot2)
library(ggrepel)
library(pheatmap)
library(survival)
library(survminer)
library(glmnet)
library(AnnotationDbi)
library(org.Hs.eg.db)
library(GO.db)
library(clusterProfiler)
library(enrichplot)
library(ReactomePA)
set.seed(123)

GE      <- "."
dir_out <- file.path(GE, "Results")
dir_fig <- file.path(dir_out, "figures")
dir.create(dir_fig, recursive = TRUE, showWarnings = FALSE)

obj <- readRDS(file.path(dir_out, "tcga_objects.rds"))
vsd <- obj$vsd; meta <- obj$meta; res_df <- obj$res_df; sig <- obj$sig

col_grp <- c(NotAmplified = "#257de0", Amplified = "#f47230")
theme_set(theme_classic(base_size = 12) +
          theme(axis.text = element_text(colour = "#191919"),
                plot.title = element_text(face = "bold")))

res_df$cat <- "Not significant"
res_df$cat[!is.na(res_df$padj) & res_df$padj < 0.05 & res_df$log2FoldChange > 1]  <- "Up in ERBB2-amp"
res_df$cat[!is.na(res_df$padj) & res_df$padj < 0.05 & res_df$log2FoldChange < -1] <- "Down in ERBB2-amp"
res_df$nlp <- pmin(-log10(res_df$padj), 300)
top10 <- head(sig[order(-abs(sig$log2FoldChange)), ], 10)

p <- ggplot(res_df, aes(log2FoldChange, nlp, colour = cat)) +
  geom_point(size = 1, alpha = 0.7) +
  scale_colour_manual(values = c("Not significant" = "#c4c4c4",
                                 "Up in ERBB2-amp" = "#dc3c3d", "Down in ERBB2-amp" = "#1b64be")) +
  geom_vline(xintercept = c(-1, 1), linetype = 2, colour = "#666666") +
  geom_hline(yintercept = -log10(0.05), linetype = 2, colour = "#666666") +
  geom_text_repel(data = subset(res_df, gene %in% top10$gene), aes(label = gene),
                  colour = "#191919", size = 3.2, max.overlaps = 30, min.segment.length = 0) +
  labs(x = expression(log[2]~"fold change (ERBB2-amplified vs non-amplified)"),
       y = expression(-log[10]~"adjusted P"), colour = NULL,
       title = "Differential expression: ERBB2-amplified vs non-amplified (TCGA)") +
  theme(legend.position = "top")
ggsave(file.path(dir_fig, "Fig1_volcano.png"), p, width = 7.5, height = 6, dpi = 300)

top10$direction <- ifelse(top10$log2FoldChange > 0, "Up", "Down")
p <- ggplot(top10, aes(reorder(gene, log2FoldChange), log2FoldChange, fill = direction)) +
  geom_col(width = 0.7) + coord_flip() +
  scale_fill_manual(values = c(Up = "#dc3c3d", Down = "#1b64be")) +
  labs(x = NULL, y = expression(log[2]~"fold change"), fill = NULL,
       title = "Top 10 DEGs ranked by |log2 fold change|")
ggsave(file.path(dir_fig, "Fig2_top10.png"), p, width = 6, height = 4.5, dpi = 300)

all_genes <- res_df$gene[!is.na(res_df$padj)]
up_genes  <- sig$gene[sig$log2FoldChange > 0]
dn_genes  <- sig$gene[sig$log2FoldChange < 0]

go_up <- enrichGO(gene = up_genes, universe = all_genes, OrgDb = org.Hs.eg.db, keyType = "SYMBOL",
                  ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2,
                  minGSSize = 10, maxGSSize = 500)
go_dn <- enrichGO(gene = dn_genes, universe = all_genes, OrgDb = org.Hs.eg.db, keyType = "SYMBOL",
                  ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2,
                  minGSSize = 10, maxGSSize = 500)
go_dn_s <- clusterProfiler::simplify(go_dn, cutoff = 0.7, by = "p.adjust", select_fun = min)
fwrite(as.data.frame(go_up), file.path(dir_out, "GO_BP_up.csv"))
fwrite(as.data.frame(go_dn), file.path(dir_out, "GO_BP_down.csv"))

all_eg <- bitr(all_genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID
up_eg  <- bitr(up_genes,  fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID
dn_eg  <- bitr(dn_genes,  fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID

kegg_up <- enrichKEGG(gene = up_eg, organism = "hsa", universe = all_eg, pAdjustMethod = "BH",
                      pvalueCutoff = 0.05, qvalueCutoff = 0.2, minGSSize = 10, maxGSSize = 500)
kegg_dn <- enrichKEGG(gene = dn_eg, organism = "hsa", universe = all_eg, pAdjustMethod = "BH",
                      pvalueCutoff = 0.05, qvalueCutoff = 0.2, minGSSize = 10, maxGSSize = 500)
kegg_up <- setReadable(kegg_up, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
kegg_dn <- setReadable(kegg_dn, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")

reac_up <- enrichPathway(gene = up_eg, universe = all_eg, organism = "human", pAdjustMethod = "BH",
                         pvalueCutoff = 0.05, qvalueCutoff = 0.2, minGSSize = 10, maxGSSize = 500,
                         readable = TRUE)
reac_dn <- enrichPathway(gene = dn_eg, universe = all_eg, organism = "human", pAdjustMethod = "BH",
                         pvalueCutoff = 0.05, qvalueCutoff = 0.2, minGSSize = 10, maxGSSize = 500,
                         readable = TRUE)
fwrite(as.data.frame(kegg_up), file.path(dir_out, "KEGG_up.csv"))
fwrite(as.data.frame(kegg_dn), file.path(dir_out, "KEGG_down.csv"))
fwrite(as.data.frame(reac_up), file.path(dir_out, "Reactome_up.csv"))
fwrite(as.data.frame(reac_dn), file.path(dir_out, "Reactome_down.csv"))

cyto <- as.data.table(AnnotationDbi::select(org.Hs.eg.db, keys = all_genes,
                                            keytype = "SYMBOL", columns = "MAP"))
cyto <- unique(cyto[!is.na(MAP)])
cyto[, band := sub("\\..*$", "", MAP)]
band2gene <- unique(cyto[, .(band, SYMBOL)])
cy_up <- enricher(gene = up_genes, universe = all_genes, TERM2GENE = band2gene, pAdjustMethod = "BH",
                  pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = 5, maxGSSize = 2000)
cy_dn <- enricher(gene = dn_genes, universe = all_genes, TERM2GENE = band2gene, pAdjustMethod = "BH",
                  pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = 5, maxGSSize = 2000)
cy_tab <- rbind(data.table(set = "Up", as.data.frame(cy_up)), data.table(set = "Down", as.data.frame(cy_dn)))
fwrite(cy_tab, file.path(dir_out, "cytoband_enrichment.csv"))

p <- dotplot(go_dn_s, showCategory = 12) + ggtitle("GO BP: down in ERBB2-amplified")
ggsave(file.path(dir_fig, "Fig3a_GO_down.png"), p, width = 8, height = 6, dpi = 300)
p <- dotplot(kegg_dn, showCategory = 12) + ggtitle("KEGG: down in ERBB2-amplified")
ggsave(file.path(dir_fig, "Fig3c_KEGG_down.png"), p, width = 8, height = 6, dpi = 300)
p <- dotplot(reac_dn, showCategory = 12) + ggtitle("Reactome: down in ERBB2-amplified")
ggsave(file.path(dir_fig, "Fig3d_Reactome_down.png"), p, width = 8, height = 6, dpi = 300)
p <- dotplot(reac_up, showCategory = 12) + ggtitle("Reactome: up in ERBB2-amplified")
ggsave(file.path(dir_fig, "FigS3_Reactome_up.png"), p, width = 8, height = 6, dpi = 300)
p <- dotplot(cy_up, showCategory = 8) + ggtitle("Cytobands: up in ERBB2-amplified")
ggsave(file.path(dir_fig, "Fig3e_cytoband_up.png"), p, width = 8, height = 6, dpi = 300)

tree_go <- go_dn_s
tree_go@result$Description <- sub("\n$", "", gsub("(.{1,31})(\\s|$)", "\\1\n", tree_go@result$Description))
p <- treeplot(pairwise_termsim(tree_go), nCluster = 4, fontsize_tiplab = 3.6, fontsize_cladelab = 3.8,
              tiplab_offset = 0.35, cladelab_offset = 5, hexpand = 0.5) +
  ggtitle("GO BP: down in ERBB2-amplified")
ggsave(file.path(dir_fig, "Fig3b_GO_down_tree.png"), p, width = 12, height = 8, dpi = 300)

vmat <- assay(vsd)
top_var <- head(order(rowVars(vmat), decreasing = TRUE), 500)
pca <- prcomp(t(vmat[top_var, ]), center = TRUE, scale. = FALSE)
ve  <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
pdat <- data.frame(pca$x[, 1:3], ERBB2 = meta$ERBB2_status,
                   PAM50 = sub("BRCA_", "", meta$SUBTYPE))
pdat$PAM50[is.na(pdat$PAM50) | pdat$PAM50 == ""] <- "Unknown"

pal_pam <- c(LumA = "#257de0", LumB = "#00b894", Her2 = "#f47230", Basal = "#6a4ce2",
             Normal = "#f2a600", Unknown = "#c4c4c4")
pA <- ggplot(pdat, aes(PC1, PC2, colour = ERBB2)) + geom_point(size = 1.6, alpha = 0.75) +
  scale_colour_manual(values = col_grp) + stat_ellipse(linewidth = 0.7) +
  labs(x = paste0("PC1 (", ve[1], "%)"), y = paste0("PC2 (", ve[2], "%)"),
       colour = "ERBB2 CNA", title = "A. Coloured by ERBB2 status")
pB <- ggplot(pdat, aes(PC1, PC2, colour = PAM50)) + geom_point(size = 1.6, alpha = 0.75) +
  scale_colour_manual(values = pal_pam, na.value = "#c4c4c4") +
  labs(x = paste0("PC1 (", ve[1], "%)"), y = paste0("PC2 (", ve[2], "%)"),
       colour = "PAM50", title = "B. Coloured by PAM50 subtype")
p <- ggpubr::ggarrange(pA, pB, ncol = 2)
ggsave(file.path(dir_fig, "Fig4_PCA.png"), p, width = 12, height = 5.2, dpi = 300, bg = "white")

pc1_p <- t.test(pca$x[, "PC1"] ~ meta$ERBB2_status)$p.value
pc2_p <- t.test(pca$x[, "PC2"] ~ meta$ERBB2_status)$p.value
pam_tab <- table(pdat$PAM50, pdat$ERBB2, useNA = "ifany")

hm_genes <- head(sig$gene[order(-abs(sig$log2FoldChange))], 50)
hm <- t(scale(t(vmat[hm_genes, ])))
hm[hm > 3] <- 3; hm[hm < -3] <- -3
ann     <- data.frame(ERBB2 = meta$ERBB2_status, PAM50 = pdat$PAM50, row.names = colnames(vmat))
ann_col <- list(ERBB2 = col_grp, PAM50 = pal_pam)
png(file.path(dir_fig, "Fig5_heatmap.png"), width = 10, height = 9, units = "in", res = 300)
pheatmap(hm, annotation_col = ann, annotation_colors = ann_col, show_colnames = FALSE,
         cluster_cols = TRUE, cluster_rows = TRUE, clustering_method = "ward.D2",
         color = colorRampPalette(c("#1b64be", "#efefef", "#dc3c3d"))(101),
         breaks = seq(-3, 3, length.out = 102), fontsize_row = 7, treeheight_col = 30,
         main = sprintf("Top 50 DEGs (by |log2FC|), VST z-scores, TCGA BRCA (n = %s)",
                        format(ncol(hm), big.mark = ",")))
dev.off()
cl <- cutree(hclust(dist(t(hm)), method = "ward.D2"), 2)
cl_tab <- table(cl, meta$ERBB2_status)

meta$OS_time  <- as.numeric(meta$OS_MONTHS)
meta$OS_event <- as.numeric(sub(":.*", "", meta$OS_STATUS))
sdat <- meta[!is.na(meta$OS_time) & !is.na(meta$OS_event) & meta$OS_time > 0, ]
km <- survfit(Surv(OS_time, OS_event) ~ ERBB2_status, data = sdat)
cx <- coxph(Surv(OS_time, OS_event) ~ ERBB2_status, data = sdat)
g <- ggsurvplot(km, data = sdat, pval = TRUE, risk.table = TRUE, palette = unname(col_grp),
                legend.labs = c("Non-amplified", "ERBB2-amplified"), xlab = "Months",
                title = "TCGA overall survival by ERBB2 CNA status", ggtheme = theme_classic())
png(file.path(dir_fig, "FigS1_KM_ERBB2_TCGA.png"), width = 7, height = 6.5, units = "in", res = 300)
print(g); dev.off()

X <- scale(t(vmat[sig$gene, sdat$sample_id]))
y <- Surv(sdat$OS_time, sdat$OS_event)

set.seed(123)
censored <- which(sdat$OS_event == 0)
deaths   <- which(sdat$OS_event == 1)
idx_tr   <- c(sample(censored, round(0.7 * length(censored))), sample(deaths, round(0.7 * length(deaths))))
cv_tr  <- cv.glmnet(X[idx_tr, ], y[idx_tr], family = "cox", alpha = 1, nfolds = 10, type.measure = "C")
lp_tr  <- predict(cv_tr, X[idx_tr, ],  s = "lambda.min")[, 1]
lp_te  <- predict(cv_tr, X[-idx_tr, ], s = "lambda.min")[, 1]
c_te   <- concordance(y[-idx_tr] ~ lp_te, reverse = TRUE)$concordance
grp_te <- ifelse(lp_te > median(lp_tr), "High", "Low")
p_te   <- 1 - pchisq(survdiff(y[-idx_tr] ~ grp_te)$chisq, 1)

set.seed(123)
cvfit <- cv.glmnet(X, y, family = "cox", alpha = 1, nfolds = 10, type.measure = "C")
png(file.path(dir_fig, "Fig6a_lasso_cv.png"), width = 6.5, height = 5, units = "in", res = 300)
plot(cvfit); title("10-fold CV of LASSO-Cox (Harrell's C)", line = 2.5); dev.off()
png(file.path(dir_fig, "Fig6b_lasso_path.png"), width = 6.5, height = 5, units = "in", res = 300)
plot(cvfit$glmnet.fit, xvar = "lambda"); abline(v = log(cvfit$lambda.min), lty = 2)
title("LASSO coefficient paths", line = 2.5); dev.off()

cf <- as.matrix(coef(cvfit, s = "lambda.min")); cf <- cf[cf[, 1] != 0, , drop = FALSE]
coef_df <- data.frame(gene = rownames(cf), coef = cf[, 1], HR_per_SD = exp(cf[, 1]))
coef_df <- coef_df[order(-abs(coef_df$coef)), ]
fwrite(coef_df, file.path(dir_out, "lasso_cox_coefficients.csv"))

uni <- data.table(gene = colnames(X), HR_uni = NA_real_, lower = NA_real_, upper = NA_real_, P_uni = NA_real_)
for (i in seq_len(ncol(X))) {
  a <- summary(coxph(y ~ X[, i]))
  uni[i, c("HR_uni", "lower", "upper", "P_uni") := list(a$conf.int[1], a$conf.int[3], a$conf.int[4], a$coefficients[5])]
}
uni[, P_BH := p.adjust(P_uni, "BH")]
path <- cvfit$glmnet.fit
lambda_entry <- path$lambda[max.col(as.matrix(path$beta) != 0, ties.method = "first")]
names(lambda_entry) <- rownames(path$beta)
genes_1se <- rownames(coef(cvfit, s = "lambda.1se"))[as.vector(coef(cvfit, s = "lambda.1se")) != 0]
top_lasso <- merge(as.data.table(coef_df), uni, by = "gene")
top_lasso$lambda_entry <- lambda_entry[top_lasso$gene]
top_lasso[, in_lambda_1se := gene %in% genes_1se]
top_lasso <- top_lasso[order(-abs(coef))]
fwrite(top_lasso, file.path(dir_out, "lasso_top_genes.csv"))

sdat$risk <- as.numeric(X[, coef_df$gene, drop = FALSE] %*% coef_df$coef)
sdat$risk_grp <- factor(ifelse(sdat$risk > median(sdat$risk), "High risk", "Low risk"),
                        levels = c("Low risk", "High risk"))
cx_r <- coxph(Surv(OS_time, OS_event) ~ risk_grp, data = sdat)
cx_c <- coxph(Surv(OS_time, OS_event) ~ risk, data = sdat)

g <- ggsurvplot(survfit(Surv(OS_time, OS_event) ~ risk_grp, data = sdat), data = sdat,
                pval = TRUE, risk.table = TRUE, palette = c("#257de0", "#dc3c3d"),
                legend.labs = c("Low risk", "High risk"), xlab = "Months",
                title = "TCGA: LASSO-Cox risk score (median split)", ggtheme = theme_classic())
png(file.path(dir_fig, "Fig6c_KM_risk_TCGA.png"), width = 7, height = 6.5, units = "in", res = 300)
print(g); dev.off()

saveRDS(list(coef_df = coef_df, cvfit = cvfit, X_center = attr(X, "scaled:center"),
             X_scale = attr(X, "scaled:scale"), sdat = sdat, res_df = res_df),
        file.path(dir_out, "tcga_model.rds"))
