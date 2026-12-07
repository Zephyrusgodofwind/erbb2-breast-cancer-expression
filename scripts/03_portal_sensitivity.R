source("scripts/common.R")
suppressPackageStartupMessages(library(limma))
m <- cohort_meta("tcga")
de <- fread(file.path(tables, "tcga_differential_expression.tsv"), data.table=FALSE)
portal <- fread(file.path(raw_dir, "tcga", "data_mrna_seq_v2_rsem.txt"), data.table=FALSE,
                check.names=FALSE, na.strings=c("", "NA"))
symbol <- portal[[1]]
keep <- !is.na(symbol) & !duplicated(symbol) & !duplicated(symbol,fromLast=TRUE) & symbol %in% de$gene
x <- as.matrix(portal[keep, m$SAMPLE_ID, drop=FALSE]); rownames(x) <- symbol[keep]
rm(portal)
stopifnot(all(is.finite(x)), all(x>=0))
fit <- eBayes(lmFit(log2(1+x),model.matrix(~group, data=m)),trend=TRUE)
lmres <- topTable(fit,coef="grouppositive",number=Inf,sort.by="none")
z <- merge(de, data.frame(gene=rownames(lmres), portal_log2_difference=lmres$logFC,
                          portal_p=lmres$P.Value, portal_q=lmres$adj.P.Val),by="gene")
write_tab(z,"portal_sensitivity_genes")
large <- large_de(z)
write_tab(data.frame(tested=nrow(z),rho=cor(z$log2FoldChange,z$portal_log2_difference,
                                           method="spearman",use="complete.obs"),
                     n_large=nrow(large), concordant=sum(sign(large$log2FoldChange)==sign(large$portal_log2_difference)),
                     concordant_fdr=sum(sign(large$log2FoldChange)==sign(large$portal_log2_difference) &
                                               large$portal_q<0.05,na.rm=TRUE)), "portal_sensitivity_summary")
