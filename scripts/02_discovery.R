source("scripts/common.R")
m <- cohort_meta("tcga")
counts_tc <- read_matrix(file.path(derived, "tcga_counts.tsv.gz"))
dds <- fit_de(counts_tc, m)
rm(counts_tc)
res <- de_result(dds)
res <- res[order(is.na(res$padj), res$padj, res$gene),]
write_tab(res, "tcga_differential_expression")
significant <- res[!is.na(res$padj) & res$padj < 0.05, ]
main <- large_de(res)
rank_abs <- order(-abs(significant$log2FoldChange), significant$padj, significant$gene)
rank_signed <- order(-significant$log2FoldChange, significant$padj, significant$gene)
write_tab(head(significant[rank_abs, ], 10), "top10_absolute_log2fc")
write_tab(head(significant[rank_signed, ], 10), "top10_signed_log2fc")
write_tab(head(significant[order(significant$log2FoldChange, significant$padj), ], 10),
          "top10_decreased")
universe <- res$gene[!is.na(res$padj)]
# VST uses the fitted mean-dispersion trend. PCA feature selection uses variance alone.
v <- assay(varianceStabilizingTransformation(dds, blind=FALSE))
rm(dds); gc()
saveRDS(v, file.path(derived, "tcga_vst.rds"), compress=FALSE)
vars <- rowVars(v)
pca_genes <- rownames(v)[order(-vars, rownames(v))[seq_len(min(500, nrow(v)))]]
pc <- prcomp(t(v[pca_genes, , drop=FALSE]), center=TRUE, scale.=FALSE, rank.=2)
pct <- 100 * pc$sdev^2 / sum(pc$sdev^2)
write_tab(data.frame(SAMPLE_ID=rownames(pc$x), pc$x[,1:2], group=m$group, cna=m$cna,
                     subtype=m$SUBTYPE), "pca_scores")
write_tab(data.frame(PC=c("PC1","PC2"), percent=pct[1:2],
                     group_r2=sapply(1:2, function(i) summary(lm(pc$x[,i] ~ m$group))$r.squared)), "pca_summary")
heat_genes <- head(significant$gene[order(significant$padj, -abs(significant$log2FoldChange),
                                         significant$gene)], 30)
write_tab(data.frame(gene=heat_genes, v[heat_genes,,drop=FALSE], check.names=FALSE), "heatmap_vst")
write_tab(data.frame(gene=pca_genes), "pca_gene_list")
write_tab(data.frame(statistic=c("prefilter_pass", "fdr_eligible", "fdr_significant",
                               "fdr_up", "fdr_down", "large_up", "large_down"),
         n=c(nrow(res), length(universe), nrow(significant), sum(significant$log2FoldChange>0),
             sum(significant$log2FoldChange<0), sum(main$log2FoldChange>0),
             sum(main$log2FoldChange<0))), "de_summary")
write_tab(as.data.frame(table(group=m$group, subtype=m$SUBTYPE, useNA="ifany")), "tcga_subtype_counts")

# Chromosomal distribution of the ranked and heatmap genes.
ann <- fread(file.path(raw_dir, "gencode.tsv"), data.table=FALSE)
ann <- ann[!duplicated(ann$gene) & !duplicated(ann$gene, fromLast=TRUE), c("gene","chrom","chromStart","chromEnd")]
ranked <- fread(file.path(tables,"top10_signed_log2fc.tsv"),data.table=FALSE)[["gene"]]
heat <- fread(file.path(tables,"heatmap_vst.tsv"),select="gene", data.table=FALSE)[["gene"]]
locations <- function(genes, list_name) {
  x <- ann[match(genes,ann$gene),]
  stopifnot(!anyNA(x$gene))
  data.frame(list=list_name,rank=seq_along(genes),x)
}
write_tab(rbind(locations(ranked,"top10_by_fold_change"),locations(heat,"heatmap_by_FDR")),
          "gene_locations")
