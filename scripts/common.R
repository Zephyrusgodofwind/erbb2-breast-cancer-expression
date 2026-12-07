suppressPackageStartupMessages({
  library(DESeq2)
  library(data.table)
  library(matrixStats)
})
setDTthreads(2)
raw_dir <- Sys.getenv("BRCA_DATA_DIR", "data/raw")
derived <- "data/derived"
tables <- "results/tables"
dir.create(tables, showWarnings=FALSE, recursive=TRUE)
write_tab <- function(x, name) {
  fwrite(as.data.frame(x), file.path(tables, paste0(name, ".tsv")), sep="\t", na="NA")
}
read_matrix <- function(path) {
  tab <- fread(path, data.table=FALSE, check.names=FALSE)
  m <- as.matrix(tab[, -1, drop=FALSE])
  rownames(m) <- tab[[1]]
  m
}
cohort_meta <- function(cohort) {
  m <- fread(file.path(derived, paste0(cohort, "_metadata.tsv")), data.table=FALSE,
             na.strings=c("", "NA"))
  rownames(m) <- m$SAMPLE_ID
  m$group <- factor(m$group, levels=c("nonpositive", "positive"))
  m
}
fit_de <- function(counts, meta) {
  stopifnot(identical(colnames(counts), rownames(meta)), !anyDuplicated(meta$PATIENT_ID),
            all(is.finite(counts)), all(counts >= 0))
  keep <- rowSums(counts >= 10L) >= ceiling(ncol(counts) / 10)
  dds <- DESeqDataSetFromMatrix(counts[keep,,drop=FALSE], meta, ~ group)
  DESeq(dds, fitType="parametric", minReplicatesForReplace=Inf)
}
de_result <- function(dds) {
  res <- as.data.frame(results(dds, contrast=c("group", "positive", "nonpositive"), alpha=0.05))
  res$gene <- rownames(res)
  res[, c("gene","baseMean","log2FoldChange","lfcSE","stat","pvalue","padj")]
}
large_de <- function(r) {
  r[!is.na(r$padj) & r$padj < 0.05 & abs(r$log2FoldChange) >= 1, , drop=FALSE]
}
read_sets <- function() {
  s <- strsplit(readLines(file.path(raw_dir, "hallmark.gmt")), "\t", fixed=TRUE)
  setNames(lapply(s, function(x) unique(x[-c(1,2)])), vapply(s, `[[`, character(1), 1))
}
