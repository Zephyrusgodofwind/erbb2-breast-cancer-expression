source("scripts/common.R")
r <- fread(file.path(tables, "tcga_differential_expression.tsv"), data.table=FALSE)
r <- r[!is.na(r$padj),]
universe <- r$gene
sets <- lapply(read_sets(), intersect, y=universe)
sets <- sets[lengths(sets) >= 10]
test_list <- function(de, direction) {
  hits <- de$gene[if (direction=="up") de$log2FoldChange>0 else de$log2FoldChange<0]
  do.call(rbind, lapply(names(sets), function(term) {
    shared <- sort(intersect(sets[[term]],hits))
    N <- length(universe); M <- length(sets[[term]]); n <- length(hits); k <- length(shared)
    data.frame(direction, term, overlap=k, set_size=M, n_hits=n, background=N,
               enrichment=if(n>0) k*N/(n*M) else NA_real_,
               p=phyper(k-1L,M,N-M,n,lower.tail=FALSE), genes=paste(shared,collapse=","))
  }))
}
test_threshold <- function(de, filename) {
  x <- rbind(test_list(de,"up"),test_list(de,"down"))
  x$q <- p.adjust(x$p,method="BH")
  write_tab(x[order(x$q,x$p),],filename)
}
# Two transparently reported hit definitions; within each, adjust across all 100 tests.
test_threshold(r[r$padj<0.05,], "hallmark_all_significant")
test_threshold(large_de(r), "hallmark_overrepresentation")
