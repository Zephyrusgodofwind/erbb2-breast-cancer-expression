source("scripts/common.R")
v <- readRDS(file.path(derived, "tcga_vst.rds"))
a <- read_matrix(file.path(derived, "metabric_panel.tsv.gz"))
tc <- cohort_meta("tcga"); mb <- cohort_meta("metabric")
stopifnot(identical(colnames(v),rownames(tc)), identical(colnames(a),rownames(mb)))
e2f <- sort(Reduce(intersect, list(read_sets()[["HALLMARK_E2F_TARGETS"]], rownames(v), rownames(a))))
finite_variable <- function(x) all(is.finite(x)) && sd(x)>0
e2f <- e2f[apply(v[e2f,,drop=FALSE],1,finite_variable) & apply(a[e2f,,drop=FALSE],1,finite_variable)]
stopifnot(length(e2f)>=50)
write_tab(data.frame(gene=e2f), "validated_e2f_genes")
e2f_score <- function(mat) rowMeans(scale(t(mat[e2f,,drop=FALSE])))
panel <- function(mat, meta, cohort) {
  data.frame(SAMPLE_ID=meta$SAMPLE_ID, cohort, cna=meta$cna, group=meta$group,
             ERBB2=unname(mat["ERBB2",]), GRB7=unname(mat["GRB7",]), E2F=e2f_score(mat))
}
both <- rbind(panel(v,tc,"TCGA"), panel(a,mb,"METABRIC"))
write_tab(both, "validation_values")
compare <- function(frame, feature, high_only=FALSE) {
  if (high_only) frame <- frame[frame$cna!=1,]
  a <- frame[[feature]][frame$cna>0]
  b <- frame[[feature]][frame$cna<=0]
  a <- a[is.finite(a)]; b <- b[is.finite(b)]
  tt <- t.test(a,b,conf.level=0.95)
  data.frame(cohort=unique(frame$cohort), feature, contrast=if(high_only) "+2 vs <=0" else ">0 vs <=0",
             n_positive=length(a), n_nonpositive=length(b), mean_positive=mean(a), mean_nonpositive=mean(b),
             difference=mean(a)-mean(b), lower=tt$conf.int[1], upper=tt$conf.int[2], p=tt$p.value)
}
val <- do.call(rbind, lapply(split(both,both$cohort), function(d) {
  do.call(rbind,lapply(c("ERBB2","GRB7","E2F"), function(g) compare(d,g)))
}))
val$p_holm <- ave(val$p, val$cohort, FUN=function(p)p.adjust(p, method="holm"))
write_tab(val, "validation_tests")
strict <- do.call(rbind, lapply(split(both,both$cohort), function(d) {
  do.call(rbind,lapply(c("ERBB2","GRB7","E2F"), function(g) compare(d,g,TRUE)))
}))
write_tab(strict, "strict_amplification_sensitivity")
dose <- aggregate(both[,c("ERBB2","GRB7","E2F")], list(cohort=both$cohort,cna=both$cna), median, na.rm=TRUE)
write_tab(dose,"cna_level_medians")
# Compare different quantifications of the same patients; this is a technical check.
write_tab(data.frame(gene=c("ERBB2","GRB7"),
  spearman_rho=sapply(c("ERBB2","GRB7"), function(g)
  cor(v[g,],tc[[paste0("portal_",g)]],method="spearman",use="complete.obs")),
  n=sapply(c("ERBB2","GRB7"),function(g) sum(complete.cases(v[g,],tc[[paste0("portal_",g)]])))),"portal_crosscheck")
# Examine how the difference changes on conditioning on the TCGA intrinsic subtype.
sub <- both[both$cohort=="TCGA",]
sub$subtype <- tc[sub$SAMPLE_ID,"SUBTYPE"]
sub <- sub[!is.na(sub$subtype),]
adj <- do.call(rbind,lapply(c("ERBB2","GRB7","E2F"),function(g) {
  fit <- lm(reformulate(c("group","subtype"),response=g), sub)
  ci <- confint(fit)["grouppositive",]
  raw_fit <- lm(reformulate("group",response=g), sub)
  data.frame(feature=g,n=nobs(fit),unadjusted_same_patients=coef(raw_fit)[["grouppositive"]],effect=coef(fit)[["grouppositive"]],lower=ci[1],upper=ci[2])
}))
write_tab(adj,"tcga_subtype_sensitivity")
