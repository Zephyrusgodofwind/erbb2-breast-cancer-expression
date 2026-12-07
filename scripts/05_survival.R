source("scripts/common.R")
suppressPackageStartupMessages({library(survival); library(glmnet)})
m <- cohort_meta("tcga")
m <- m[is.finite(m$months) & m$months>0 & m$event %in% c(0,1), ]
# Balance survival events and CNA groups, and split patients before screening genes.
set.seed(41040)
strata <- interaction(m$group, m$event, drop=TRUE)
train_ids <- sort(unlist(lapply(split(seq_len(nrow(m)), strata),
                               function(ii) sample(ii, floor(0.7*length(ii))))))
train <- m[train_ids, ]; test <- m[-train_ids, ]
counts_tc <- read_matrix(file.path(derived, "tcga_counts.tsv.gz"))
dds <- fit_de(counts_tc[, rownames(train), drop=FALSE], train)
screen <- large_de(de_result(dds))
features <- sort(screen$gene)
stopifnot(length(features)>=2, identical(attr(dispersionFunction(dds),"fitType"),"parametric"))
write_tab(screen, "survival_training_screen")
x_train <- t(assay(varianceStabilizingTransformation(dds, blind=FALSE))[features,,drop=FALSE])
# Freeze the geometric reference and dispersion trend in training. Each test patient
# receives its own library-size factor without contributing to any fitted parameter.
train_counts <- counts(dds)
ref <- rowMeans(log(train_counts))
test_counts <- counts_tc[rownames(dds), rownames(test), drop=FALSE]
size_one <- function(col) {
  k <- is.finite(ref) & col>0
  exp(median(log(col[k])-ref[k]))
}
stopifnot(isTRUE(all.equal(unname(apply(train_counts,2,size_one)), unname(sizeFactors(dds)), tolerance=1e-7)))
test_dds <- DESeqDataSetFromMatrix(test_counts, test, ~ 1)
sizeFactors(test_dds) <- apply(test_counts, 2, size_one)
dispersionFunction(test_dds) <- dispersionFunction(dds)
x_test <- t(assay(varianceStabilizingTransformation(test_dds, blind=FALSE))[features,,drop=FALSE])
rm(dds,test_dds,train_counts,test_counts,counts_tc); gc()
y_train <- with(train, Surv(months, event))
fold_id <- integer(nrow(train))
for (ii in split(seq_len(nrow(train)), interaction(train$group,train$event,drop=TRUE))) {
  fold_id[ii] <- sample(rep(seq_len(10), length.out=length(ii)))
}
fit <- cv.glmnet(x_train, y_train, family="cox", alpha=1, foldid=fold_id,
                 type.measure="deviance", standardize=TRUE, nlambda=100)
write_tab(data.frame(lambda=fit$lambda, cv_deviance=fit$cvm, se=fit$cvsd, nonzero=fit$nzero), "cox_cv")
rows <- list()
for (rule in c("lambda.min","lambda.1se")) {
  b <- as.matrix(coef(fit, s=rule))
  nz <- which(b[,1] != 0)
  write_tab(data.frame(gene=rownames(b)[nz], beta=as.numeric(b[nz,1]),
                       HR_per_VST_unit=exp(as.numeric(b[nz,1]))), paste0("cox_coefficients_",rule))
  risk <- as.numeric(predict(fit, x_test, s=rule, type="link"))
  if (length(unique(risk))>1) {
    cc <- concordance(Surv(months, event) ~ risk, data=test, reverse=TRUE)
    cind <- unname(cc$concordance); se <- sqrt(unname(cc$var))
    hrfit <- coxph(Surv(months,event) ~ I(risk/sd(as.numeric(predict(fit, x_train, s=rule, type="link")))), data=test)
    hr <- unname(exp(coef(hrfit))); hrci <- unname(exp(confint(hrfit)))
  } else {cind <- 0.5; se <- 0; hr <- NA_real_; hrci <- c(NA_real_,NA_real_)}
  rows[[rule]] <- data.frame(rule, lambda=fit[[rule]], predictors=length(nz), candidates=length(features),
    train_n=nrow(train), train_events=sum(train$event), test_n=nrow(test), test_events=sum(test$event),
    C=cind, C_lower=if(length(nz)) max(0,cind-1.96*se) else NA_real_,
    C_upper=if(length(nz)) min(1,cind+1.96*se) else NA_real_, HR=hr, HR_lower=hrci[1], HR_upper=hrci[2])
  if (rule=="lambda.min") write_tab(data.frame(SAMPLE_ID=test$SAMPLE_ID, months=test$months,
                                        event=test$event, risk=risk), "heldout_scores")
}
write_tab(do.call(rbind,rows), "survival_summary")
write_tab(rbind(data.frame(SAMPLE_ID=train$SAMPLE_ID, subset="train", fold=fold_id),
                data.frame(SAMPLE_ID=test$SAMPLE_ID, subset="test", fold=NA_integer_)), "survival_split")
capture.output(sessionInfo(), file="results/R-session.txt")
