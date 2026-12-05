source("model/revision_bootstrap_core.R")
args <- commandArgs(TRUE)
stopifnot(length(args)==4L)
cfg <- default_bootstrap_config()
m <- readRDS(file.path(args[1],"fixed_original_model.rds"))
load_cohort <- function(n) {
  raw <- readxl::read_excel(args[if (n == 245) 2 else 3])
  revision_external_data(raw,m,cfg,n,NULL)
}
v <- load_cohort(245)
old <- load_cohort(202)
p <- predict_pipeline(m,v,cfg)
pold <- predict_pipeline(m,old,cfg)
archived <- read.csv(file.path(args[1],"external_predictions.csv"))
stopifnot(isTRUE(all.equal(sort(pold),sort(archived$pred_prob),tolerance=1e-10)),
          length(m$pred_training)==344, sum(old$kp)==131)
y <- v$kp
ext <- data.frame(kp=y,pred_prob=p,lp=qlogis(p))
cutoff <- 0.701
pt <- get_metrics(y,p,cutoff,cfg)
scratch <- tempfile()
dir.create(file.path(scratch,"checkpoint"),recursive=TRUE)
dir.create(args[4],recursive=TRUE,showWarnings=FALSE)
mat <- vapply(1:1000,function(b) revision_conditional(b,y,p,cutoff,cfg,20261204L,3L,file.path(scratch,"checkpoint"),"external")$values,numeric(length(pt)))
print(rowSums(is.finite(mat))); stopifnot(all(rowMeans(is.finite(mat)) >= cfg$min_valid_fraction))
ci <- t(apply(mat,1,quantile,c(.025,.975),na.rm=TRUE))
perf <- data.frame(Metric=names(pt),External=as.numeric(pt),External_CI_lower=ci[,1],External_CI_upper=ci[,2])
write.csv(perf,file.path(args[4],"performance_245.csv"),row.names=FALSE)
