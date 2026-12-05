args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
source("model/revision_bootstrap_core.R")
cfg <- default_bootstrap_config()
cfg$expected_n <- 344L
cfg$expected_events <- 237L
d <- prepare_model_data(readxl::read_excel(args[1L]), cfg)$data
retained <- correlation_screen(d, cfg)$retained
design <- make_design(d, retained, cfg)$x
set.seed(123)
fold <- make_cv_folds(d$kp, d$.patient_id, cfg$nfolds, cfg$grouped_duplicate_folds)
cv <- glmnet::cv.glmnet(design, d$kp, family="binomial", foldid=fold,
                        type.measure=cfg$cv_measure, standardize=cfg$standardize)
dir.create(args[2L], recursive=TRUE, showWarnings=FALSE)
pdf(file.path(args[2L], "lasso.pdf"), width=10, height=5)
par(mfrow=c(1,2))
plot(cv$glmnet.fit, xvar="lambda")
plot(cv)
dev.off()
fit <- glm(reformulate(retained, "kp"), data=d, family=binomial())
write.csv(car::vif(fit), file.path(args[2L], "candidate_vif.csv"))
