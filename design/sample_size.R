# Abscess location contributes two coefficients among 33 candidate predictors.
for (auc in c(0.65, 0.70, 0.75)) {
  fit <- pmsampsize::pmsampsize(type = "b", cstatistic = auc, parameters = 34,
                                prevalence = 237 / 344, shrinkage = 0.90,
                                seed = 123456)
  cat("\nAnticipated AUC", auc, "\n")
  print(fit)
}
