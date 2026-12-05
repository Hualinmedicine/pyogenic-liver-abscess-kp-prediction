args <- commandArgs(TRUE)
stopifnot(length(args) >= 1L)
data <- as.data.frame(readxl::read_excel(args[1L]))
names(data)[names(data) == "K-P"] <- "kp"

binary_vars <- c(
  "sex", "dm", "surgery", "gallstones", "cholecystitis",
  "disgusting", "vomiting", "flatulence", "stomach_ache",
  "fever", "quantity", "form", "density", "boundary"
)

multi_vars <- c("location")

cat_vars <- c(binary_vars, multi_vars)

data$kp <- as.integer(as.character(data$kp))

table(data$kp, useNA = "ifany")

data[cat_vars] <- lapply(data[cat_vars], factor)

format_p <- function(p) {
  ifelse(
    is.na(p), NA,
    ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
  )
}

uni_logistic_cat <- function(var, dat) {
  
  d <- dat[, c("kp", var)]
  names(d) <- c("kp", "x")
  d <- na.omit(d)
  d$x <- droplevels(factor(d$x))
  
  lv <- levels(d$x)
  
  if (length(lv) < 2) {
    return(data.frame(
      variable = var,
      level = lv[1],
      reference = lv[1],
      n = nrow(d),
      kp_event = sum(d$kp == 1),
      OR_95CI = NA,
      p = NA,
      overall_p = NA,
      stringsAsFactors = FALSE
    ))
  }
  
  fit <- glm(kp ~ x, data = d, family = binomial)
  fit_null <- glm(kp ~ 1, data = d, family = binomial)
  
  overall_p <- anova(fit_null, fit, test = "Chisq")$`Pr(>Chi)`[2]
  
  sm <- summary(fit)$coefficients
  coef_mat <- sm[-1, , drop = FALSE]
  
  est <- coef_mat[, "Estimate"]
  se  <- coef_mat[, "Std. Error"]
  p_value <- coef_mat[, "Pr(>|z|)"]
  
  OR <- exp(est)
  CI_lower <- exp(est - 1.96 * se)
  CI_upper <- exp(est + 1.96 * se)
  
  non_ref_levels <- lv[-1]
  ref_level <- lv[1]
  
  ref_row <- data.frame(
    variable = var,
    level = ref_level,
    reference = ref_level,
    n = sum(d$x == ref_level),
    kp_event = sum(d$kp == 1 & d$x == ref_level),
    OR_95CI = "Reference",
    p = NA,
    overall_p = format_p(overall_p),
    stringsAsFactors = FALSE
  )
  
  result_rows <- data.frame(
    variable = var,
    level = non_ref_levels,
    reference = ref_level,
    n = sapply(non_ref_levels, function(z) sum(d$x == z)),
    kp_event = sapply(non_ref_levels, function(z) sum(d$kp == 1 & d$x == z)),
    OR_95CI = paste0(
      sprintf("%.3f", OR), " (",
      sprintf("%.3f", CI_lower), "-",
      sprintf("%.3f", CI_upper), ")"
    ),
    p = format_p(p_value),
    overall_p = format_p(overall_p),
    stringsAsFactors = FALSE
  )
  
  out <- rbind(ref_row, result_rows)
  return(out)
}

result_cat_uni <- do.call(
  rbind,
  lapply(cat_vars, uni_logistic_cat, dat = data)
)

print(result_cat_uni)

library(readr)
