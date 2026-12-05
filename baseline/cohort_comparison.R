args <- commandArgs(TRUE)
stopifnot(length(args) >= 1L)
data <- as.data.frame(readxl::read_excel(args[1L]))
names(data)[names(data) == "K-P"] <- "kp"

library(dplyr)
library(openxlsx)

vars <- c("sbp", "dbp", "hb", "crp", "alb", "length")

required_vars <- c("cohort", vars)

missing_vars <- setdiff(required_vars, names(data))

if (length(missing_vars) > 0) {
  stop(
    "以下变量在 data 中不存在：",
    paste(missing_vars, collapse = ", ")
  )
}

analysis_data <- data %>%
  select(all_of(required_vars)) %>%
  mutate(
    cohort = as.numeric(as.character(cohort)),
    
    across(
      all_of(vars),
      ~ suppressWarnings(as.numeric(as.character(.x)))
    )
  )

cohort_values <- sort(unique(na.omit(analysis_data$cohort)))

if (!all(cohort_values %in% c(0, 1))) {
  stop(
    "cohort必须编码为0和1。目前发现：",
    paste(cohort_values, collapse = ", ")
  )
}

t_test_result <- lapply(vars, function(v) {
  
  x0 <- analysis_data[[v]][analysis_data$cohort == 0]
  x1 <- analysis_data[[v]][analysis_data$cohort == 1]
  
  x0 <- x0[!is.na(x0)]
  x1 <- x1[!is.na(x1)]
  
  if (length(x0) < 2 || length(x1) < 2) {
    return(
      data.frame(
        Variable = v,
        Cohort_0_n = length(x0),
        Cohort_0_mean_SD = NA,
        Cohort_1_n = length(x1),
        Cohort_1_mean_SD = NA,
        Mean_difference_0_minus_1 = NA,
        CI_95_lower = NA,
        CI_95_upper = NA,
        t_value = NA,
        df = NA,
        P_value = NA,
        P_display = NA
      )
    )
  }
  
  test <- t.test(
    x0,
    x1,
    var.equal = FALSE
  )
  
  p_value <- test$p.value
  
  data.frame(
    Variable = v,
    
    Cohort_0_n = length(x0),
    Cohort_0_mean_SD = sprintf(
      "%.2f ± %.2f",
      mean(x0),
      sd(x0)
    ),
    
    Cohort_1_n = length(x1),
    Cohort_1_mean_SD = sprintf(
      "%.2f ± %.2f",
      mean(x1),
      sd(x1)
    ),
    
    Mean_difference_0_minus_1 = round(
      mean(x0) - mean(x1),
      3
    ),
    
    CI_95_lower = round(
      unname(test$conf.int[1]),
      3
    ),
    
    CI_95_upper = round(
      unname(test$conf.int[2]),
      3
    ),
    
    t_value = round(
      unname(test$statistic),
      3
    ),
    
    df = round(
      unname(test$parameter),
      3
    ),
    
    P_value = round(p_value, 4),
    
    P_display = ifelse(
      p_value < 0.001,
      "<0.001",
      sprintf("%.3f", p_value)
    )
  )
}) %>%
  bind_rows()

print(t_test_result)

library(dplyr)
library(openxlsx)

vars_non_normal <- c(
  "age", "bmi", "day", "wbc", "neu", "rbc", "plt", "pct",
  "alt", "ast", "tbil", "dbil", "bun", "crea", "fpg"
)

required_vars <- c("cohort", vars_non_normal)

missing_vars <- setdiff(required_vars, names(data))

if (length(missing_vars) > 0) {
  stop(
    "以下变量在 data 中不存在：",
    paste(missing_vars, collapse = ", ")
  )
}

analysis_data <- data %>%
  select(all_of(required_vars)) %>%
  mutate(
    cohort = as.numeric(as.character(cohort)),
    across(
      all_of(vars_non_normal),
      ~ suppressWarnings(as.numeric(as.character(.x)))
    )
  )

cohort_values <- sort(unique(na.omit(analysis_data$cohort)))

if (!all(cohort_values %in% c(0, 1))) {
  stop(
    "cohort 必须编码为0和1。目前发现：",
    paste(cohort_values, collapse = ", ")
  )
}

mann_whitney_result <- lapply(vars_non_normal, function(v) {
  
  x0 <- analysis_data[[v]][analysis_data$cohort == 0]
  x1 <- analysis_data[[v]][analysis_data$cohort == 1]
  
  x0 <- x0[!is.na(x0)]
  x1 <- x1[!is.na(x1)]
  
  if (length(x0) < 1 || length(x1) < 1) {
    return(
      data.frame(
        Variable = v,
        Cohort_0_n = length(x0),
        Cohort_0_median_IQR = NA,
        Cohort_1_n = length(x1),
        Cohort_1_median_IQR = NA,
        W_statistic = NA,
        U_statistic = NA,
        P_value = NA,
        P_display = NA
      )
    )
  }
  
  test <- wilcox.test(
    x0,
    x1,
    alternative = "two.sided",
    exact = FALSE,
    correct = FALSE
  )
  
  q0 <- quantile(x0, probs = c(0.25, 0.50, 0.75), na.rm = TRUE)
  q1 <- quantile(x1, probs = c(0.25, 0.50, 0.75), na.rm = TRUE)
  
  W_value <- unname(test$statistic)
  
  U_value <- W_value - length(x0) * (length(x0) + 1) / 2
  
  p_value <- test$p.value
  
  data.frame(
    Variable = v,
    
    Cohort_0_n = length(x0),
    Cohort_0_median_IQR = sprintf(
      "%.2f (%.2f, %.2f)",
      q0[2], q0[1], q0[3]
    ),
    
    Cohort_1_n = length(x1),
    Cohort_1_median_IQR = sprintf(
      "%.2f (%.2f, %.2f)",
      q1[2], q1[1], q1[3]
    ),
    
    W_statistic = round(W_value, 3),
    U_statistic = round(U_value, 3),
    
    P_value = round(p_value, 4),
    
    P_display = ifelse(
      p_value < 0.001,
      "<0.001",
      sprintf("%.3f", p_value)
    ),
    
    stringsAsFactors = FALSE
  )
}) %>%
  bind_rows()

print(mann_whitney_result)

library(dplyr)
library(openxlsx)

binary_vars <- c(
  "kp", "sex", "dm", "surgery", "gallstones", "cholecystitis",
  "disgusting", "vomiting", "flatulence", "stomach_ache",
  "fever", "quantity", "form", "density", "boundary"
)

required_vars <- c("cohort", binary_vars)

missing_vars <- setdiff(required_vars, names(data))

if (length(missing_vars) > 0) {
  stop(
    "以下变量在 data 中不存在：",
    paste(missing_vars, collapse = ", ")
  )
}

analysis_data <- data %>%
  select(all_of(required_vars)) %>%
  mutate(
    cohort = as.numeric(as.character(cohort)),
    across(
      all_of(binary_vars),
      ~ as.numeric(as.character(.x))
    )
  )

cohort_values <- sort(unique(na.omit(analysis_data$cohort)))

if (!all(cohort_values %in% c(0, 1))) {
  stop(
    "cohort必须编码为0和1。目前发现：",
    paste(cohort_values, collapse = ", ")
  )
}

invalid_binary_vars <- binary_vars[
  sapply(binary_vars, function(v) {
    values <- unique(na.omit(analysis_data[[v]]))
    !all(values %in% c(0, 1))
  })
]

if (length(invalid_binary_vars) > 0) {
  warning(
    "以下变量并非严格编码为0/1，请检查：",
    paste(invalid_binary_vars, collapse = ", ")
  )
}

chi_square_result <- lapply(binary_vars, function(v) {
  
  df <- analysis_data %>%
    select(cohort, all_of(v)) %>%
    filter(
      !is.na(cohort),
      !is.na(.data[[v]])
    )
  
  cohort_factor <- factor(df$cohort, levels = c(0, 1))
  variable_factor <- factor(df[[v]], levels = c(0, 1))
  
  tab <- table(cohort_factor, variable_factor)
  
  n0 <- sum(tab["0", ])
  n1 <- sum(tab["1", ])
  
  event0 <- tab["0", "1"]
  event1 <- tab["1", "1"]
  
  nonevent0 <- tab["0", "0"]
  nonevent1 <- tab["1", "0"]
  
  if (nrow(tab) < 2 ||
      ncol(tab) < 2 ||
      sum(rowSums(tab) > 0) < 2 ||
      sum(colSums(tab) > 0) < 2) {
    
    return(
      data.frame(
        Variable = v,
        Cohort_0_n = n0,
        Cohort_0_level_0 = sprintf(
          "%d (%.2f%%)",
          nonevent0,
          ifelse(n0 > 0, nonevent0 / n0 * 100, NA)
        ),
        Cohort_0_level_1 = sprintf(
          "%d (%.2f%%)",
          event0,
          ifelse(n0 > 0, event0 / n0 * 100, NA)
        ),
        Cohort_1_n = n1,
        Cohort_1_level_0 = sprintf(
          "%d (%.2f%%)",
          nonevent1,
          ifelse(n1 > 0, nonevent1 / n1 * 100, NA)
        ),
        Cohort_1_level_1 = sprintf(
          "%d (%.2f%%)",
          event1,
          ifelse(n1 > 0, event1 / n1 * 100, NA)
        ),
        Chi_square = NA,
        df = NA,
        Minimum_expected_count = NA,
        Expected_count_below_5 = NA,
        P_value = NA,
        P_display = NA,
        Note = "变量无变异或某组无有效数据"
      )
    )
  }
  
  test <- suppressWarnings(
    chisq.test(
      tab,
      correct = FALSE
    )
  )
  
  min_expected <- min(test$expected)
  expected_below_5 <- any(test$expected < 5)
  p_value <- test$p.value
  
  data.frame(
    Variable = v,
    
    Cohort_0_n = n0,
    
    Cohort_0_level_0 = sprintf(
      "%d (%.2f%%)",
      nonevent0,
      nonevent0 / n0 * 100
    ),
    
    Cohort_0_level_1 = sprintf(
      "%d (%.2f%%)",
      event0,
      event0 / n0 * 100
    ),
    
    Cohort_1_n = n1,
    
    Cohort_1_level_0 = sprintf(
      "%d (%.2f%%)",
      nonevent1,
      nonevent1 / n1 * 100
    ),
    
    Cohort_1_level_1 = sprintf(
      "%d (%.2f%%)",
      event1,
      event1 / n1 * 100
    ),
    
    Chi_square = round(
      unname(test$statistic),
      3
    ),
    
    df = unname(test$parameter),
    
    Minimum_expected_count = round(
      min_expected,
      3
    ),
    
    Expected_count_below_5 = ifelse(
      expected_below_5,
      "Yes",
      "No"
    ),
    
    P_value = round(p_value, 4),
    
    P_display = ifelse(
      p_value < 0.001,
      "<0.001",
      sprintf("%.3f", p_value)
    ),
    
    Note = ifelse(
      expected_below_5,
      "存在理论频数<5，建议核查Fisher精确检验",
      "Pearson chi-square test"
    ),
    
    stringsAsFactors = FALSE
  )
}) %>%
  bind_rows()

print(chi_square_result)

data$location <- factor(
  data$location,
  levels = c(1, 2, 3),
  labels = c("右叶", "左叶", "双侧叶")
)

data$cohort <- factor(
  data$cohort,
  levels = c(0, 1),
  labels = c("训练队列", "外部验证队列")
)

tab <- table(
  data$location,
  data$cohort,
  useNA = "no"
)

print(tab)

chi_res <- chisq.test(
  tab,
  correct = FALSE
)

print(chi_res$expected)

prop_tab <- prop.table(
  tab,
  margin = 2
) * 100

result <- data.frame(
  Location = rownames(tab),
  
  训练队列 = paste0(
    tab[, "训练队列"],
    " (",
    sprintf("%.2f", prop_tab[, "训练队列"]),
    "%)"
  ),
  
  外部验证队列 = paste0(
    tab[, "外部验证队列"],
    " (",
    sprintf("%.2f", prop_tab[, "外部验证队列"]),
    "%)"
  ),
  
  Chi_square = c(
    round(as.numeric(chi_res$statistic), 3),
    rep(NA, nrow(tab) - 1)
  ),
  
  df = c(
    as.numeric(chi_res$parameter),
    rep(NA, nrow(tab) - 1)
  ),
  
  P_value = c(
    ifelse(
      chi_res$p.value < 0.001,
      "<0.001",
      sprintf("%.3f", chi_res$p.value)
    ),
    rep("", nrow(tab) - 1)
  ),
  
  stringsAsFactors = FALSE
)

library(readr)

print(result)

continuous_vars <- c(
  "age", "bmi", "sbp", "dbp", "day",
  "wbc", "neu", "rbc", "hb", "plt",
  "crp", "pct", "alt", "ast", "alb",
  "tbil", "dbil", "bun", "crea", "fpg",
  "length"
)

binary_vars <- c(
  "kp", "sex", "dm", "surgery", "gallstones", "cholecystitis",
  "disgusting", "vomiting", "flatulence", "stomach_ache",
  "fever", "quantity", "form", "density", "boundary"
)

multicategory_vars <- c("location")

all_vars <- c(
  continuous_vars,
  binary_vars,
  multicategory_vars
)

required_vars <- c("cohort", all_vars)

missing_vars <- setdiff(required_vars, names(data))

if (length(missing_vars) > 0) {
  stop(
    "以下变量在 data 中不存在：",
    paste(missing_vars, collapse = ", ")
  )
}

smd_data <- data[, required_vars, drop = FALSE]

cohort_char <- as.character(smd_data$cohort)

cohort_char[cohort_char %in% c("训练队列", "Cohort 0")] <- "0"
cohort_char[cohort_char %in% c("外部验证队列", "Cohort 1")] <- "1"

smd_data$cohort <- suppressWarnings(as.numeric(cohort_char))

if (!all(na.omit(unique(smd_data$cohort)) %in% c(0, 1))) {
  stop("cohort必须编码为0和1。")
}

smd_data[continuous_vars] <- lapply(
  smd_data[continuous_vars],
  function(x) suppressWarnings(as.numeric(as.character(x)))
)

calc_smd_continuous <- function(x, group) {
  
  valid <- !is.na(x) & !is.na(group)
  x <- x[valid]
  group <- group[valid]
  
  x0 <- x[group == 0]
  x1 <- x[group == 1]
  
  if (length(x0) < 2 || length(x1) < 2) {
    return(NA_real_)
  }
  
  mean0 <- mean(x0)
  mean1 <- mean(x1)
  
  sd0 <- sd(x0)
  sd1 <- sd(x1)
  
  pooled_sd <- sqrt((sd0^2 + sd1^2) / 2)
  
  if (is.na(pooled_sd) || pooled_sd == 0) {
    return(NA_real_)
  }
  
  abs(mean1 - mean0) / pooled_sd
}

calc_smd_binary <- function(x, group) {
  
  x_char <- as.character(x)
  
  x_char[x_char %in% c("否", "无", "No", "NO", "非KP组")] <- "0"
  x_char[x_char %in% c("是", "有", "Yes", "YES", "KP组")] <- "1"
  
  x_num <- suppressWarnings(as.numeric(x_char))
  
  valid <- !is.na(x_num) & !is.na(group)
  x_num <- x_num[valid]
  group <- group[valid]
  
  x0 <- x_num[group == 0]
  x1 <- x_num[group == 1]
  
  if (length(x0) == 0 || length(x1) == 0) {
    return(NA_real_)
  }
  
  p0 <- mean(x0 == 1)
  p1 <- mean(x1 == 1)
  
  pooled_variance <- (
    p0 * (1 - p0) +
      p1 * (1 - p1)
  ) / 2
  
  if (pooled_variance == 0) {
    if (p0 == p1) {
      return(0)
    } else {
      return(NA_real_)
    }
  }
  
  abs(p1 - p0) / sqrt(pooled_variance)
}

calc_smd_multicategory <- function(x, group) {
  
  valid <- !is.na(x) & !is.na(group)
  x <- droplevels(factor(x[valid]))
  group <- group[valid]
  
  levels_x <- levels(x)
  
  if (
    length(levels_x) < 2 ||
    length(unique(group)) < 2
  ) {
    return(NA_real_)
  }
  
  used_levels <- levels_x[-length(levels_x)]
  
  make_indicator <- function(values, levels_used) {
    sapply(
      levels_used,
      function(level_value) as.numeric(values == level_value)
    )
  }
  
  z <- make_indicator(x, used_levels)
  
  z <- as.matrix(z)
  
  z0 <- z[group == 0, , drop = FALSE]
  z1 <- z[group == 1, , drop = FALSE]
  
  if (nrow(z0) == 0 || nrow(z1) == 0) {
    return(NA_real_)
  }
  
  p0 <- colMeans(z0)
  p1 <- colMeans(z1)
  
  cov0 <- cov(z0)
  cov1 <- cov(z1)
  
  cov0 <- as.matrix(cov0)
  cov1 <- as.matrix(cov1)
  
  pooled_cov <- (cov0 + cov1) / 2
  difference <- matrix(p1 - p0, ncol = 1)
  
  eigen_result <- eigen(
    pooled_cov,
    symmetric = TRUE
  )
  
  tolerance <- max(dim(pooled_cov)) *
    max(abs(eigen_result$values)) *
    .Machine$double.eps
  
  inverse_values <- ifelse(
    eigen_result$values > tolerance,
    1 / eigen_result$values,
    0
  )
  
  generalized_inverse <-
    eigen_result$vectors %*%
    diag(inverse_values, nrow = length(inverse_values)) %*%
    t(eigen_result$vectors)
  
  smd_squared <- as.numeric(
    t(difference) %*%
      generalized_inverse %*%
      difference
  )
  
  sqrt(max(smd_squared, 0))
}

continuous_result <- do.call(
  rbind,
  lapply(continuous_vars, function(v) {
    
    data.frame(
      Variable = v,
      Variable_type = "Continuous",
      SMD = calc_smd_continuous(
        smd_data[[v]],
        smd_data$cohort
      ),
      stringsAsFactors = FALSE
    )
  })
)

binary_result <- do.call(
  rbind,
  lapply(binary_vars, function(v) {
    
    data.frame(
      Variable = v,
      Variable_type = "Binary",
      SMD = calc_smd_binary(
        smd_data[[v]],
        smd_data$cohort
      ),
      stringsAsFactors = FALSE
    )
  })
)

multicategory_result <- do.call(
  rbind,
  lapply(multicategory_vars, function(v) {
    
    data.frame(
      Variable = v,
      Variable_type = "Multicategorical",
      SMD = calc_smd_multicategory(
        smd_data[[v]],
        smd_data$cohort
      ),
      stringsAsFactors = FALSE
    )
  })
)

smd_result <- rbind(
  continuous_result,
  binary_result,
  multicategory_result
)

smd_result$SMD <- round(smd_result$SMD, 3)

smd_result$Interpretation <- ifelse(
  is.na(smd_result$SMD),
  "无法计算",
  ifelse(
    smd_result$SMD < 0.1,
    "差异较小",
    ifelse(
      smd_result$SMD < 0.2,
      "轻度差异",
      "差异较明显"
    )
  )
)

print(smd_result)

library(openxlsx)

print(smd_result)
