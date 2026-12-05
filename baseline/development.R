args <- commandArgs(TRUE)
stopifnot(length(args) >= 1L)
data <- as.data.frame(readxl::read_excel(args[1L]))
names(data)[names(data) == "K-P"] <- "kp"

cont_vars <- c("age", "bmi", "sbp", "dbp", "day",
  "wbc", "neu", "rbc", "hb", "plt",
  "crp", "pct", "alt", "ast", "alb",
  "tbil", "dbil", "bun", "crea", "fpg", "length")

ks_results <- lapply(cont_vars, function(var) {
  
  x <- data[[var]]
  x <- as.numeric(x)
  x <- x[!is.na(x)]
  
  z <- (x - mean(x)) / sd(x)
  
  ks <- suppressWarnings(ks.test(z, "pnorm"))
  
  data.frame(
    variable = var,
    n = length(x),
    statistic = as.numeric(ks$statistic),
    p_value = ks$p.value,
    normality = ifelse(ks$p.value >= 0.05, "近似正态分布", "非正态分布")
  )
})

ks_results <- do.call(rbind, ks_results)

ks_results
vars <- c("bmi","sbp", "dbp", "rbc", "hb", "crp", "alb", "length")

group_var <- "kp"   # 如果你的分组变量不是kp，在这里改

missing_vars <- setdiff(c(group_var, vars), names(data))
if (length(missing_vars) > 0) {
  stop("data中找不到以下变量：", paste(missing_vars, collapse = ", "))
}

g_chr <- trimws(as.character(data[[group_var]]))

data$kp_group <- ifelse(
  g_chr %in% c("1", "有", "是", "阳性", "KP", "kp", "KP组"),
  "KP组",
  ifelse(
    g_chr %in% c("0", "无", "否", "阴性", "非KP", "nonKP", "非KP组"),
    "非KP组",
    NA
  )
)

print(table(data$kp_group, useNA = "ifany"))

to_num <- function(x) {
  if (is.data.frame(x)) x <- x[[1]]
  if (is.list(x)) x <- unlist(x)
  if (is.factor(x)) x <- as.character(x)
  x <- gsub(",", "", as.character(x))
  suppressWarnings(as.numeric(x))
}

fmt_mean_sd <- function(x, digits = 2) {
  if (length(x) == 0) return(NA_character_)
  paste0(
    sprintf(paste0("%.", digits, "f"), mean(x, na.rm = TRUE)),
    "±",
    sprintf(paste0("%.", digits, "f"), sd(x, na.rm = TRUE))
  )
}

fmt_p <- function(p) {
  if (is.na(p)) {
    return(NA_character_)
  } else if (p < 0.001) {
    return("<0.001")
  } else {
    return(sprintf("%.3f", p))
  }
}

one_t_test <- function(v) {
  
  x <- to_num(data[[v]][data$kp_group == "KP组"])
  y <- to_num(data[[v]][data$kp_group == "非KP组"])
  
  x <- x[!is.na(x)]
  y <- y[!is.na(y)]
  
  if (length(x) < 2 | length(y) < 2) {
    return(data.frame(
      变量 = v,
      KP组_n = length(x),
      KP组_均值标准差 = fmt_mean_sd(x),
      非KP组_n = length(y),
      非KP组_均值标准差 = fmt_mean_sd(y),
      方差齐性P值 = NA,
      检验方法 = NA,
      t值 = NA,
      P值 = NA,
      check.names = FALSE
    ))
  }
  
  var_p <- tryCatch(
    var.test(x, y)$p.value,
    error = function(e) NA_real_
  )
  
  var_equal <- ifelse(!is.na(var_p) & var_p >= 0.05, TRUE, FALSE)
  
  tt <- t.test(x, y, var.equal = var_equal)
  
  data.frame(
    变量 = v,
    KP组_n = length(x),
    KP组_均值标准差 = fmt_mean_sd(x),
    非KP组_n = length(y),
    非KP组_均值标准差 = fmt_mean_sd(y),
    方差齐性P值 = fmt_p(var_p),
    检验方法 = ifelse(var_equal, "Student t检验", "Welch t检验"),
    t值 = round(unname(tt$statistic), 3),
    P值 = fmt_p(tt$p.value),
    check.names = FALSE
  )
}

ttest_result <- do.call(rbind, lapply(vars, one_t_test))

print(ttest_result)

vars_non_normal <- c(
  "age",  "day", "wbc", "neu", "plt", "pct",
  "alt", "ast", "tbil", "dbil", "bun", "crea", "fpg"
)

missing_cols <- setdiff(c(group_var, vars_non_normal), names(data))
if (length(missing_cols) > 0) {
  stop("以下变量在 data 中不存在，请检查变量名：",
       paste(missing_cols, collapse = ", "))
}

fmt_num <- function(x, digits = 2) {
  ifelse(is.na(x), NA, formatC(x, format = "f", digits = digits))
}

fmt_median_iqr <- function(x, digits = 2) {
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA)
  
  med <- median(x, na.rm = TRUE)
  q1  <- quantile(x, 0.25, na.rm = TRUE, names = FALSE)
  q3  <- quantile(x, 0.75, na.rm = TRUE, names = FALSE)
  
  paste0(
    fmt_num(med, digits), " (",
    fmt_num(q1, digits), ", ",
    fmt_num(q3, digits), ")"
  )
}

mw_test_one <- function(var) {
  
  df <- data.frame(
    group = data[[group_var]],
    value = data[[var]]
  )
  
  df$value <- suppressWarnings(as.numeric(as.character(df$value)))
  
  df <- df[complete.cases(df), ]
  
  g_chr <- trimws(as.character(df$group))
  
  if (all(g_chr %in% c("0", "1"))) {
    df$group <- factor(g_chr,
                       levels = c("0", "1"),
                       labels = c("非KP组", "KP组"))
  } else {
    df$group <- factor(g_chr)
  }
  
  df$group <- droplevels(df$group)
  
  if (nlevels(df$group) != 2) {
    return(data.frame(
      变量 = var,
      非KP组_n = NA,
      非KP组_中位数四分位数 = NA,
      KP组_n = NA,
      KP组_中位数四分位数 = NA,
      Z值 = NA,
      P值 = NA,
      P值显示 = NA
    ))
  }
  
  lev <- levels(df$group)
  
  x_nonkp <- df$value[df$group == lev[1]]
  x_kp    <- df$value[df$group == lev[2]]
  
  n_nonkp <- length(x_nonkp)
  n_kp    <- length(x_kp)
  
  wt <- wilcox.test(
    x_kp, x_nonkp,
    exact = FALSE,
    correct = FALSE
  )
  
  p_value <- wt$p.value
  
  x_all <- c(x_kp, x_nonkp)
  ranks <- rank(x_all, ties.method = "average")
  
  n1 <- length(x_kp)
  n2 <- length(x_nonkp)
  N  <- n1 + n2
  
  R1 <- sum(ranks[1:n1])
  U1 <- R1 - n1 * (n1 + 1) / 2
  
  mean_U <- n1 * n2 / 2
  
  tie_table <- table(x_all)
  tie_sum <- sum(as.numeric(tie_table)^3 - as.numeric(tie_table))
  
  var_U <- n1 * n2 / 12 * ((N + 1) - tie_sum / (N * (N - 1)))
  
  z_value <- (U1 - mean_U) / sqrt(var_U)
  
  data.frame(
    变量 = var,
    非KP组_n = n_nonkp,
    非KP组_中位数四分位数 = fmt_median_iqr(x_nonkp, digits = 2),
    KP组_n = n_kp,
    KP组_中位数四分位数 = fmt_median_iqr(x_kp, digits = 2),
    Z值 = round(z_value, 3),
    P值 = signif(p_value, 4),
    P值显示 = ifelse(p_value < 0.001, "<0.001", sprintf("%.3f", p_value)),
    row.names = NULL
  )
}

mw_results <- do.call(
  rbind,
  lapply(vars_non_normal, mw_test_one)
)

print(mw_results)

group_var <- "kp"   # 是否KP分组变量名，如不是kp请修改

binary_vars <- c(
  "sex", "dm", "surgery", "gallstones", "cholecystitis",
  "disgusting", "vomiting", "flatulence", "stomach_ache",
  "fever", "quantity", "form", "density", "boundary"
)

var_labels <- c(
  sex = "性别",
  dm = "糖尿病史",
  surgery = "腹部手术史",
  gallstones = "胆结石史",
  cholecystitis = "胆囊炎史",
  disgusting = "恶心",
  vomiting = "呕吐",
  flatulence = "腹胀",
  stomach_ache = "腹痛",
  fever = "发热",
  quantity = "脓肿数量",
  form = "脓肿形态",
  density = "脓肿密度",
  boundary = "脓肿边界"
)

level_labels <- list(
  sex = c("0" = "女", "1" = "男"),
  dm = c("0" = "无", "1" = "有"),
  surgery = c("0" = "无", "1" = "有"),
  gallstones = c("0" = "无", "1" = "有"),
  cholecystitis = c("0" = "无", "1" = "有"),
  disgusting = c("0" = "无", "1" = "有"),
  vomiting = c("0" = "无", "1" = "有"),
  flatulence = c("0" = "无", "1" = "有"),
  stomach_ache = c("0" = "无", "1" = "有"),
  fever = c("0" = "无", "1" = "有"),
  quantity = c("0" = "单发", "1" = "多发"),
  form = c("0" = "规则", "1" = "不规则"),
  density = c("0" = "均匀", "1" = "不均匀"),
  boundary = c("0" = "清", "1" = "不清")
)

need_vars <- c(group_var, binary_vars)
miss_vars <- setdiff(need_vars, names(data))

if (length(miss_vars) > 0) {
  stop("以下变量在data中不存在：", paste(miss_vars, collapse = ", "))
}

fmt_np <- function(n, denom) {
  if (is.na(denom) || denom == 0) return(NA_character_)
  sprintf("%d (%.2f%%)", n, 100 * n / denom)
}

fmt_p <- function(p) {
  if (is.na(p)) return(NA_character_)
  if (p < 0.001) return("<0.001")
  sprintf("%.3f", p)
}

chisq_one_var <- function(var) {
  
  df <- data[, c(group_var, var)]
  df <- df[complete.cases(df), ]
  
  df[[group_var]] <- trimws(as.character(df[[group_var]]))
  df[[var]] <- trimws(as.character(df[[var]]))
  
  df[[group_var]] <- factor(df[[group_var]], levels = c("0", "1"))
  df[[var]] <- factor(df[[var]], levels = c("0", "1"))
  
  tab <- table(df[[var]], df[[group_var]])
  
  chi <- suppressWarnings(chisq.test(tab, correct = FALSE))
  
  denom_nonkp <- sum(tab[, "0"])
  denom_kp    <- sum(tab[, "1"])
  
  out <- data.frame(
    variable = var,
    variable_label = unname(var_labels[var]),
    level = c("0", "1"),
    level_label = c(level_labels[[var]]["0"], level_labels[[var]]["1"]),
    non_KP = c(
      fmt_np(tab["0", "0"], denom_nonkp),
      fmt_np(tab["1", "0"], denom_nonkp)
    ),
    KP = c(
      fmt_np(tab["0", "1"], denom_kp),
      fmt_np(tab["1", "1"], denom_kp)
    ),
    X2 = round(unname(chi$statistic), 3),
    p_value = chi$p.value,
    p = fmt_p(chi$p.value),
    min_expected_count = round(min(chi$expected), 3),
    test_note = ifelse(
      min(chi$expected) < 5,
      "理论频数<5，卡方结果需谨慎，可补充Fisher精确检验",
      "Pearson卡方检验"
    ),
    stringsAsFactors = FALSE
  )
  
  return(out)
}

chisq_result <- do.call(
  rbind,
  lapply(binary_vars, chisq_one_var)
)

print(chisq_result)

data$location <- factor(
  data$location,
  levels = c(1, 2, 3),
  labels = c("右叶", "左叶", "双侧叶")
)

data$kp <- factor(
  data$kp,
  levels = c(0, 1),
  labels = c("非KP组", "KP组")
)

tab <- table(data$location, data$kp)

print(tab)

chi_res <- chisq.test(tab, correct = FALSE)

prop_tab <- prop.table(tab, margin = 2) * 100

result <- data.frame(
  location = rownames(tab),
  非KP组 = paste0(tab[, "非KP组"], " (", sprintf("%.2f", prop_tab[, "非KP组"]), "%)"),
  KP组 = paste0(tab[, "KP组"], " (", sprintf("%.2f", prop_tab[, "KP组"]), "%)"),
  X2 = round(as.numeric(chi_res$statistic), 3),
  p值 = ifelse(
    chi_res$p.value < 0.001,
    "<0.001",
    sprintf("%.3f", chi_res$p.value)
  )
)

library(readr)

print(result)
