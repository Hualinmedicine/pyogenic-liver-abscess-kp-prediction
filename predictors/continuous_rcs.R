args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
data <- as.data.frame(readxl::read_excel(args[1L]))
names(data)[names(data) == "K-P"] <- "kp"
dir.create(args[2L], recursive=TRUE, showWarnings=FALSE)
setwd(args[2L])

library(rms)
library(ggplot2)
library(dplyr)
library(readr)
library(patchwork)

y_var <- "kp"

rcs_vars <- c(
  "age", "bmi", "sbp", "dbp", "day",
  "wbc", "neu", "rbc", "hb", "plt",
  "crp", "pct", "alt", "ast", "alb",
  "tbil", "dbil", "bun", "crea", "fpg",
  "length"
)

var_labels <- c(
  age    = "Age",
  bmi    = "BMI",
  sbp    = "SBP",
  dbp    = "DBP",
  day    = "Disease duration",
  wbc    = "WBC",
  neu    = "NEU",
  rbc    = "RBC",
  hb     = "Hb",
  plt    = "PLT",
  crp    = "CRP",
  pct    = "PCT",
  alt    = "ALT",
  ast    = "AST",
  alb    = "ALB",
  tbil   = "TBIL",
  dbil   = "DBIL",
  bun    = "BUN",
  crea   = "Crea",
  fpg    = "FPG",
  length = "Maximum abscess diameter"
)

out_dir <- file.path(
  getwd(),
  "RCS_results"
)

plot_dir <- file.path(
  out_dir,
  "individual_plots"
)

dir.create(
  out_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

dir.create(
  plot_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

cat(
  "RCS results will be saved in:\n",
  normalizePath(out_dir, mustWork = FALSE),
  "\n\n"
)

format_p <- function(p) {
  
  if (length(p) == 0 || is.na(p)) {
    
    return("NA")
    
  } else if (p < 0.001) {
    
    return("<0.001")
    
  } else {
    
    return(sprintf("%.3f", p))
  }
}

to_numeric <- function(x) {
  
  if (is.factor(x)) {
    x <- as.character(x)
  }
  
  suppressWarnings(
    as.numeric(x)
  )
}

old_datadist <- getOption("datadist")

run_rcs_one <- function(x_var) {
  
  cat("Running RCS for:", x_var, "\n")
  
  tryCatch({

    dat_i <- data[, c(y_var, x_var)]
    
    names(dat_i) <- c(
      "outcome",
      "x"
    )
    
    dat_i$outcome <- to_numeric(dat_i$outcome)
    dat_i$x <- to_numeric(dat_i$x)
    
    dat_i <- dat_i[
      complete.cases(dat_i) &
        is.finite(dat_i$outcome) &
        is.finite(dat_i$x),
    ]

    if (nrow(dat_i) == 0) {
      stop("删除缺失值后没有可用于分析的数据。")
    }

    if (!all(dat_i$outcome %in% c(0, 1))) {
      stop(
        paste0(
          "Outcome variable must be coded as 0 and 1. ",
          "Current values: ",
          paste(
            sort(unique(dat_i$outcome)),
            collapse = ", "
          )
        )
      )
    }
    
    if (length(unique(dat_i$outcome)) < 2) {
      stop("Outcome variable contains only one category.")
    }

    if (length(unique(dat_i$x)) < 5) {
      stop(
        "Fewer than 5 unique values; RCS is not suitable."
      )
    }

    dd_rcs <- datadist(dat_i)
    
    assign(
      "dd_rcs",
      dd_rcs,
      envir = .GlobalEnv
    )
    
    options(
      datadist = "dd_rcs"
    )

    fit <- lrm(
      outcome ~ rcs(x, quantile(dat_i$x, c(.1, .5, .9))),
      data = dat_i,
      x = TRUE,
      y = TRUE
    )

    a <- anova(
      fit,
      test = "LR"
    )

    a_df <- as.data.frame(a)
    
    a_df$term <- rownames(a_df)
    
    a_df$term2 <- trimws(
      a_df$term
    )

    chi_col <- grep(
      "Chi|χ|Square",
      colnames(a_df),
      value = TRUE
    )[1]
    
    df_col <- grep(
      "d\\.f\\.|df|DF",
      colnames(a_df),
      value = TRUE
    )[1]
    
    p_col <- grep(
      "^P$|P",
      colnames(a_df),
      value = TRUE
    )[1]
    
    if (
      is.na(chi_col) ||
      is.na(df_col) ||
      is.na(p_col)
    ) {
      stop(
        paste0(
          "无法识别anova结果中的Chi-square、df或P值列。列名为：",
          paste(
            colnames(a_df),
            collapse = ", "
          )
        )
      )
    }

    overall_row <- which(
      a_df$term2 == "x"
    )[1]
    
    if (is.na(overall_row)) {
      stop(
        "无法在anova结果中识别变量x的总体关联检验。"
      )
    }
    
    overall_chisq <- as.numeric(
      a_df[[chi_col]][overall_row]
    )
    
    overall_df <- as.numeric(
      a_df[[df_col]][overall_row]
    )
    
    p_overall <- as.numeric(
      a_df[[p_col]][overall_row]
    )

    nonlinear_row <- grep(
      "Nonlinear",
      a_df$term2,
      ignore.case = TRUE
    )[1]
    
    if (!is.na(nonlinear_row)) {
      
      nonlinear_chisq <- as.numeric(
        a_df[[chi_col]][nonlinear_row]
      )
      
      nonlinear_df <- as.numeric(
        a_df[[df_col]][nonlinear_row]
      )
      
      p_nonlinear <- as.numeric(
        a_df[[p_col]][nonlinear_row]
      )
      
    } else {
      
      nonlinear_chisq <- NA_real_
      nonlinear_df <- NA_real_
      p_nonlinear <- NA_real_
    }

    pred <- Predict(
      fit,
      x,
      fun = exp,
      ref.zero = TRUE,
      conf.int = 0.95
    )
    
    pred_df <- as.data.frame(
      pred
    )

    if (x_var %in% names(var_labels)) {
      
      x_label <- unname(
        var_labels[[x_var]]
      )
      
    } else {
      
      x_label <- x_var
    }

    p <- ggplot(
      pred_df,
      aes(
        x = x,
        y = yhat
      )
    ) +
      
      geom_ribbon(
        aes(
          ymin = lower,
          ymax = upper
        ),
        fill = "#F4A6A6",
        alpha = 0.40
      ) +
      
      geom_line(
        color = "#C00000",
        linewidth = 1
      ) +
      
      geom_hline(
        yintercept = 1,
        linetype = 2,
        color = "black",
        linewidth = 0.6
      ) +
      
      labs(
        x = x_label,
        y = "Odds ratio for KP infection",
        title = paste0(
          "Restricted cubic spline for ",
          x_label
        ),
        subtitle = paste0(
          "P for overall association = ",
          format_p(p_overall),
          "; P for non-linearity = ",
          format_p(p_nonlinear)
        )
      ) +
      
      theme_bw(
        base_size = 13
      ) +
      
      theme(
        plot.title = element_text(
          hjust = 0.5,
          face = "bold",
          size = 12
        ),
        plot.subtitle = element_text(
          hjust = 0.5,
          size = 10
        ),
        axis.title = element_text(
          face = "plain",
          size = 11
        ),
        axis.text = element_text(
          size = 10
        ),
        panel.grid.minor = element_blank(),
        plot.margin = margin(
          t = 8,
          r = 8,
          b = 8,
          l = 8
        )
      )

    single_pdf <- file.path(
      plot_dir,
      paste0(
        "RCS_",
        x_var,
        ".pdf"
      )
    )
    
    ggsave(
      filename = single_pdf,
      plot = p,
      width = 6,
      height = 5,
      units = "in",
      device = cairo_pdf
    )

    result_i <- data.frame(
      variable = x_var,
      label = x_label,
      n = nrow(dat_i),
      
      test_method = "Likelihood ratio chi-square",
      
      overall_chisq = overall_chisq,
      overall_df = overall_df,
      p_overall = p_overall,
      p_overall_format = format_p(p_overall),
      
      nonlinear_chisq = nonlinear_chisq,
      nonlinear_df = nonlinear_df,
      p_nonlinear = p_nonlinear,
      p_nonlinear_format = format_p(p_nonlinear),
      
      status = "success",
      error_message = NA_character_,
      
      stringsAsFactors = FALSE
    )

    return(
      list(
        variable = x_var,
        result = result_i,
        plot = p
      )
    )

  }, error = function(e) {
    
    warning(
      paste0(
        "RCS failed for ",
        x_var,
        ": ",
        e$message
      )
    )
    
    if (x_var %in% names(var_labels)) {
      
      x_label <- unname(
        var_labels[[x_var]]
      )
      
    } else {
      
      x_label <- x_var
    }
    
    result_i <- data.frame(
      variable = x_var,
      label = x_label,
      n = NA_integer_,
      
      test_method = "Likelihood ratio chi-square",
      
      overall_chisq = NA_real_,
      overall_df = NA_real_,
      p_overall = NA_real_,
      p_overall_format = NA_character_,
      
      nonlinear_chisq = NA_real_,
      nonlinear_df = NA_real_,
      p_nonlinear = NA_real_,
      p_nonlinear_format = NA_character_,
      
      status = "failed",
      error_message = e$message,
      
      stringsAsFactors = FALSE
    )
    
    return(
      list(
        variable = x_var,
        result = result_i,
        plot = NULL
      )
    )
  })
}

rcs_list <- lapply(
  rcs_vars,
  run_rcs_one
)

names(rcs_list) <- rcs_vars

rcs_results <- bind_rows(
  lapply(
    rcs_list,
    function(z) z$result
  )
)

write_csv(
  rcs_results,
  file.path(
    out_dir,
    "RCS_p_values.csv"
  )
)

print(rcs_results)

successful_plots <- lapply(
  rcs_list,
  function(z) z$plot
)

successful_plots <- Filter(
  Negate(is.null),
  successful_plots
)

if (length(successful_plots) == 0) {
  stop("没有成功生成任何RCS图，请检查统计结果中的错误信息。")
}

all_pdf <- file.path(
  out_dir,
  "RCS_all_21_variables_6_per_page.pdf"
)

page_groups <- split(
  successful_plots,
  ceiling(
    seq_along(successful_plots) / 6
  )
)

cairo_pdf(
  filename = all_pdf,
  width = 12,
  height = 15,
  onefile = TRUE
)

for (page_i in seq_along(page_groups)) {
  
  page_plot <- wrap_plots(
    plotlist = page_groups[[page_i]],
    ncol = 2,
    nrow = 3
  )
  
  print(page_plot)
}

dev.off()

options(
  datadist = old_datadist
)

cat("\n========================================\n")
cat("RCS分析完成。\n")
cat("========================================\n\n")

cat("已生成以下主要结果：\n\n")

cat(
  "1. 21个变量分别的PDF图：\n",
  normalizePath(
    plot_dir,
    mustWork = FALSE
  ),
  "\n\n"
)

cat(
  "2. 每页6个变量的总图：\n",
  normalizePath(
    all_pdf,
    mustWork = FALSE
  ),
  "\n\n"
)

cat(
  "3. RCS统计结果：\n",
  normalizePath(
    file.path(
      out_dir,
      "RCS_p_values.csv"
    ),
    mustWork = FALSE
  ),
  "\n\n"
)

cat("成功生成图形数量：")
cat(length(successful_plots))
cat("\n\n")

cat("结果文件夹中的全部文件：\n")

print(
  list.files(
    out_dir,
    recursive = TRUE
  )
)
