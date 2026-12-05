library(ggplot2)
dca_data <- data.frame(outcome = revision$dev$kp, probability = revision$dev$pred_prob)

dca_data <- dca_data[
  complete.cases(dca_data$outcome, dca_data$probability),
]

dca_data$outcome <- as.numeric(as.character(dca_data$outcome))

if (!all(dca_data$outcome %in% c(0, 1))) {
  stop("结局变量 kp 必须编码为0和1。")
}

if (any(dca_data$probability < 0 |
        dca_data$probability > 1)) {
  stop("预测概率必须位于0～1之间。")
}

thresholds <- seq(
  from = 0.01,
  to   = 0.90,
  by   = 0.01
)
thresholds <- sort(unique(c(thresholds, revision$cutoff)))
dca_ci <- revision_curve_ci("development")$dca

n <- nrow(dca_data)

prevalence <- mean(dca_data$outcome == 1)

calculate_net_benefit <- function(threshold) {
  
  predicted_positive <-
    dca_data$probability >= threshold
  
  TP <- sum(
    predicted_positive &
      dca_data$outcome == 1
  )
  
  FP <- sum(
    predicted_positive &
      dca_data$outcome == 0
  )
  
  threshold_odds <-
    threshold / (1 - threshold)
  
  net_benefit_model <-
    TP / n -
    FP / n * threshold_odds
  
  net_benefit_all <-
    prevalence -
    (1 - prevalence) * threshold_odds
  
  net_benefit_none <- 0
  
  data.frame(
    threshold = threshold,
    Model = net_benefit_model,
    `Treat all` = net_benefit_all,
    `Treat none` = net_benefit_none,
    check.names = FALSE
  )
}

dca_result <- do.call(
  rbind,
  lapply(
    thresholds,
    calculate_net_benefit
  )
)

dca_long <- rbind(
  
  data.frame(
    Threshold = dca_result$threshold,
    Net_benefit = dca_result$Model,
    Strategy = "Model"
  ),
  
  data.frame(
    Threshold = dca_result$threshold,
    Net_benefit = dca_result$`Treat all`,
    Strategy = "Treat all"
  ),
  
  data.frame(
    Threshold = dca_result$threshold,
    Net_benefit = dca_result$`Treat none`,
    Strategy = "Treat none"
  )
)

dca_long$Strategy <- factor(
  dca_long$Strategy,
  levels = c(
    "Model",
    "Treat all",
    "Treat none"
  )
)

y_min <- -0.05
y_max <- 0.70

dca_plot <- ggplot(
  dca_long,
  aes(
    x = Threshold,
    y = Net_benefit,
    colour = Strategy,
    linetype = Strategy,
    linewidth = Strategy
  )
) +
  
  geom_ribbon(data = dca_ci, aes(x = Threshold, ymin = lower, ymax = upper),
              inherit.aes = FALSE, fill = "#74A9E6", alpha = .18) +
  geom_vline(xintercept = revision$cutoff, linetype = "dashed",
             colour = "grey45", linewidth = .5) +
  annotate("text", x = .02, y = -.025,
           label = "Development cutoff = 0.701",
           hjust = 0, size = 3, colour = "grey35") +
  geom_line(
    lineend = "round"
  ) +
  
  scale_colour_manual(
    values = c(
      "Model" = "#74A9E6",
      "Treat all" = "grey65",
      "Treat none" = "grey35"
    )
  ) +
  
  scale_linetype_manual(
    values = c(
      "Model" = "solid",
      "Treat all" = "solid",
      "Treat none" = "solid"
    )
  ) +
  
  scale_linewidth_manual(
    values = c(
      "Model" = 1.15,
      "Treat all" = 0.65,
      "Treat none" = 0.65
    )
  ) +
  
  scale_x_continuous(
    name = "Threshold probability",
    limits = c(0, 0.90),
    breaks = seq(0, 0.90, by = 0.10),
    labels = function(x) sprintf("%.1f", x),
    expand = c(0, 0)
  ) +
  
  scale_y_continuous(
    name = "Net benefit",
    breaks = seq(0, 0.70, by = 0.10),
    labels = function(x) sprintf("%.1f", x),
    expand = c(0, 0)
  ) +
  
  coord_cartesian(ylim = c(y_min, y_max)) +
  labs(
    subtitle = "Shading: pointwise 95% CI (fixed model)",
    title = NULL,
    colour = NULL,
    linetype = NULL,
    linewidth = NULL
  ) +
  
  theme_classic(
    base_size = 13,
    base_family = "Arial"
  ) +
  
  theme(
    plot.subtitle = element_text(size = 9),
    axis.title.x = element_text(
      size = 13,
      margin = margin(t = 10)
    ),
    
    axis.title.y = element_text(
      size = 13,
      margin = margin(r = 10)
    ),
    
    axis.text = element_text(
      size = 11,
      colour = "black"
    ),
    
    axis.line = element_line(
      linewidth = 0.65,
      colour = "black"
    ),
    
    axis.ticks = element_line(
      linewidth = 0.55,
      colour = "black"
    ),
    
    legend.position = c(0.82, 0.84),
    
    legend.background = element_rect(
      fill = "white",
      colour = "grey40",
      linewidth = 0.5
    ),
    
    legend.key.width = grid::unit(
      1.4,
      "cm"
    ),
    
    legend.text = element_text(
      size = 11
    ),
    
    panel.grid.major = element_line(
      colour = "grey85",
      linewidth = 0.45
    ),
    
    panel.grid.minor = element_blank(),
    
    plot.margin = margin(
      t = 12,
      r = 15,
      b = 12,
      l = 12
    )
  )

if (interactive()) print(dca_plot)

ggsave(
  filename = "DCA_curve_beautified.pdf",
  plot = dca_plot,
  width = 6.5,
  height = 5.5,
  units = "in",
  device = cairo_pdf
)

ggsave(
  filename = "DCA_curve_beautified.png",
  plot = dca_plot,
  width = 6.5,
  height = 5.5,
  units = "in",
  dpi = 600,
  bg = "white"
)
