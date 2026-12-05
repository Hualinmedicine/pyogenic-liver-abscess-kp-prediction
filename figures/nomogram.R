args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
data <- as.data.frame(readxl::read_excel(args[1L]))
names(data)[names(data) == "K-P"] <- "kp"
dir.create(args[2L], recursive=TRUE, showWarnings=FALSE)
setwd(args[2L])
data$surgery <- factor(data$surgery)
data$cholecystitis <- factor(data$cholecystitis)
library(rms)
library(Hmisc)
label(data$day) <- "Disease duration (days)"
label(data$crp) <- "CRP (mg/L)"
label(data$surgery) <- "Previous abdominal surgery"
label(data$cholecystitis) <- "Cholecystitis"

dd <- datadist(data)
options(datadist = "dd")

fit_lrm <- lrm(
  kp ~ day + crp + surgery + cholecystitis,
  data = data,
  x = TRUE,
  y = TRUE
)

day_range <- range(data$day, na.rm = TRUE)

day_at <- pretty(
  day_range,
  n = 7
)

day_at <- day_at[
  day_at >= day_range[1] &
    day_at <= day_range[2]
]

crp_range <- range(data$crp, na.rm = TRUE)

crp_at <- pretty(
  crp_range,
  n = 7
)

crp_at <- crp_at[
  crp_at >= crp_range[1] &
    crp_at <= crp_range[2]
]

nom <- nomogram(
  fit_lrm,
  
  day = day_at,
  crp = crp_at,
  
  fun = plogis,
  
  fun.at = seq(
    from = 0.1,
    to = 0.9,
    by = 0.1
  ),
  
  funlabel = "Probability of KP infection",
  
  lp = FALSE,
  maxscale = 100,
  
  nint = 6
)

grDevices::cairo_pdf(
  filename = "nomogram_KP_4variables_final.pdf",
  width = 11.5,
  height = 7.6,
  family = "sans",
  pointsize = 11,
  bg = "white"
)

par(
  mar = c(4.2, 1.2, 3.2, 1.0),
  
  oma = c(0, 0, 0, 0),
  
  xaxs = "i",
  yaxs = "i",
  
  xpd = NA,
  
  fg = "#263746",
  col.axis = "#263746",
  
  font = 2,
  font.axis = 1,
  
  family = "sans",
  
  lend = "round",
  
  lwd = 1.05
)

plot(
  nom,
  
  xfrac = 0.275,
  
  cex.axis = 0.74,
  cex.var = 0.88,
  
  col.grid = c(
    "#D4E1EA",
             "#F3F6F8"
  ),
  
  tcl = -0.16,
  
  lmgp = 0.28,
  
  points.label = "Points",
  total.points.label = "Total points",
  
  total.sep.page = FALSE,
  cap.labels = FALSE,
  label.every = 1
)

dev.off()
