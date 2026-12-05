args <- commandArgs(TRUE)
stopifnot(length(args)==3L)
library(openxlsx)
src <- args[1]
read <- function(n) as.data.frame(readxl::read_excel(file.path(src,sprintf("data%d.xlsx",n))))
a <- read(202); b <- read(43); allpat <- read(245)
stopifnot(nrow(a)==202,nrow(b)==43,nrow(allpat)==245)
vars <- c("age","sex","bmi","sbp","dbp","day","dm","surgery","gallstones","cholecystitis","disgusting","vomiting","flatulence","stomach_ache","fever","wbc","neu","rbc","hb","plt","crp","pct","alt","ast","alb","tbil","dbil","bun","crea","fpg","length","location","quantity","form","density","boundary","kp")
labels <- c("Age (years)","Male sex","BMI (kg/m²)","SBP (mmHg)","DBP (mmHg)","Disease duration (days)","Diabetes mellitus","Previous abdominal surgery","Gallstones","Cholecystitis","Nausea","Vomiting","Abdominal distension","Abdominal pain","Fever","WBC (10⁹/L)","NEU (%)","RBC (10¹²/L)","Hb (g/L)","PLT (10⁹/L)","CRP (mg/L)","PCT (ng/mL)","ALT (U/L)","AST (U/L)","ALB (g/L)","TBIL (μmol/L)","DBIL (μmol/L)","BUN (mmol/L)","Creatinine (μmol/L)","FPG (mmol/L)","Maximum abscess diameter (cm)","Abscess location","Multiple abscesses","Irregular morphology","Heterogeneous density","Unclear border","Culture-detected KP infection")
names(labels) <- vars
key <- function(d) sort(do.call(paste,c(d[vars],sep="|")))
stopifnot(identical(key(rbind(a[vars],b[vars])),key(allpat)))
source("model/revision_bootstrap_core.R",encoding="UTF-8")
cfg <- default_bootstrap_config()
m <- readRDS(file.path(args[2],"fixed_original_model.rds"))
score <- function(d) predict_pipeline(m,revision_external_data(d,m,cfg,nrow(d),NULL),cfg)
a$risk <- score(a); b$risk <- score(b)
labels <- c(labels,risk="Predicted probability of KP")
rows <- list()
row <- function(...) rows[[length(rows)+1L]] <<- c(...)
num <- function(x) sprintf("%.2f (%.2f–%.2f)",median(x),quantile(x,.25),quantile(x,.75))
pct <- function(k,n) sprintf("%d (%.1f%%)",k,100*k/n)
for (v in names(labels)) {
 x <- na.omit(a[[v]]); y <- na.omit(b[[v]])
 nx <- length(x); ny <- length(y)
 if(v %in% c(cfg$binary_vars,"kp","location")){
 lev <- if(v=="location") 1:3 else 0:1
 stopifnot(all(c(x,y) %in% lev))
 z <- rbind(tabulate(match(x,lev),length(lev)),tabulate(match(y,lev),length(lev)))
 ct <- suppressWarnings(chisq.test(z,correct=FALSE))
 p <- if(any(ct$expected<5)) fisher.test(z)$p.value else ct$p.value
 prop <- z/rowSums(z)
 u <- prop[1,-1]; w <- prop[2,-1]
 covp <- function(s) diag(s,nrow=length(s))-tcrossprod(s)
 smd <- sqrt(drop(crossprod(u-w,solve((covp(u)+covp(w))/2,u-w))))
 s1 <- if(v=="location") "" else pct(z[1,2],nx)
 s2 <- if(v=="location") "" else pct(z[2,2],ny)
 } else {
 p <- wilcox.test(x,y,exact=FALSE)$p.value
 smd <- abs(mean(x)-mean(y))/sqrt((var(x)+var(y))/2)
 s1 <- num(x); s2 <- num(y)
 }
 row(labels[[v]],s1,s2,nx,ny,sprintf("%.3f",smd),if(p<.001)"<0.001" else sprintf("%.3f",p))
 if(v=="location") for(j in 1:3) row(paste0("    ",c("Right lobe","Left lobe","Bilateral lobes")[j]),pct(z[1,j],nx),pct(z[2,j],ny),"","","","")
}
out <- as.data.frame(do.call(rbind,rows),stringsAsFactors=FALSE)
names(out) <- c("Characteristic","Included (n = 202)","Excluded (n = 43)","Available, included","Available, excluded","Absolute SMD","P value")
wb <- createWorkbook(); addWorksheet(wb,"Comparison")
writeData(wb,1,"Comparison of included and excluded external validation patients",startRow=1)
mergeCells(wb,1,1:7,1)
writeData(wb,1,out,startRow=3)
addStyle(wb,1,createStyle(fontSize=15,textDecoration="bold",fontColour="#164A62"),1,1)
addStyle(wb,1,createStyle(fgFill="#164A62",fontColour="white",textDecoration="bold"),3,1:7,gridExpand=TRUE)
setColWidths(wb,1,1:7,c(36,28,28,21,21,16,12))
freezePane(wb,1,firstActiveRow=4,firstActiveCol=2)
notes <- c("Continuous variables: median (Q1–Q3). Categorical variables: count (% of available observations).",
"Available counts exclude missing values separately for each variable and group. No imputation was used.",
"Absolute SMD: difference in means or proportions standardized by the square root of the average within-group variance.",
"Abscess location: one overall SMD using the pooled multinomial covariance matrix and one global P value.",
"P values: two-sided Wilcoxon rank-sum test for continuous variables; Pearson chi-square or Fisher exact test if any expected count was <5.",
"P values are descriptive and unadjusted for multiple comparisons. Predicted probabilities use the fixed development model.")
for(i in seq_along(notes)){r <- nrow(out)+4+i;writeData(wb,1,notes[i],startRow=r);mergeCells(wb,1,1:7,r)}
fn <- args[3]
saveWorkbook(wb,fn,overwrite=TRUE)
stopifnot(nrow(read.xlsx(fn,startRow=3,rows=3:(3+nrow(out))))==nrow(out))
print(out[out[[1]] %in% c("Culture-detected KP infection","CRP (mg/L)","Predicted probability of KP","Disease duration (days)","Previous abdominal surgery","Cholecystitis") | suppressWarnings(as.numeric(out[[7]])<.05) %in% TRUE,],row.names=FALSE)
