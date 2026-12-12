suppressPackageStartupMessages({library(data.table);library(riskRegression);library(prodlim);library(survival)})
data.table::setDTthreads(1)
args <- commandArgs(TRUE)
i <- match("--predictions",args)
input <- if (is.na(i)) "results/csv/pooled_predictions.csv" else args[i+1]
dt <- fread(input,select=c("followup_days","event_status","C0_5_year","C0_10_year","M1_5_year","M1_10_year"))
times <- c(5,10)*365.25
scores <- lapply(c("C0","M1"),function(k){
  x <- as.matrix(dt[,paste0(k,c("_5_year","_10_year")),with=FALSE])
  colnames(x) <- as.character(times)
  x
})
names(scores) <- c("C0","M1")
object <- Score(scores,Hist(followup_days,event_status)~1,data=as.data.frame(dt),cause=1,
                times=times,metrics="auc",conf.int=.95,contrasts=FALSE)
check <- as.data.table(object$AUC$score)
check[,years:=as.integer(round(times/365.25))]
old <- data.table(model=c("M1","M1","C0","C0"),years=c(5L,10L,5L,10L),
                  manuscript_lower=c(.7237,.6987,.7213,.6951),manuscript_upper=c(.7948,.7479,.7927,.7447))
check <- merge(check,old,by=c("model","years"))
check[,matches_printed_precision:=round(lower,4)==manuscript_lower & round(upper,4)==manuscript_upper]
fwrite(check,"results/control/historical_interval_check.csv")
