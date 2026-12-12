args <- commandArgs(trailingOnly=TRUE)
file_arg <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])
script_dir <- dirname(normalizePath(Sys.getenv("CKB_ANALYSIS_SCRIPT",file_arg)))
load_analysis <- function(name) {
  path <- file.path(script_dir, name)
  expressions <- parse(path)
  stopifnot(identical(expressions[[length(expressions)]], quote(main())))
  env <- new.env(parent=globalenv())
  for (expr in head(expressions,-1)) eval(expr, env)
  env
}
primary <- load_analysis("run_primary_models.R")
extra <- load_analysis("run_additional_analyses.R")
data.table::setDTthreads(1)
out <- file.path("results","revision")
cache <- file.path("results","private")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
dir.create(cache, recursive=TRUE, showWarnings=FALSE)
horizons <- extra$HORIZONS

point_total <- function(dt, card) {
  total <- numeric(nrow(dt))
  for (v in unique(card$variable)) {
    entries <- card[variable==v]
    values <- entries$points[match(as.character(dt[[v]]),entries$level)]
    stopifnot(all(is.finite(values)))
    total <- total + values
  }
  total
}

read_fold <- function(stem, valid) {
  if (is.null(valid)) return(NULL)
  region <- unique(valid$region_code)
  stopifnot(length(region)==1)
  file <- file.path(cache,paste0(stem,"_fit_",region,".rds"))
  if (!file.exists(file)) return(NULL)
  item <- readRDS(file)
  if (!identical(item$hash,input_digest) || item$region!=region) return(NULL)
  item
}

score_model <- function(train, valid=NULL) {
  pp <- extra$fit_score_preprocessor(train)
  card <- extra$build_simplified_points_table(train,read_fold("grouped",valid)$model)
  total <- point_total(extra$apply_score_preprocessor(train,pp),card)
  scale <- max(1,sd(total))
  score_matrix <- function(x) matrix(x/scale,ncol=1,dimnames=list(NULL,"total"))
  fit <- extra$fit_fastcrr_model(train$followup_days,train$event_status,score_matrix(total))
  predict_score <- function(x) extra$predict_fastcrr_risk(fit,score_matrix(x),horizons)
  if (!is.null(valid)) {
    v <- point_total(extra$apply_score_preprocessor(valid,pp),card)
    return(list(points=card, total=v, risk=predict_score(v)))
  }
  sums <- 0
  for (v in unique(card$variable)) sums <- sort(unique(as.numeric(outer(sums,unique(card[variable==v,points]),"+"))))
  pred <- predict_score(sums)
  fwrite(card,file.path(out,"integer_points.csv"))
  matched <- match(total,sums)
  fwrite(data.table(total=sums, participants=tabulate(matched,nbins=length(sums)),
                    risk_5_year=pred[,1],risk_10_year=pred[,2]),file.path(out,"integer_risk_lookup.csv"))
}

ipcw <- function(dt,h) {
  times <- dt[, .(n=.N,censored=sum(event_status==0),events=sum(event_status!=0)),by=followup_days][order(followup_days)]
  times[, at_risk:=rev(cumsum(rev(n)))]
  times[, g:=cumprod(1-censored/pmax(1,at_risk-events))]
  left <- c(1,head(times$g,-1))[match(dt$followup_days,times$followup_days)]
  gh <- c(1,times$g)[1+findInterval(h,times$followup_days)]
  ifelse(dt$followup_days>h,1/gh,ifelse(dt$event_status==0,0,1/pmax(left,1e-12)))
}

older_models <- function(train,valid) {
  fit_m1 <- function(t) {
    pp <- extra$fit_m1_preprocessor(t)
    x <- extra$build_m1_design(extra$apply_m1_preprocessor(t,pp))
    model <- extra$fit_fastcrr_model(t$followup_days,t$event_status,x)
    list(pp=pp,model=model)
  }
  predict_m1 <- function(fit,t) {
    x <- extra$build_m1_design(extra$apply_m1_preprocessor(t,fit$pp))
    extra$predict_fastcrr_risk(fit$model,x,horizons)
  }
  train_old <- train[age_years>=65]
  valid_old <- valid[age_years>=65]
  original <- read_fold("m1",valid)
  if (is.null(original)) original <- fit_m1(train)
  train_risk <- predict_m1(original,train_old)
  valid_risk <- predict_m1(original,valid_old)
  recalibrated <- valid_risk
  terms <- list()
  for (k in seq_along(horizons)) {
    h <- horizons[[k]]
    w <- ipcw(train_old,h)
    y <- as.integer(train_old$event_status==1 & train_old$followup_days<=h)
    x <- log(-log1p(-pmax(1e-12,pmin(1-1e-12,train_risk[,k]))))
    fit <- glm(y~x,weights=w,subset=w>0,family=quasibinomial(link="cloglog"))
    stopifnot(fit$converged,all(is.finite(coef(fit))))
    val_x <- log(-log1p(-pmax(1e-12,pmin(1-1e-12,valid_risk[,k]))))
    recalibrated[,k] <- -expm1(-exp(coef(fit)[1]+coef(fit)[2]*val_x))
    terms[[k]] <- data.table(horizon=names(horizons)[k],intercept=unname(coef(fit)[1]),slope=unname(coef(fit)[2]))
  }
  refit <- predict_m1(fit_m1(train_old),valid_old)
  data <- data.table(csid=valid_old$csid,region_code=valid_old$region_code,
    original_5_year=valid_risk[,1],original_10_year=valid_risk[,2],
    updated_5_year=recalibrated[,1],updated_10_year=recalibrated[,2],
    refit_5_year=refit[,1],refit_10_year=refit[,2])
  list(data=data,parameters=rbindlist(terms))
}

input_digest <- unname(tools::md5sum(primary$INPUT_PATH))
input <- primary$read_input_data(primary$INPUT_PATH)
stopifnot(!anyDuplicated(input$csid))
analysis_key <- unname(tools::md5sum(file.path(script_dir,c("revision_models.R","run_primary_models.R","run_additional_analyses.R"))))
software_key <- c(as.character(getRversion()),vapply(c("data.table","fastcmprsk","splines","survival"),function(p) as.character(packageVersion(p)),character(1)))
codes <- sort(unique(input$region_code))
for (r in codes) {
  files <- file.path(cache,paste0(c("integer","points","older","parameters"),"_",r,".csv"))
  marker <- file.path(cache,paste0("completed_revision_",r,".rds"))
  key <- list(input=input_digest,analysis=analysis_key,software=software_key,region=r)
  if (file.exists(marker) && all(file.exists(files))) {
    saved <- tryCatch(readRDS(marker),error=function(e) NULL)
    if (identical(saved$key,key) && identical(saved$output,unname(tools::md5sum(files)))) {
      message("Verified saved region ",r)
      next
    }
  }
  train <- input[region_code!=r]
  valid <- input[region_code==r]
  message("Held-out region ",r)
  sc <- score_model(train,valid)
  old <- older_models(train,valid)
  fwrite(data.table(csid=valid$csid,region_code=r,total=sc$total,integer_5_year=sc$risk[,1],integer_10_year=sc$risk[,2]),
         file.path(cache,paste0("integer_",r,".csv")))
  fwrite(sc$points[,held_out:=r],file.path(cache,paste0("points_",r,".csv")))
  fwrite(old$data,file.path(cache,paste0("older_",r,".csv")))
  fwrite(old$parameters[,held_out:=r],file.path(cache,paste0("parameters_",r,".csv")))
  saveRDS(list(key=key,output=unname(tools::md5sum(files))),marker)
}
score_model(input)
transformed <- primary$apply_preprocessor(input,primary$fit_preprocessor(input))
x <- primary$make_model_matrix(primary$FORMULA_M1,as.data.frame(transformed))
fwrite(cbind(input[,.(followup_days,event_status)],as.data.table(x)),file.path(cache,"wald_design.csv"))
