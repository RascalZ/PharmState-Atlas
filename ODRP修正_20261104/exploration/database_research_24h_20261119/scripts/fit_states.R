assemble_fit <- function(X, y) {
  base <- list(status="HOLD", reason="", delta=NA_real_, pS=NA_real_, pR=NA_real_,
               warning="", rank=qr(X,tol=1e-7)$rank, weighted_kappa=NA_real_,
               min_fitted=NA_real_, max_fitted=NA_real_, score_max=NA_real_, iterations=NA_integer_)
  if (base$rank!=ncol(X)) {
    base$reason <- "rank_deficient"
    return(base)
  }
  warn <- character()
  fit <- tryCatch(
    withCallingHandlers(
      glm.fit(x=X,y=y,family=binomial(link="logit"),
              control=glm.control(epsilon=1e-8,maxit=50,trace=FALSE),singular.ok=FALSE),
      warning=function(w) {warn<<-c(warn,conditionMessage(w));invokeRestart("muffleWarning")}),
    error=function(e) e)
  if (inherits(fit,"error")) {
    base$reason <- conditionMessage(fit)
    return(base)
  }
  beta <- fit$coefficients
  p <- fit$fitted.values
  S <- R <- X
  S[,"G"] <- 1
  R[,"G"] <- 0
  ps <- plogis(drop(S %*% beta))
  pr <- plogis(drop(R %*% beta))
  W <- X * sqrt(p*(1-p))
  norms <- sqrt(colSums(W^2))
  base$weighted_kappa <- if(all(norms>0)) kappa(sweep(W,2,norms,"/"),exact=TRUE) else Inf
  base$score_max <- max(abs(crossprod(X,y-p))/pmax(1,colSums(abs(X))))
  base$iterations <- fit$iter
  base$min_fitted <- min(p)
  base$max_fitted <- max(p)
  base$warning <- paste(warn,collapse=" | ")
  flags <- character()
  if(length(warn)) flags<-c(flags,"glm_warning")
  if(!isTRUE(fit$converged)) flags<-c(flags,"nonconvergence")
  if(isTRUE(fit$boundary)) flags<-c(flags,"boundary_fit")
  if(fit$rank<ncol(X)) flags<-c(flags,"rank_deficient_at_fit")
  if(min(p)<=1e-8 || max(p)>=1-1e-8) flags<-c(flags,"fitted_probability_near_boundary")
  if(any(ps==0|ps==1|pr==0|pr==1)) flags<-c(flags,"standardized_probability_at_boundary")
  if(!is.finite(base$weighted_kappa) || base$weighted_kappa>1e8) flags<-c(flags,"weighted_design_condition")
  if(!is.finite(base$score_max) || base$score_max>1e-6) flags<-c(flags,"normalized_score")
  if(length(flags)) {
    base$reason<-paste(flags,collapse=";")
  } else {
    base$status<-"ESTIMABLE"
    base$pS<-mean(ps)
    base$pR<-mean(pr)
    base$delta<-mean(ps-pr)
  }
  base
}
case_folder <- file.path("inputs","state_cases")
queue <- read.csv(file.path(case_folder,"queue.csv"),stringsAsFactors=FALSE)
out <- list()
for(i in seq_len(nrow(queue))) {
  d<-read.csv(file.path(case_folder,queue$file[i]),check.names=FALSE,stringsAsFactors=FALSE)
  cols <- c("(Intercept)","G","D1","D2","D3","C1","C2","C3")
  stopifnot(all(d$y %in% c(0,1)),all(d$G %in% c(0,1)),all(is.finite(as.matrix(d))))
  x<-as.matrix(d[,setdiff(names(d),"y"),drop=FALSE])
  a<-assemble_fit(x[,cols,drop=FALSE],d$y)
  b<-assemble_fit(x,d$y)
  estimable <- a$status=="ESTIMABLE" && b$status=="ESTIMABLE"
  row <- list(case_id=queue$case_id[i],fit_status=if(estimable) "ESTIMABLE" else "HOLD",
              fit_reason=paste(c(a$reason,b$reason)[c(a$reason,b$reason)!=""],collapse=";"),
              baseline_pp=100*a$delta,state_adjusted_pp=100*b$delta,
              state_adjusted_minus_baseline_pp=if(estimable) 100*(b$delta-a$delta) else NA_real_)
  names(a)<-paste0("glm_baseline_",names(a))
  names(b)<-paste0("glm_adjusted_",names(b))
  out[[length(out)+1]]<-as.data.frame(c(row,a,b),check.names=FALSE)
}
write.csv(do.call(rbind,out),file.path(case_folder,"fits.csv"),row.names=FALSE,na="")
cat("STATE_LOGIT_COMPARISONS",nrow(queue),"\n")
