source("../cross_cancer_independent_validation_20261110/support_lib.R")
meta <- read.csv("tables/independent_unit_qualification.csv",stringsAsFactors=FALSE,na.strings="")
cycle <- list()
joint <- list()
spec <- function(unit,sig,m,pr,v,model) {
  list(plan_id=paste(unit$unit_id,v,sig,m,pr,model,sep="__"),
       unit_id=unit$unit_id,dataset_id=unit$dataset_id,donor_id=unit$donor_id,
       stratum="PDO_no_ex_vivo_treatment",cohort="all",version=v,signature_id=sig,
       method=m,program=pr,base_model=model)
}
fit_effect <- function(d,s,r) {
  if(r$summary$status!="eligible_support") return(NA_real_)
  sub <- d[r$support,,drop=FALSE]
  x <- design(sub,s,r$bases)$X
  y <- sub[[paste0(s$program,"__",s$version)]]
  fit <- lm.fit(x,y)
  stopifnot(fit$rank==ncol(x),all(is.finite(fit$coefficients)))
  unname(fit$coefficients["G"])
}
d0 <- function(x) as.data.frame(x,stringsAsFactors=FALSE)
for(i in seq_len(nrow(meta))) {
  u <- meta[i,]
  d <- NULL
  why <- ifelse(is.na(u$reason),"",u$reason)
  if(u$status=="PASS") {
    d <- read.csv(gzfile(u$case_file),stringsAsFactors=FALSE,check.names=FALSE,na.strings="")
    stopifnot(nrow(d)==u$n_cells,!anyDuplicated(d$cell_id))
  }
  for(sig in sids) for(m in methods) for(v in versions) {
    s <- spec(u,sig,m,"cycle_program",v,"M1")
    r <- preflight(d,s,why)
    z <- r$summary
    ex <- if(sig=="sig-21304") -1 else 1
    y <- fit_effect(d,s,r)
    cycle[[length(cycle)+1]] <- d0(c(z,list(gsm=u$gsm,model="M1",
       effect=y,expected_direction=ex,matches_prior_direction=if(is.finite(y)) sign(y)==ex else NA,
       not_estimable_reason=if(!is.null(d)&&all(!is.finite(d[[paste0("cycle_program__",v)]]))) "fixed_cycle_gene_coverage_HOLD" else z$reason)))
  }
  for(m in methods) {
    s <- lapply(programs[-1],function(p)spec(u,"sig-21426",m,p,versions[1],"M2"))
    support <- lapply(s,function(ss)preflight(d,ss,why))
    id <- support[[1]]$support
    reasons <- vapply(support,function(v)v$summary$reason,character(1))
    status <- vapply(support,function(v)v$summary$status,character(1))
    eq <- all(vapply(support,function(v) identical(id,v$support),logical(1)))
    z <- list(dataset_id=u$dataset_id,unit_id=u$unit_id,donor_id=u$donor_id,gsm=u$gsm,
              signature_id="sig-21426",signature_source="CTRP",method=m,variant="fixed_full",
              event="joint_low",status="HOLD",reason="",
              support_equal=eq,EMT_status=status[1],hypoxia_status=status[2],apoptosis_status=status[3],
              EMT_reason=reasons[1],hypoxia_reason=reasons[2],apoptosis_reason=reasons[3],
              candidate_n_S=support[[1]]$summary$n_support_S,
              candidate_n_R=support[[1]]$summary$n_support_R,
              n_S=NA_integer_,n_R=NA_integer_,events_S=NA_integer_,events_R=NA_integer_,
              q25_EMT=NA_real_,q25_hypoxia=NA_real_,q25_apoptosis=NA_real_,
              S_fraction=NA_real_,R_fraction=NA_real_,difference_pp=NA_real_)
    if(is.null(d)) {
      z$reason <- why
    } else if(any(vapply(programs[-1],function(p)all(!is.finite(d[[paste0(p,"__",versions[1])]])),logical(1)))) {
      z$reason <- "fixed_full_program_gene_coverage_HOLD"
    } else if(!all(status=="eligible_support")) {
      z$reason <- paste(reasons[reasons!=""],collapse=" | ")
    } else if(!eq) {
      z$reason <- "three_program_support_mismatch"
    } else {
      w <- d[id,,drop=FALSE]
      Y <- w[,paste0(programs[-1],"__",versions[1]),drop=FALSE]
      q <- vapply(Y,function(x)quantile(x,.25,type=7,names=FALSE),numeric(1))
      ev <- rowSums(sweep(Y,2,q,"<"))==3
      g <- w[[paste0("sig-21426__",m,"__label")]]
      S <- g=="pred_S"
      R <- g=="pred_R"
      stopifnot(all(S|R),min(sum(S),sum(R))>=100)
      z$status<-"ESTIMABLE_ACTUAL"
      z$n_S<-sum(S);z$n_R<-sum(R);z$events_S<-sum(ev&S);z$events_R<-sum(ev&R)
      z$q25_EMT<-q[1];z$q25_hypoxia<-q[2];z$q25_apoptosis<-q[3]
      z$S_fraction<-mean(ev[S]);z$R_fraction<-mean(ev[R])
      z$difference_pp<-100*(z$S_fraction-z$R_fraction)
    }
    joint[[length(joint)+1]]<-d0(z)
  }
}
c <- do.call(rbind,cycle)
j <- do.call(rbind,joint)
stopifnot(nrow(c)==36,nrow(j)==6,!anyDuplicated(c$plan_id))
write.csv(c,"tables/independent_cycle_effects.csv",row.names=FALSE,na="")
write.csv(j,"tables/independent_colow_effects.csv",row.names=FALSE,na="")
cat("INDEPENDENT_REVIEW",nrow(c),sum(is.finite(c$effect)),nrow(j),sum(is.finite(j$difference_pp)),"\n")
