source("../cross_cancer_state_refinement_20261110/support_lib.R")

args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1, args %in% c("replay","pair"),
          file.exists("checks/freeze.json"), file.exists("checks/source_label_audit.csv"))
mode <- args[1]
old_studies <- c("Krieger2021_PDAC","GSE173278")
crc <- "GSE294559"
roster <- read.csv("inputs/unit_roster.csv",check.names=FALSE,na.strings="")
archive <- read.csv("../r3_crc_and_manuscript_20261120/tables/r3_unit_evidence.csv",
                    check.names=FALSE,na.strings="")
case_names <- c("orig_finite","orig_S","orig_R","complete_S","complete_R","support_S","support_R",
                "D_low","D_high","design_rank","design_columns","scaled_kappa","G_residual_fraction")
fields <- c("n_original_finite","n_original_S","n_original_R","n_complete_S","n_complete_R",
            "n_support_S","n_support_R","D_low","D_high","design_rank","design_columns","scaled_kappa","G_residual_fraction")
tol <- 1e-12

as_row <- function(x) as.data.frame(x,stringsAsFactors=FALSE)
reason <- function(x) if (is.na(x) || !nchar(x)) "" else x
read_case <- function(u) {
  if (is.na(u$input_file)) return(NULL)
  d <- read.csv(gzfile(u$input_file),check.names=FALSE,na.strings="")
  stopifnot(nrow(d)==u$n_registered,!anyDuplicated(d$cell_id),
            all(is.finite(d$n_counts)),all(abs(d$D-log1p(d$n_counts))<tol))
  d
}
require_equal <- function(a,b,field,id) {
  ok <- is.na(a) && is.na(b) || !is.na(a) && !is.na(b) && abs(a-b)<=tol*max(1,abs(b))
  if (!ok) stop(paste("Archived diagnostic mismatch",id,field,a,b))
}
specification <- function(u,v,s,m,ref) {
  id <- if (is.na(ref$plan_id)) paste(u$unit_id,"all",v,s,m,"cycle_program","M1",sep="__") else ref$plan_id
  list(plan_id=id,unit_id=u$unit_id,dataset_id=u$dataset_id,donor_id=u$donor_id,
       stratum=u$stratum,cohort="all",version=v,signature_id=s,method=m,
       program="cycle_program",base_model="M1")
}
source_row <- function(u,v,s,m) {
  ix <- archive$unit_id==u$unit_id & archive$version==v & archive$signature_id==s & archive$method==m
  stopifnot(sum(ix)==1)
  archive[ix,,drop=FALSE]
}
outcome <- function(d,s) d[[paste0("cycle_program__",s$version)]]
fit_on <- function(d,s,ix,X) {
  y <- outcome(d,s)[ix]
  stopifnot(all(is.finite(y)),nrow(X)==length(y))
  fit <- lm.fit(X,y)
  stopifnot(fit$rank==ncol(X),is.finite(fit$coefficients["G"]))
  unname(fit$coefficients["G"])
}
one_case <- function(u,d,v,s,m,stored,refit=FALSE) {
  ref <- source_row(u,v,s,m)
  s <- specification(u,v,s,m,ref)
  a <- preflight(d,s,reason(u$input_hold_reason))
  z <- a$summary
  old <- stored[[s$plan_id]]
  if (!is.null(old)) {
    stopifnot(identical(a$support,old$support),identical(a$complete,old$complete),
              identical(a$bases,old$bases),identical(z$status,old$summary$status),
              identical(z$reason,old$summary$reason))
  }
  new <- ref$status=="ARCHIVE_M1_NOT_FIT"
  if (!new) {
    for (f in fields) require_equal(z[[f]],ref[[f]],f,s$plan_id)
    if (is.finite(ref$effect)!=(z$status=="eligible_support")) stop(paste("Archive status mismatch",s$plan_id,z$reason))
  }
  beta <- ref$effect
  if (z$status=="eligible_support") {
    X <- design(d[a$support,,drop=FALSE],s,a$bases)$X
    if (refit || new) beta <- fit_on(d,s,a$support,X)
  } else {
    X <- NULL
  }
  if (refit && !new) require_equal(beta,ref$effect,"312 original M1 effect",s$plan_id)
  list(spec=s,summary=z,support=a$support,bases=a$bases,X=X,effect=beta,old_effect=ref$effect,
       archive_checked=!is.null(old),model_source=ref$model_source,
       source_resolution=if (new) "new_164" else if (refit) "replayed_312" else "archived")
}

check_intersection <- function(d,z1,z2,ix) {
  if (!length(ix)) return(list(reason="empty_support_intersection"))
  ds <- d[ix,,drop=FALSE]
  X <- tryCatch(design(ds,z1$spec)$X,error=function(e) NULL)
  if (is.null(X)) return(list(reason="intersection_spline_design_error"))
  G <- X[,"G"]
  sizes <- c(sum(G==0),sum(G==1))
  if (min(sizes)<100) return(list(reason="intersection_tail_lt100"))
  if (length(unique(ds$D))<4) return(list(reason="intersection_unique_depth_lt4"))
  b <- cut(ds$D,unique(quantile(ds$D,seq(0,1,.2),type=7)),include.lowest=TRUE)
  freq <- table(b,factor(G,levels=0:1))
  mixed <- colSums(freq[apply(freq>0,1,all),,drop=FALSE])
  if (min(mixed)<100 || min(mixed/sizes)<.5) return(list(reason="intersection_mixed_bins_insufficient"))
  if (qr(X)$rank<ncol(X)) return(list(reason="intersection_rank_deficient"))
  scaled <- kappa(cbind(1,scale(X[,-1,drop=FALSE])),exact=TRUE)
  if (!is.finite(scaled) || scaled>1e8) return(list(reason="intersection_ill_conditioned"))
  z <- qr.resid(qr(X[,colnames(X)!="G",drop=FALSE]),G)
  if (sum(z^2)/sum((G-mean(G))^2)<.05) return(list(reason="intersection_near_group_separation"))
  for (case in list(z1,z2)) {
    y <- outcome(d,case$spec)[ix]
    if (any(!is.finite(y)) || min(tapply(y,G,var))<=1e-12) return(list(reason="intersection_degenerate_outcome"))
  }
  list(reason="",X=X)
}

compare_two <- function(d,old,new) {
  if (any(!is.finite(c(old$effect,new$effect)))) {
    msg <- c(if (!is.finite(old$effect)) paste0("312 ",reason(old$summary$reason)),
             if (!is.finite(new$effect)) paste0("164 ",reason(new$summary$reason)))
    return(list(relation="one_or_both_HOLD",reason=paste(msg,collapse=" | ")))
  }
  stopifnot(!is.null(d))
  ix <- intersect(old$support,new$support)
  if (identical(old$support,new$support)) {
    stopifnot(identical(d$cell_id[old$support],d$cell_id[new$support]),
              identical(old$X,new$X),identical(old$bases,new$bases))
    return(list(relation="identical",reason="",ix=ix,X=old$X,betas=c(old$effect,new$effect)))
  }
  z <- check_intersection(d,old,new,ix)
  if (nchar(z$reason)) return(list(relation="intersection_HOLD",reason=z$reason,ix=ix))
  list(relation="intersection_refit",reason="",ix=ix,X=z$X,
       betas=c(fit_on(d,old$spec,ix,z$X),fit_on(d,new$spec,ix,z$X)))
}

support_frame <- function(d,case,ix,X,scope) {
  G <- X[,"G"]
  r <- qr.resid(qr(X[,colnames(X)!="G",drop=FALSE]),G)
  w <- unname(r/sum(r*G))
  stopifnot(max(abs(drop(crossprod(X,w))-c(0,1,0,0,0)))<tol)
  if (scope=="original_164")
    stopifnot(abs(sum(w*outcome(d,case$spec)[ix])-case$effect)<tol)
  data.frame(signature_id=case$spec$signature_id,method=case$spec$method,
             scope=scope,row_index=ix,cell_id=d$cell_id[ix],G=G,D=d$D[ix],
             beta_weight=w,cycle312=d[[paste0("cycle_program__",versions[1])]][ix],
             cycle164=d[[paste0("cycle_program__",versions[2])]][ix])
}

fill_versions <- function(a,b) {
  scores <- list(a,b)
  defaults <- lapply(seq_along(scores),function(j) {
    p <- if(j==1) "full_" else "reduced_"
    z <- scores[[j]]
    names <- paste0(p,c("effect","reason","plan_id","resolution","archive_design_checked",case_names))
    vals <- c(list(z$effect,reason(z$summary$reason),z$spec$plan_id,z$source_resolution,z$archive_checked),z$summary[fields])
    setNames(vals,names)
  })
  c(defaults[[1]],defaults[[2]])
}

if (mode=="pair") {
  rc <- read_json("checks/old_312_replay.json",simplifyVector=TRUE)
  stopifnot(rc$status=="PASS",rc$n_rows==378,rc$estimable==182)
  dir.create("support",showWarnings=FALSE)
}
summary <- list()
nloop <- 0
for (i in seq_len(nrow(roster))) {
  u <- roster[i,]
  starting <- u$dataset_id %in% old_studies
  if (mode=="replay" && !starting) next
  d <- read_case(u)
  saved <- if(is.na(u$archive_support)) list() else readRDS(u$archive_support)
  stored <- setNames(saved,vapply(saved,function(x) x$summary$plan_id,character(1)))
  unit_rows <- list()
  relative_support <- paste0("support/",u$unit_id,".csv.gz")
  for (sig in sids) for (m in methods) {
    a <- one_case(u,d,versions[1],sig,m,stored,refit=(mode=="replay"))
    z <- list(dataset_id=u$dataset_id,unit_id=u$unit_id,donor_id=u$donor_id,
              signature_id=sig,method=m,gsm=u$gsm,n_registered=u$n_registered,
              expected=if(sig=="sig-21304") -1 else 1, case_source=u$input_file,
              labels_source=u$labels_file,archived_support=u$archive_support)
    if (mode=="replay") {
      gap <- abs(a$effect-a$old_effect)
      row <- c(z,list(plan_id=a$spec$plan_id,archived_effect=a$old_effect,replay_effect=a$effect,
                     absolute_error=gap,n_support_S=a$summary$n_support_S,n_support_R=a$summary$n_support_R,
                     archived_indices_and_spline=a$archive_checked,reason=reason(a$summary$reason)))
    } else {
      b <- one_case(u,d,versions[2],sig,m,stored)
      q <- compare_two(d,a,b)
      ix <- q$ix
      if (!is.null(q$X)) {
        unit_rows[[length(unit_rows)+1]] <- support_frame(d,a,ix,q$X,"paired")
      }
      if (u$dataset_id==crc && is.finite(b$effect)) {
        unit_rows[[length(unit_rows)+1]] <- support_frame(d,b,b$support,b$X,"original_164")
      }
      betas <- if (is.null(q$betas)) c(NA_real_,NA_real_) else q$betas
      arm <- if(is.null(ix)) numeric(0) else d[[paste(sig,m,"label",sep="__")]][ix]
      row <- c(z,fill_versions(a,b),
               list(paired_full=betas[1],paired_reduced=betas[2],pair_status=if(is.finite(betas[1])) "PAIRED" else "HOLD",
                    pair_reason=q$reason,support_relation=q$relation,
                    paired_S=if(length(arm)) sum(arm=="pred_S") else NA_integer_,
                    paired_R=if(length(arm)) sum(arm=="pred_R") else NA_integer_,
                    full_model_source=a$model_source,reduced_model_source=if(starting) "tables/unit_model_pairs.csv" else b$model_source,
                    support_source=if(length(arm)||u$dataset_id==crc) relative_support else NA_character_))
    }
    summary[[length(summary)+1]] <- as_row(row)
  }
  if (length(unit_rows)) {
    file <- gzfile(relative_support,"wt")
    write.csv(do.call(rbind,unit_rows),file,row.names=FALSE,na="")
    close(file)
  }
  nloop <- nloop+1
}

tab <- do.call(rbind,summary)
if (mode=="replay") {
  stopifnot(nrow(tab)==378,all(tab$archived_indices_and_spline),
            sum(is.finite(tab$replay_effect))==182)
  write.csv(tab,"checks/old_312_replay.csv",row.names=FALSE,na="")
  write_json(list(status="PASS",n_rows=nrow(tab),registered_units=nloop,estimable=sum(is.finite(tab$replay_effect)),
                  max_abs_error=max(tab$absolute_error,na.rm=TRUE),indices_and_spline_exact=TRUE,
                  R=as.character(getRversion()),splines=as.character(packageVersion("splines"))),
             "checks/old_312_replay.json",pretty=TRUE,auto_unbox=TRUE)
  cat("REPLAY_312",nrow(tab),"positions, 182 estimable, exact saved support and basis; max error",
      max(tab$absolute_error,na.rm=TRUE),"\n")
} else {
  stopifnot(nrow(tab)==498)
  write.csv(tab,"tables/unit_model_pairs.csv",row.names=FALSE,na="")
  cat("M1_UNIT_PAIRS",sum(tab$pair_status=="PAIRED"),"/",nrow(tab),
      "equal sets",sum(tab$support_relation=="identical"),
      "intersection refits",sum(tab$support_relation=="intersection_refit"),"\n")
}
