# Frozen depth gates. Current endpoints are never needed by this module.
source("../cross_cancer_state_refinement_20261110/support_lib.R")
sig <- "sig-20898"
main_version <- "common_raw4_remove_all11"
full_version <- "common_raw4"
named_types <- c("absorptive","goblet","stem","enteroendocrine")

read_case <- function(path, fields) {
  hdr <- names(read.csv(gzfile(path),nrow=0,check.names=FALSE))
  stopifnot(all(fields %in% hdr),!anyDuplicated(hdr))
  kinds <- setNames(rep("NULL",length(hdr)),hdr)
  kinds[fields] <- NA_character_
  read.csv(gzfile(path),check.names=FALSE,na.strings="",colClasses=kinds)
}

write_gz <- function(d, path) {
  con <- gzfile(path,"wt")
  on.exit(close(con))
  write.csv(d,con,row.names=FALSE,na="")
}

m1_spec <- function(m) list(signature_id=sig,method=m,base_model="M1")
scoped_design <- function(z) {
  d <- data.frame(D=z$D)
  d[[paste0(sig,"__ucell_signed__label")]] <- ifelse(z$G==1,"pred_S","pred_R")
  design(d,m1_spec("ucell_signed"))
}

m1_stability <- function(z) {
  out <- list(unique_D=length(unique(z$D)),design_rank=NA_integer_,design_columns=NA_integer_,
              scaled_kappa=NA_real_,group_residual_fraction=NA_real_,design_reason="")
  if (!length(z$G) || length(unique(z$G))<2L || out$unique_D<4L) {
    out$design_reason <- "depth_unique_lt4_or_no_arm"
    return(out)
  }
  f <- tryCatch(scoped_design(z), error=function(e) NULL)
  if(is.null(f)) {
    out$design_reason <- "spline_design_error"
    return(out)
  }
  x <- f$X
  g <- x[,"G"]
  out$design_rank <- qr(x)$rank
  out$design_columns <- ncol(x)
  z <- cbind(1,scale(x[,-1,drop=FALSE]))
  out$scaled_kappa <- if(all(is.finite(z))) kappa(z,exact=TRUE) else Inf
  out$group_residual_fraction <- sum(lm.fit(x[,colnames(x)!="G",drop=FALSE],g)$residuals^2)/
                                 sum((g-mean(g))^2)
  reasons <- c("design_rank_deficient"[out$design_rank!=5L || ncol(x)!=5L],
               "scaled_design_ill_conditioned"[!is.finite(out$scaled_kappa) || out$scaled_kappa>1e8],
               "near_group_separation"[out$group_residual_fraction<0.05])
  out$design_reason <- paste(reasons,collapse="+")
  out
}

depth_gate <- function(z) {
  s <- z$G==1
  r <- z$G==0
  stopifnot(all(is.finite(z$D)),all(s|r))
  q <- function(x) if(length(x)) unname(quantile(x,c(.05,.95),type=7)) else c(NA_real_,NA_real_)
  qs <- q(z$D[s])
  qr <- q(z$D[r])
  lo <- max(qs[1],qr[1])
  hi <- min(qs[2],qr[2])
  overlap <- is.finite(lo) && is.finite(hi) && lo<=hi
  idx <- if(overlap) which(z$D>=lo & z$D<=hi) else integer()
  zz <- z[idx,,drop=FALSE]
  nr <- sum(zz$G==0)
  ns <- sum(zz$G==1)
  mm <- c(R=0L,S=0L)
  bin_id <- integer()
  if(length(unique(zz$D))>=4L) {
    bin_id <- cut(zz$D,breaks=unique(quantile(zz$D,seq(0,1,.2),type=7)),include.lowest=TRUE,labels=FALSE)
    tab <- table(bin_id,factor(zz$G,levels=0:1))
    mixed <- rownames(tab)[tab[,1]>0 & tab[,2]>0]
    in_mixed <- bin_id %in% as.integer(mixed)
    mm <- c(R=sum(in_mixed & zz$G==0),S=sum(in_mixed & zz$G==1))
  }
  shares <- ifelse(c(nr,ns)>0,mm/c(nr,ns),NA_real_)
  shape <- m1_stability(zz)
  reason <- c("b_type_tail_lt100"[min(sum(s),sum(r))<100L],
              "no_cross_arm_depth_intersection"[!overlap],
              "depth_supported_tail_lt100"[min(nr,ns)<100L],
              "joint_bin_overlap_insufficient"[min(mm)<100L || anyNA(shares) || min(shares,na.rm=TRUE)<.5],
              shape$design_reason[nzchar(shape$design_reason)])
  list(facts=c(list(S_before_depth=sum(s),R_before_depth=sum(r),
                  S_after_depth=ns,R_after_depth=nr,S_in_mixed=unname(mm[2]),R_in_mixed=unname(mm[1]),
                  S_mixed_fraction=shares[2],R_mixed_fraction=shares[1],
                  S_D05=qs[1],S_D95=qs[2],R_D05=qr[1],R_D95=qr[2],depth_low=lo,depth_high=hi),
                 shape,list(hold_reason=paste(reason,collapse="+"))),idx=idx,bin=bin_id)
}

support_path <- function(unit) file.path("support","provisional_models",paste0(unit,".csv.gz"))
study_tables <- function() {
  list(units=read.csv("inputs/units.csv",check.names=FALSE,na.strings=""), 
       old=read.csv("tables/baseline_replay.csv",check.names=FALSE,na.strings=""))
}
