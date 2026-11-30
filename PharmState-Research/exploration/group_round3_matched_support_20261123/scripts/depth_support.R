# Endpoint-free part of the frozen M1 design. Reuse the actual depth spline basis
# and design; all eligibility counts below are derived from groups and RNA only.
suppressPackageStartupMessages({library(jsonlite); library(splines)})
options(digits=17)
design_source <- "../cross_cancer_state_refinement_20261110/support_lib.R"
label_source <- "../r3_irinotecan_matched_signature_controls_20261123/scripts/independent.R"
named_functions <- function(path, wanted) {
  found <- character()
  for (e in parse(path, encoding="UTF-8")) {
    if (is.call(e) && identical(e[[1]],as.name("<-")) && is.symbol(e[[2]]) &&
        as.character(e[[2]]) %in% wanted && is.call(e[[3]]) && identical(e[[3]][[1]],as.name("function"))) {
      eval(e,envir=.GlobalEnv)
      found <- c(found,as.character(e[[2]]))
    }
  }
  stopifnot(setequal(found,wanted))
}
named_functions(design_source,c("basis","design"))
named_functions(label_source,"labels")
read_block <- function(path,j,n,kind,size) {
  con <- file(path,"rb"); on.exit(close(con))
  seek(con,as.double(j-1)*n*size,"start")
  x <- readBin(con,kind,n=n,size=size,endian="little",signed=size!=1)
  stopifnot(length(x)==n)
  x
}
reason_string <- function(x) if (length(x)) paste(unique(x),collapse="|") else ""
support_one <- function(D,U,B,g,both_ok) {
  hi <- g==2L
  lo <- g==1L
  reasons <- character()
  if (!both_ok) reasons <- c(reasons,"parent_grouping_HOLD")
  if (sum(is.finite(U))<400 || length(unique(U[is.finite(U)]))<4 || min(sum(hi),sum(lo))<100)
    reasons <- c(reasons,"joint_raw_grouping_or_tail_HOLD")
  cc <- (hi|lo) & is.finite(U) & is.finite(B) & is.finite(D)
  if (min(sum(hi&cc),sum(lo&cc))<100) reasons <- c(reasons,"finite_depth_tail_lt100")
  keep <- cc
  bounds <- rep(NA_real_,6)
  if (any(hi&cc) && any(lo&cc)) {
    a <- quantile(D[hi&cc],c(.05,.95),type=7,names=FALSE)
    b <- quantile(D[lo&cc],c(.05,.95),type=7,names=FALSE)
    lower <- max(a[1],b[1]); upper <- min(a[2],b[2])
    bounds <- c(a,b,lower,upper)
    if (lower>=upper) {
      reasons <- c(reasons,"D_empty_common_interval")
      keep[] <- FALSE
    } else keep <- keep & D>=lower & D<=upper
  }
  n_high <- sum(keep&hi); n_low <- sum(keep&lo)
  if (min(n_high,n_low)<100) reasons <- c(reasons,"supported_tail_lt100")
  v <- D[keep]
  grp <- as.integer(hi[keep])
  unique_D <- length(unique(v))
  mixed_H <- mixed_L <- frac_H <- frac_L <- NA_real_
  bins <- NULL
  if (length(v)) {
    if (unique_D<4) reasons <- c(reasons,"covariate_unique_values_lt4") else {
      breaks <- unique(quantile(v,seq(0,1,.2),type=7,names=FALSE))
      bin <- cut(v,breaks=breaks,include.lowest=TRUE,labels=FALSE)
      tab <- table(factor(bin),factor(grp,levels=0:1))
      mixed <- rownames(tab)[tab[,1]>0 & tab[,2]>0]
      inside <- as.character(bin) %in% mixed
      mixed_H <- sum(inside & grp==1); mixed_L <- sum(inside & grp==0)
      frac_H <- if (n_high) mixed_H/n_high else NA_real_
      frac_L <- if (n_low) mixed_L/n_low else NA_real_
      if (min(mixed_H,mixed_L)<100 || (!is.na(frac_H) && !is.na(frac_L) && min(frac_H,frac_L)<.5))
        reasons <- c(reasons,"joint_bin_overlap_insufficient")
      k <- as.integer(rownames(tab))
      bins <- data.frame(bin=k,D_lower=breaks[k],D_upper=breaks[k+1L],
                         n_low=as.integer(tab[,1]),n_high=as.integer(tab[,2]),mixed=rownames(tab)%in%mixed)
    }
  }
  matrix_rank <- matrix_columns <- cond <- g_fraction <- NA_real_
  measured_basis <- matrix(NA_real_,length(D),3)
  if (!length(reasons)) {
    df <- data.frame(D=v,set__joint__label=ifelse(grp==1L,"pred_S","pred_R"))
    result <- tryCatch(design(df,list(signature_id="set",method="joint",base_model="M1")),error=function(e)e)
    if (inherits(result,"error")) {
      reasons <- c(reasons,paste("spline_design_error",conditionMessage(result),sep=" "))
    } else {
      X <- result$X
      stopifnot(identical(as.numeric(grp),unname(X[,"G"])),ncol(X)==5)
      measured_basis[keep,] <- X[,c("D1","D2","D3"),drop=FALSE]
      matrix_rank <- qr(X)$rank; matrix_columns <- ncol(X)
      if (matrix_rank<matrix_columns) reasons <- c(reasons,"design_rank_deficient")
      cond <- kappa(cbind(1,scale(X[,-1,drop=FALSE])),exact=TRUE)
      if (!is.finite(cond)||cond>1e8) reasons <- c(reasons,"scaled_design_ill_conditioned")
      # This projects the group indicator onto depth to diagnose group separation.
      residual <- lm.fit(X[,colnames(X)!="G",drop=FALSE],X[,"G"])$residuals
      g_fraction <- sum(residual^2)/sum((grp-mean(grp))^2)
      if (!is.finite(g_fraction)||g_fraction<.05) reasons <- c(reasons,"near_group_separation")
    }
  }
  z <- data.frame(joint_high=sum(hi),joint_low=sum(lo),finite_depth_high=sum(hi&cc),finite_depth_low=sum(lo&cc),
     D_high_q05=bounds[1],D_high_q95=bounds[2],D_low_q05=bounds[3],D_low_q95=bounds[4],
     common_D_lower=bounds[5],common_D_upper=bounds[6],supported_high=n_high,supported_low=n_low,
     retained_high=if(sum(hi&cc))n_high/sum(hi&cc) else NA,
     retained_low=if(sum(lo&cc))n_low/sum(lo&cc) else NA,
     mixed_high=mixed_H,mixed_low=mixed_L,fraction_mixed_high=frac_H,fraction_mixed_low=frac_L,
     distinct_supported_depths=unique_D,design_rank=matrix_rank,design_columns=matrix_columns,
     scaled_condition_number=cond,group_residual_fraction=g_fraction,
     depth_design_pass=!length(reasons),depth_design_reason=reason_string(reasons))
  list(summary=z,bins=bins,code=ifelse(keep,g,0L),basis=measured_basis)
}

units <- read.csv("inputs/units.csv",stringsAsFactors=FALSE,check.names=FALSE)
refs <- read.csv("checks/official_score_comparison.csv",stringsAsFactors=FALSE,check.names=FALSE)
ids <- fromJSON("selection_freeze.json")$row_ids
dir.create("tables",showWarnings=FALSE)
all_units <- list(); all_bins <- list(); mis <- list()
for (ui in seq_len(nrow(units))) {
  u <- units[ui,]
  n <- u$n_registered
  dep <- read.csv(gzfile(file.path("inputs/native_depth",paste0(u$unit_id,".csv.gz"))),stringsAsFactors=FALSE)
  stopifnot(nrow(dep)==n, !anyDuplicated(dep$cell_id), max(abs(dep$D-log1p(dep$n_counts)))<1e-12)
  prod <- file.path("scores/controls",u$unit_id); official <- file.path("official",u$unit_id)
  stopifnot(identical(readLines(file.path(prod,"set_ids.txt")),ids),
            identical(dep$cell_id,readLines(file.path(u$raw_rel,"cells.txt"),encoding="UTF-8")))
  ga <- read.csv(file.path(prod,"group_audit.csv"),stringsAsFactors=FALSE,check.names=FALSE)
  support_dir <- file.path("support",u$unit_id);dir.create(support_dir,recursive=TRUE,showWarnings=FALSE)
  out_mask <- file(file.path(support_dir,"range_membership.bin"),"wb")
  out_basis <- file(file.path(support_dir,"depth_basis.bin"),"wb")
  for (j in seq_along(ids)) {
    id <- ids[j]
    U <- read_block(file.path(prod,"ucell.bin"),j,n,double(),8)
    B <- read_block(file.path(prod,"bcs.bin"),j,n,double(),8)
    up <- read_block(file.path(prod,"ucell_labels.bin"),j,n,integer(),1)
    bp <- read_block(file.path(prod,"bcs_labels.bin"),j,n,integer(),1)
    g <- read_block(file.path(prod,"joint.bin"),j,n,integer(),1)
    ru <- labels(read_block(file.path(official,"ucell_reference_signed.bin"),j,n,double(),8))
    rb <- labels(read_block(file.path(official,"beyondcell_author.bin"),j,n,double(),8))
    rg <- ifelse(ru==4L & rb==4L,2L,ifelse(ru==3L & rb==3L,1L,0L))
    delta <- which(ru!=up | rb!=bp | rg!=g)
    if (length(delta)) mis[[length(mis)+1L]] <- data.frame(unit_id=u$unit_id,set_id=id,cell_id=dep$cell_id[delta],
         uc_project=up[delta],uc_official=ru[delta],bc_project=bp[delta],bc_official=rb[delta],
         joint_project=g[delta],joint_official=rg[delta])
    ug <- ga[ga$set_id==id & ga$method=="ucell_signed",]; bg <- ga[ga$set_id==id & ga$method=="bcs",]
    ref <- refs[refs$unit_id==u$unit_id & refs$set_id==id,]
    stopifnot(nrow(ug)==1,nrow(bg)==1,nrow(ref)==1)
    actual <- support_one(dep$D,U,B,g,ug$status=="groupable" && bg$status=="groupable")
    z <- actual$summary
    labels_ok <- !length(delta)
    numeric_ok <- tolower(as.character(ref$score_parity_pass))=="true"
    reasons <- c(if (nchar(z$depth_design_reason)) z$depth_design_reason,
                 if (!numeric_ok) "official_numeric_disagreement", if (!labels_ok) "official_group_disagreement")
    row <- data.frame(dataset_id=u$dataset_id,donor_id=u$donor_id,unit_id=u$unit_id,
        bank=substr(id,1,1),source_id=substring(id,3),set_id=id,n_registered=n,
        measured_up=ug$measured_up,measured_down=ug$measured_down,
        ucell_finite=ug$n_finite,bcs_finite=bg$n_finite,both_finite=sum(is.finite(U)&is.finite(B)),
        finite_fraction=sum(is.finite(U)&is.finite(B))/n,ucell_high=ug$n_S,ucell_low=ug$n_R,
        bcs_high=bg$n_S,bcs_low=bg$n_R,ucell_boundary=ug$n_boundary,bcs_boundary=bg$n_boundary,
        ucell_status=ug$status,bcs_status=bg$status,ucell_high_bcs_low=sum(up==4 & bp==3),
        ucell_low_bcs_high=sum(up==3 & bp==4),official_numeric_agreement=numeric_ok,
        ucell_official_labels_different=sum(ru!=up),bcs_official_labels_different=sum(rb!=bp),
        joint_official_labels_different=sum(rg!=g),z,
        technical_status=if(length(reasons))"HOLD" else "PASS_TECHNICAL_SUPPORT",
        technical_reason=reason_string(reasons),outcome_eligibility="NOT_EVALUATED",check.names=FALSE)
    all_units[[length(all_units)+1L]] <- row
    if (!is.null(actual$bins)) all_bins[[length(all_bins)+1L]] <- cbind(
        data.frame(unit_id=u$unit_id,set_id=id),actual$bins)
    writeBin(as.raw(actual$code),out_mask)
    writeBin(as.double(actual$basis),out_basis,size=8,endian="little")
  }
  close(out_mask);close(out_basis)
}
all_rows <- do.call(rbind,all_units)
write.csv(all_rows,"tables/technical_support_by_donor_and_control.csv",row.names=FALSE,na="")
write.csv(if(length(all_bins))do.call(rbind,all_bins) else data.frame(unit_id=character(),set_id=character()),
          "tables/depth_bins.csv",row.names=FALSE,na="")
write.csv(if(length(mis))do.call(rbind,mis) else data.frame(unit_id=character(),set_id=character(),
          cell_id=character(),uc_project=integer(),uc_official=integer(),bc_project=integer(),bc_official=integer(),
          joint_project=integer(),joint_official=integer()),"checks/official_label_disagreements.csv",row.names=FALSE)
cat("DEPTH_AND_GROUPS",nrow(all_rows),"records,",sum(all_rows$technical_status=="PASS_TECHNICAL_SUPPORT"),
    "technically evaluable\n")
