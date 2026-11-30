source("../cross_cancer_state_refinement_20261110/support_lib.R")

roster <- read.csv("inputs/roster.csv",check.names=FALSE)
orig <- read.csv("../r3_cycle_overlap_and_controls_20261120/tables/r3_cycle_unit_pairs.csv",
                 na.strings="",check.names=FALSE)
sig <- "sig-20898"
version <- versions[2]
rna <- paste0("cycle_program__",version)
atac <- paste0("ATAC_motif_Z__",version)
newrna <- paste0("same_RNA_cycle__",version)
rows <- groups <- audits <- list()
dir.create("support",showWarnings=FALSE)
rt_json <- function(path) if (file.exists(path)) read_json(path,simplifyVector=TRUE) else list()
nonempty <- function(a,b) if(is.null(a)||is.na(a)||!nzchar(a)) b else a
summ_cols <- c("mean_TSS_enrichment","mean_nucleosome_signal","median_usable_fragments","median_FRiP")
expected_group <- c("pred_S","pred_R","middle","boundary_tie","unclassifiable","not_scored")

stopifnot(nrow(roster)==9L,!anyDuplicated(roster$tumor_unit))
for (j in seq_len(nrow(roster))) {
  u <- roster[j,]
  folder <- file.path("inputs/atac",u$donor)
  status <- rt_json(file.path(folder,"motif_receipt.json"))
  count_status <- rt_json(file.path(folder,"count_receipt.json"))
  assignment <- rt_json(file.path(folder,"assignment_receipt.json"))
  old <- gzfile(file.path("../../..",u$tumor_case),"rt")
  d <- read.csv(old,na.strings="",check.names=FALSE)
  close(old)
  native <- read.csv(gzfile(file.path(folder,"native_axis.csv.gz")),check.names=FALSE)
  stopifnot(nrow(d)==u$tumor_n_nuclei,nrow(d)==nrow(native),!anyDuplicated(d$cell_id),
            identical(d$cell_id,native$cell_id),all(d$n_counts==native$n_counts_RNA),
            max(abs(d$D-log1p(d$n_counts)))<1e-12)

  qc_valid <- identical(count_status$status,"PASS") && identical(assignment$status,"PASS")
  score_valid <- qc_valid && identical(status$status,"PASS")
  q <- if (qc_valid) read.csv(gzfile(file.path(folder,"blind_QC.csv.gz")),na.strings="",check.names=FALSE) else NULL
  if (!is.null(q)) stopifnot(identical(q$cell_id,d$cell_id))
  a <- if (score_valid) read.csv(gzfile(file.path(folder,"chromVAR_nuclei.csv.gz")),na.strings="",check.names=FALSE) else NULL
  if (!is.null(a)) stopifnot(identical(a$cell_id,d$cell_id),identical(a$usable_fragments,q$usable_fragments))

  cause <- if (!qc_valid) {
    if (!identical(count_status$status,"PASS")) nonempty(count_status$reason,"fragment_count_unavailable")
    else nonempty(assignment$reason,"fragment_assignment_not_validated")
  } else if (!score_valid) nonempty(status$reason,"fragment_chromVAR_unavailable") else ""
  pass <- if (qc_valid) tolower(q$ATAC_qc)=="true" else rep(FALSE,nrow(d))
  pass_motif <- if (score_valid) is.finite(a$chromVAR_Z) else rep(FALSE,nrow(d))
  eligible <- pass & pass_motif & is.finite(d[[rna]])

  # The inherited M2 helper reads its second covariate through this exact column.
  # Map that slot explicitly to ATAC log depth and keep RNA outcome under a distinct name.
  ad <- d
  ad[[newrna]] <- ifelse(eligible,d[[rna]],NA_real_)
  ad[[rna]] <- if(!is.null(q)) log1p(q$usable_fragments) else NA_real_
  ad[[atac]] <- if(!is.null(a)) ifelse(eligible,a$chromVAR_Z,NA_real_) else NA_real_
  evidence <- list()
  for (m in methods) {
    w <- orig[orig$unit_id==u$tumor_unit & orig$signature_id==sig & orig$method==m,,drop=FALSE]
    stopifnot(nrow(w)==1L)
    k <- paste(sig,m,sep="__")
    labels <- d[[paste0(k,"__label")]]
    score <- d[[paste0(k,"__score")]]
    stopifnot(!anyNA(labels),sum(is.finite(score))==w$reduced_orig_finite,
              sum(labels=="pred_S")==w$reduced_orig_S,sum(labels=="pred_R")==w$reduced_orig_R)
    spec <- list(unit_id=u$tumor_unit,donor_id=u$donor_id,dataset_id="GSE294559",cohort="all",
                 stratum="tumor_PDO_author_multiome",version=version,signature_id=sig,method=m,
                 base_model="M2",program="same_RNA_cycle",plan_id=paste(u$tumor_unit,sig,m,"joint_M2",sep="__"))
    g <- preflight(ad,spec)
    zz <- spec
    zz$program <- "ATAC_motif_Z"
    h <- preflight(ad,zz)
    stopifnot(identical(g$complete,h$complete),identical(g$support,h$support))
    tab <- g$summary
    if(!score_valid||h$summary$status!="eligible_support"){
      tab$status <- "HOLD"
      tab$reason <- paste(unique(Filter(nzchar,c(cause,g$summary$reason,h$summary$reason))),collapse=";")
    }
    Cy <- Za <- old_same <- raw_Cy <- raw_Za <- NA_real_
    basis_err <- NA_real_
    if (tab$status=="eligible_support") {
      dto <- ad[g$support,,drop=FALSE]
      xm <- design(dto,spec,g$bases)$X
      ym <- design(dto,zz,h$bases)$X
      RNA_D <- log1p(dto$n_counts)
      ATAC_D <- log1p(q$usable_fragments[g$support])
      G <- as.integer(labels[g$support]=="pred_S")
      independent <- cbind(1,G,splines::ns(RNA_D,df=3),splines::ns(ATAC_D,df=3))
      basis_err <- max(abs(independent-xm))
      stopifnot(identical(xm,ym),basis_err<1e-12,ncol(xm)==8,qr(xm)$rank==8,
                sum(G==1)==tab$n_support_S,sum(G==0)==tab$n_support_R,
                all(eligible[g$support]))
      y <- dto[[newrna]]
      z <- dto[[atac]]
      Cy <- unname(lm.fit(xm,y)$coefficients["G"])
      Za <- unname(lm.fit(xm,z)$coefficients["G"])
      old_same <- unname(lm.fit(independent[,1:5,drop=FALSE],y)$coefficients["G"])
      raw_Cy <- mean(y[G==1])-mean(y[G==0])
      raw_Za <- mean(z[G==1])-mean(z[G==0])
      if(u$donor=="P001"){
        ii <- unname(coef(lm(y~G+splines::ns(RNA_D,df=3)+splines::ns(ATAC_D,df=3)))["G"])
        jj <- unname(coef(lm(z~G+splines::ns(RNA_D,df=3)+splines::ns(ATAC_D,df=3)))["G"])
        stopifnot(max(abs(c(ii-Cy,jj-Za)))<1e-10)
        audits[[length(audits)+1]] <- data.frame(donor=u$donor,method=m,support_S=sum(G==1),support_R=sum(G==0),
              same_RNA_M2=Cy,formula_independent_RNA_M2=ii,ATAC_M2=Za,formula_independent_ATAC_M2=jj,
              max_design_entry_error=basis_err)
      }
    }
    support_path <- paste0("support/A_",u$donor,".csv.gz")
    bin_membership <- rep(NA_character_,nrow(d))
    if(length(g$support) && !is.null(g$bins)){
      qb <- function(v) cut(v,breaks=unique(quantile(v,seq(0,1,.2),type=7)),include.lowest=TRUE,labels=FALSE)
      bin_membership[g$support] <- paste(qb(ad$D[g$support]),qb(ad[[rna]][g$support]),sep="_")
    }
    saved <- data.frame(cell_id=d$cell_id,barcode=native$barcode,signature_id=sig,method=m,original_group=labels,
            original_score=score,RNA_UMI=d$n_counts,cycle164=d[[rna]],native_H5_peak_cut_sites=native$native_H5_peak_cut_sites,
            usable_ATAC_fragments=if(is.null(q)) NA_real_ else q$usable_fragments,
            FRiP=if(is.null(q)) NA_real_ else q$FRiP, TSS_enrichment=if(is.null(q)) NA_real_ else q$TSS_enrichment,
            nucleosome_signal=if(is.null(q)) NA_real_ else q$nucleosome_signal,
            ATAC_qc=if(qc_valid) pass else NA,ATAC_chromVAR_Z=ad[[atac]],
            ATAC_qc_or_motif_reason=if(score_valid) a$motif_z_reason else if(qc_valid) q$ATAC_qc_reason else cause,
            complete_case=seq_len(nrow(d)) %in% g$complete,
            in_joint_support=seq_len(nrow(d)) %in% g$support,used_in_fit=tab$status=="eligible_support"&seq_len(nrow(d)) %in% g$support,
            joint_depth_bin=bin_membership)
    evidence[[length(evidence)+1]] <- saved
    for (lbl in unique(c(expected_group,labels))) {
      take <- labels==lbl
      getmedian <- function(v) if(any(is.finite(v))) median(v,na.rm=TRUE) else NA_real_
      getmean <- function(v) if(any(is.finite(v))) mean(v,na.rm=TRUE) else NA_real_
      dist <- if(qc_valid) c(getmean(q$TSS_enrichment[take]),getmean(q$nucleosome_signal[take]),
                             getmedian(q$usable_fragments[take]),getmedian(q$FRiP[take])) else rep(NA_real_,4)
      groups[[length(groups)+1]] <- as.data.frame(c(list(donor=u$donor,method=m,group=lbl,
               initial_n=sum(take),n_H5_positive_cuts=sum(take&native$native_H5_peak_cut_sites>0),
               n_ATAC_matched=if(qc_valid) sum(take&q$usable_fragments>0) else NA_real_,
               n_ATAC_qc=if(qc_valid) sum(take&pass) else NA_real_,
               n_finite_ATAC_Z=if(score_valid) sum(take&pass_motif) else NA_real_,
               n_complete=sum(take&saved$complete_case),n_joint_support=sum(take&saved$in_joint_support),
               n_fit=sum(take&saved$used_in_fit)),setNames(as.list(dist),summ_cols)))
    }
    rows[[length(rows)+1L]] <- as.data.frame(c(tab,list(donor=u$donor,n_native_RNA=nrow(d),
             GEX_gsm=u$tumor_GEX_gsm,ATAC_gsm=u$tumor_ATAC_gsm,motif_id="MA0024.3",
             ATAC_status=if(score_valid) "PASS" else "HOLD",ATAC_input_reason=cause,
             old_RNA_M1=w$reduced_effect,old_RNA_M1_S=w$reduced_support_S,old_RNA_M1_R=w$reduced_support_R,
             old_RNA_plan_id=w$reduced_plan_id,old_RNA_effect_source=w$reduced_model_source,
             same_RNA_unadjusted=raw_Cy,same_ATAC_Z_unadjusted=raw_Za,
             same_RNA_M1=old_same,same_RNA_M2=Cy,same_ATAC_Z_M2=Za,
             RNA_support_selection_difference=old_same-w$reduced_effect,
             RNA_second_depth_adjustment_difference=Cy-old_same,
             RNA_overall_difference=Cy-w$reduced_effect,maximum_verified_design_delta=basis_err,
             case_file=u$tumor_case,case_sha256=u$tumor_case_sha256,cell_evidence=support_path)))
  }
  con <- gzfile(paste0("support/A_",u$donor,".csv.gz"),"wt")
  write.csv(do.call(rbind,evidence),con,row.names=FALSE,na="")
  close(con)
  cat("JOINT_M2",u$donor,if(score_valid) "chromVAR ready" else cause,"\n")
  flush.console()
}
z <- do.call(rbind,rows)
stopifnot(nrow(z)==18L,!anyDuplicated(z$plan_id),
          identical(is.finite(z$same_RNA_M2),is.finite(z$same_ATAC_Z_M2)))
write.csv(z,"tables/A_same_nucleus_M2.csv",row.names=FALSE,na="")
write.csv(do.call(rbind,groups),"tables/A_group_QC_retention.csv",row.names=FALSE,na="")
if(length(audits)) write.csv(do.call(rbind,audits),"checks/P001_joint_M2_independent.csv",row.names=FALSE,na="")
cat("JOINT_M2_ESTIMABLE",sum(is.finite(z$same_ATAC_Z_M2)),"/",nrow(z),"\n")
