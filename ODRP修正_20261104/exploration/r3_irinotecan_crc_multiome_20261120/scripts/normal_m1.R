source("../cross_cancer_state_refinement_20261110/support_lib.R")
meta <- read.csv("inputs/normal_case_index.csv",na.strings="",check.names=FALSE)
groups <- read.csv("tables/normal_groups.csv",na.strings="",check.names=FALSE)
truth <- read.csv("../r3_cycle_overlap_and_controls_20261120/tables/r3_cycle_donor_pairs.csv",
                  na.strings="",check.names=FALSE)
sig <- "sig-20898"
rows <- audit <- list()
stopifnot(nrow(meta)==9,!anyDuplicated(meta$donor_id))
dir.create("support",showWarnings=FALSE)

for (i in seq_len(nrow(meta))) {
  u <- meta[i,]
  d <- NULL
  case_reason <- if(is.na(u$reason)) "" else u$reason
  keep <- list()
  if (identical(u$status,"PASS")) {
    d <- read.csv(gzfile(u$case_file),na.strings="",check.names=FALSE)
    stopifnot(nrow(d)==u$n_scored_input,!anyDuplicated(d$cell_id),all(is.finite(d$D)),
              max(abs(d$D-log1p(d$n_counts)))<1e-12)
  }
  for (m in methods) {
    key <- paste(sig,m,sep="__")
    if(!is.null(d)) {
      gd <- groups[groups$unit_id==u$unit_id & groups$method==m,,drop=FALSE]
      stopifnot(nrow(gd)==1)
      sc <- d[[paste0(key,"__score")]]
      lab <- d[[paste0(key,"__label")]]
      finite <- is.finite(sc)
      stopifnot(sum(finite)==gd$n_finite,sum(lab=="pred_S")==gd$n_S,sum(lab=="pred_R")==gd$n_R)
      if (u$donor=="P001" && gd$status=="groupable") {
        q <- quantile(sc[finite],c(.25,.75),type=7)
        stopifnot(max(abs(q-c(gd$q_low,gd$q_high)))<1e-12)
        stopifnot(identical(which(finite & sc>q[2]),which(lab=="pred_S")),
                  identical(which(finite & sc<q[1]),which(lab=="pred_R")))
      }
    }
    for (v in versions) {
      spec <- list(unit_id=u$unit_id,donor_id=u$donor_id,dataset_id="GSE294559",cohort="all",
                   stratum="adjacent_normal_PDO",program="cycle_program",base_model="M1",
                   version=v,signature_id=sig,method=m,
                   plan_id=paste(u$unit_id,"all",v,sig,m,"M1",sep="__"))
      a <- preflight(d,spec,case_reason)
      z <- a$summary
      eff <- NA_real_
      if (!is.null(d)) {
        if (gd$status!="groupable") {
          z$status <- "HOLD"
          z$reason <- paste(gd$status,z$reason,sep=";")
        }
        if (all(!is.finite(d[[paste0("cycle_program__",v)]]))) {
          z$status <- "HOLD"
          z$reason <- paste("fixed_cycle_coverage_HOLD",z$reason,sep=";")
        }
        if (z$status=="eligible_support") {
          used <- d[a$support,,drop=FALSE]
          Y <- used[[paste0("cycle_program__",v)]]
          X <- design(used,spec,a$bases)$X
          mod <- lm.fit(X,Y)
          eff <- unname(mod$coefficients["G"])
          stopifnot(is.finite(eff),mod$rank==ncol(X))
          keep[[length(keep)+1]] <- data.frame(version=v,method=m,row_index=a$support,cell_id=used$cell_id,
                  RNA_UMI=used$n_counts,D=used$D,G=X[,"G"],cycle=Y)
          if (u$donor=="P001") {
            D <- log1p(used$n_counts)
            S <- as.integer(used[[paste0(key,"__label")]]=="pred_S")
            independent <- unname(coef(lm(Y ~ S+splines::ns(D,df=3)))["S"])
            stopifnot(abs(independent-eff)<1e-12,
                      sum(S==1)==z$n_support_S,sum(S==0)==z$n_support_R)
            t <- truth[truth$dataset_id=="GSE294559" & truth$donor_id==u$donor_id &
                       truth$signature_id==sig & truth$method==m,,drop=FALSE]
            stopifnot(nrow(t)==1)
            tumor <- if(v==versions[1]) t$effect_312_own else t$effect_164_own
            audit[[length(audit)+1]] <- data.frame(donor=u$donor,version=v,method=m,
                 n_S=z$n_support_S,n_R=z$n_support_R,
                 normal_N_effect=eff,normal_independent_lm=independent,tumor_T_original=tumor,
                 paired_delta_T_minus_N=tumor-independent)
          }
        }
      }
      rows[[length(rows)+1]] <- as.data.frame(c(z,list(donor=u$donor,normal_GEX=u$gsm_GEX,model="M1",
              effect=eff,n_input=u$n_input_nuclei,case_file=u$case_file,case_sha256=u$case_sha256,
              support_source=if(is.finite(eff)) paste0("support/B_",u$donor,".csv.gz") else NA_character_)))
    }
  }
  if(length(keep)){
    con<-gzfile(paste0("support/B_",u$donor,".csv.gz"),"wt")
    write.csv(do.call(rbind,keep),con,row.names=FALSE)
    close(con)
  }
  cat("NORMAL_M1",u$donor,"\n"); flush.console()
}
tab <- do.call(rbind,rows)
stopifnot(nrow(tab)==36,!anyDuplicated(tab$plan_id))
write.csv(tab,"tables/B_normal_rna_M1.csv",row.names=FALSE,na="")
if (length(audit))
  write.csv(do.call(rbind,audit),"checks/P001_normal_M1_independent.csv",row.names=FALSE)
cat("NORMAL_M1_ESTIMABLE",sum(is.finite(tab$effect)),"/",nrow(tab),"\n")
