source("../cross_cancer_state_refinement_20261110/support_lib.R")
u <- read.csv("inputs/units.csv",check.names=FALSE,na.strings="")
e <- read.csv("inputs/expected_original_B.csv",check.names=FALSE,na.strings="")
s <- "sig-20898"
out <- list()
length_all <- 0L
dir.create("support/original_B",showWarnings=FALSE)
stopifnot(nrow(e)==72,nrow(u)==18)
for (i in seq_len(nrow(u))) {
  j <- u[i,]
  d <- read.csv(gzfile(j$case_path),na.strings="",check.names=FALSE)
  p <- read.csv(gzfile(j$support_path),na.strings="",check.names=FALSE)
  stopifnot(all(startsWith(d$cell_id,paste0(j$namespace,"::"))),!anyDuplicated(d$cell_id),
        all(d$n_counts>0), max(abs(d$D-log1p(d$n_counts)))<1e-12)
  if (j$tissue=="tumor") p <- p[p$signature_id==s,,drop=FALSE]
  length_all <- length_all+nrow(d)
  sealed <- list()
  for (m in methods) {
    k <- paste0(s,"__",m,"__")
    scores <- d[[paste0(k,"score")]]
    labels <- d[[paste0(k,"label")]]
    stopifnot(all(labels %in% c("pred_S","pred_R","middle","boundary_tie","not_scored","unclassifiable")))
    finite <- is.finite(scores)
    note <- "original labels verified"
    thresholds <- quantile(scores[finite],c(.25,.75),type=7)
    # Preserve the archived strict labels even if a decimal serialization changes a tie comparison.
    disagree <- sum(xor(labels=="pred_S",finite & scores>thresholds[2]))+
                sum(xor(labels=="pred_R",finite & scores<thresholds[1]))
    if(disagree) {
      errS <- which(xor(labels=="pred_S",finite & scores>thresholds[2]))
      errR <- which(xor(labels=="pred_R",finite & scores<thresholds[1]))
      stopifnot(all(abs(scores[errS]-thresholds[2])<1e-13),all(abs(scores[errR]-thresholds[1])<1e-13))
      note <- "archived strict labels kept at numerical ties"
    }
    for (v in versions) {
      q <- e[e$unit_id==j$unit_id & e$method==m & e$version==v,,drop=FALSE]
      stopifnot(nrow(q)==1,nrow(d)==q$old_n_input,sum(finite)==q$old_finite,
            sum(labels=="pred_S")==q$old_original_S,sum(labels=="pred_R")==q$old_original_R)
      sp <- list(unit_id=j$unit_id,donor_id=j$donor_id,dataset_id="GSE294559",
             stratum=j$tissue,cohort="all",program="cycle_program",base_model="M1",
             version=v,signature_id=s,method=m,plan_id=q$previous_plan_id)
      a <- preflight(d,sp)
      b <- a$summary
      stopifnot(b$status=="eligible_support",b$n_support_S==q$old_support_S,b$n_support_R==q$old_support_R,
                max(abs(c(b$D_low,b$D_high)-c(q$old_D_low,q$old_D_high)))<1e-12)
      z <- d[a$support,,drop=FALSE]
      if(j$tissue=="normal") {
        a0 <- p[p$version==v & p$method==m,,drop=FALSE]
        ac <- a0$cycle
        stopifnot(identical(as.integer(a0$RNA_UMI),as.integer(z$n_counts)))
      } else {
        orig <- if(v==versions[2]) "original_164" else "original_312"
        if(!any(p$method==m & p$scope==orig)) orig <- "paired"
        a0 <- p[p$method==m & p$scope==orig,,drop=FALSE]
        ac <- if(v==versions[2]) a0$cycle164 else a0$cycle312
      }
      x <- design(z,sp,a$bases)$X
      y <- z[[paste0("cycle_program__",v)]]
      fit <- lm.fit(x,y)
      eff <- unname(fit$coefficients["G"])
      stopifnot(identical(as.integer(a0$row_index),as.integer(a$support)),identical(a0$cell_id,z$cell_id),
             all(a0$G==x[,"G"]),max(abs(a0$D-z$D))<1e-12,max(abs(ac-y))<1e-12,
             abs(eff-q$old_effect)<1e-10)
      out[[length(out)+1]] <- cbind(q,replicated_effect=eff,signed_error=eff-q$old_effect,
          actual_original_S=sum(labels=="pred_S"),actual_original_R=sum(labels=="pred_R"),
          actual_support_S=b$n_support_S,actual_support_R=b$n_support_R,depth_low=b$D_low,depth_high=b$D_high,
          original_boundary_tie=sum(labels=="boundary_tie"),original_middle=sum(labels=="middle"),
          original_unscored=sum(labels=="not_scored"),original_unclassified_finite=sum(labels=="unclassifiable"),
          finite_label_check=note,exact_archived_ids=TRUE,label_rounding_disagreements=disagree,
          barcode_namespace=j$namespace,original_support_source=j$support_path)
      sealed[[length(sealed)+1]] <- data.frame(method=m,version=v,cell_id=z$cell_id,
                    row_index=a$support,G=x[,"G"],D=z$D,RNA_UMI=z$n_counts)
    }
  }
  con <- gzfile(paste0("support/original_B/",j$unit_id,".csv.gz"),"wt")
  write.csv(do.call(rbind,sealed),con,row.names=FALSE,na="")
  close(con)
  cat("EXACT_ORIGINAL_B",j$unit_id,nrow(d),"\n"); flush.console()
}
res <- do.call(rbind,out)
stopifnot(nrow(res)==72)
write.csv(res,"tables/baseline_replay.csv",row.names=FALSE,na="")
cat("ORIGINAL_B_REPLAY",nrow(res),length_all,max(abs(res$signed_error)),"\n")
