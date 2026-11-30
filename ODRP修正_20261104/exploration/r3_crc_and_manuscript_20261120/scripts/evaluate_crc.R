source("../cross_cancer_independent_validation_20261110/support_lib.R")
meta <- read.csv("inputs/crc_scored_units.csv",stringsAsFactors=FALSE,na.strings="")
groups <- read.csv("tables/crc_scoring_groups.csv",stringsAsFactors=FALSE,na.strings="")
plan <- read_json("protocol.json",simplifyVector=FALSE)
expected <- vapply(plan$signatures,function(s) as.integer(s$prior_direction),integer(1))
stopifnot(nrow(meta)==9,!anyDuplicated(meta$donor_id))
rows <- list()
for (i in seq_len(nrow(meta))) {
  u <- meta[i,]
  d <- NULL
  if (u$status=="PASS") {
    d <- read.csv(gzfile(u$case_file),stringsAsFactors=FALSE,check.names=FALSE,na.strings="")
    stopifnot(nrow(d)==u$n_input_nuclei,!anyDuplicated(d$cell_id),
              all(abs(d$D-log1p(d$n_counts))<1e-12))
  }
  for (s in names(plan$signatures)) for (m in unlist(plan$methods)) for (v in names(plan$versions)) {
    spec <- list(plan_id=paste(u$unit_id,v,s,m,"cycle_program","M1",sep="__"),
                 unit_id=u$unit_id,dataset_id=u$dataset_id,donor_id=u$donor_id,
                 stratum="tumour_PDO_four_day_differentiation",cohort="all",version=v,
                 signature_id=s,method=m,program="cycle_program",base_model="M1")
    why <- if (is.na(u$reason)) "" else u$reason
    a <- preflight(d,spec,why)
    z <- a$summary
    effect <- m0 <- residual_sd <- max_leverage <- NA_real_
    if (!is.null(d)) {
      archived_group <- subset(groups,unit_id==u$unit_id & method==m & signature_id==s)
      stopifnot(nrow(archived_group)==1,
                z$n_original_finite==archived_group$n_finite,
                z$n_original_S==archived_group$n_S,
                z$n_original_R==archived_group$n_R)
      if (archived_group$status!="groupable") {
        z$status <- "HOLD"
        z$reason <- paste(unique(c(archived_group$status,z$reason)),collapse=" | ")
      } else if (all(!is.finite(d[[paste0("cycle_program__",v)]]))) {
        z$status <- "HOLD"
        z$reason <- paste("fixed_cycle_gene_coverage_HOLD",z$reason,sep=" | ")
      }
      if (z$status=="eligible_support") {
        w <- d[a$support,,drop=FALSE]
        X <- design(w,spec,a$bases)$X
        y <- w[[paste0("cycle_program__",v)]]
        G <- X[,"G"]
        dat <- data.frame(y=y,X[,-1,drop=FALSE],check.names=FALSE)
        fit <- lm(y~.,data=dat,na.action=na.fail)
        stopifnot(fit$rank==ncol(X),is.finite(coef(fit)["G"]))
        effect <- unname(coef(fit)["G"])
        m0 <- mean(y[G==1])-mean(y[G==0])
        stopifnot(abs(m0-unname(lm.fit(cbind(1,G),y)$coef[2]))<1e-10)
        residual_sd <- sd(residuals(fit))
        max_leverage <- max(hatvalues(fit))
      }
    }
    row <- c(z,list(gsm_GEX=u$gsm_GEX,model="M1",effect=effect,M0_on_identical_support=m0,
                    residual_sd=residual_sd,max_leverage=max_leverage,
                    expected_direction=expected[[s]],count_source=u$count_source,
                    input_case=u$case_file,n_input_nuclei=u$n_input_nuclei))
    rows[[length(rows)+1L]] <- as.data.frame(row)
  }
  cat("CRC_M1",u$unit_id,"\n"); flush.console()
}
res <- do.call(rbind,rows)
stopifnot(nrow(res)==108,!anyDuplicated(res$plan_id))
write.csv(res,"tables/crc_unit_effects.csv.part",row.names=FALSE,na="")
cat("CRC_M1_ESTIMABLE",sum(is.finite(res$effect)),"/",nrow(res),"\n")
