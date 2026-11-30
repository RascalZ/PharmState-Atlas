# Use the archived support and design functions on the newly selected outcome only.
source("../cross_cancer_state_refinement_20261110/support_lib.R")
meta <- read.csv("inputs/r3_units.csv", stringsAsFactors=FALSE, na.strings="")
stopifnot(nrow(meta)==252, !anyDuplicated(meta[c("unit_id","method","version")]))
rows <- vector("list", nrow(meta))
for (uid in unique(meta$unit_id)) {
  indices <- which(meta$unit_id == uid)
  file <- meta$input_file[indices[1]]
  d <- if (is.na(file)) NULL else read.csv(gzfile(file), stringsAsFactors=FALSE,
                                         check.names=FALSE, na.strings="")
  for (i in indices) {
    u <- meta[i,]
    spec <- c(as.list(u[c("unit_id","dataset_id","donor_id","stratum","signature_id",
                         "method","version","program")]),
      list(plan_id=paste(uid,u$version,u$signature_id,u$method,u$program,"M1",sep="__"),
           cohort="all",base_model="M1"))
    archive_ok <- is.finite(u$archived_m0_effect)
    gate <- if (archive_ok) "" else u$archived_m0_status
    a <- preflight(d, spec, if (is.na(gate)) "source_unavailable" else gate)
    z <- a$summary
    full <- matched <- adjusted <- direct <- full_direct <- NA_real_
    residual_sd <- residual_sd_S <- residual_sd_R <- max_hat <- max_abs_studentized <- NA_real_
    if (!is.null(d)) {
      stopifnot(nrow(d)==u$n_registered_cells, !anyDuplicated(d$cell_id),
                all(d$unit_id==uid), all(d$donor_id==u$donor_id))
    }
    if (archive_ok) {
      stopifnot(!is.null(d))
      lab <- d[[paste0(u$signature_id,"__",u$method,"__label")]]
      sc <- d[[paste0(u$signature_id,"__",u$method,"__score")]]
      y <- d[[paste0(u$program,"__",u$version)]]
      ix <- which(lab %in% c("pred_S","pred_R") & is.finite(sc) & is.finite(y))
      g <- as.integer(lab[ix]=="pred_S")
      stopifnot(sum(is.finite(sc))==u$archived_m0_n_finite,
                sum(g==1)==u$archived_m0_n_S, sum(g==0)==u$archived_m0_n_R,
                u$n_distinct_archived>=4, min(sum(g==1),sum(g==0))>=100)
      full_direct <- mean(y[ix][g==1])-mean(y[ix][g==0])
      full <- unname(lm.fit(cbind(1,g),y[ix])$coef[2])
      stopifnot(abs(full-u$archived_m0_effect)<1e-10, abs(full-full_direct)<1e-10)
      if (z$status=="eligible_support") {
        sub <- d[a$support,,drop=FALSE]
        Y <- y[a$support]
        X <- design(sub,spec,a$bases)$X
        G <- X[,"G"]
        direct <- mean(Y[G==1])-mean(Y[G==0])
        matched <- unname(lm.fit(cbind(1,G),Y)$coef[2])
        stopifnot(abs(matched-direct)<1e-10)
        dat <- data.frame(Y=Y, X[,-1,drop=FALSE],check.names=FALSE)
        fit <- lm(Y~.,data=dat,na.action=na.fail)
        stopifnot(fit$rank==ncol(X), is.finite(coef(fit)["G"]))
        adjusted <- unname(coef(fit)["G"])
        res <- residuals(fit)
        h <- hatvalues(fit)
        residual_sd <- sd(res); residual_sd_S <- sd(res[G==1]); residual_sd_R <- sd(res[G==0])
        max_hat <- max(h)
        sig <- sqrt(sum(res^2)/df.residual(fit))
        if (sig>0) max_abs_studentized <- max(abs(res/(sig*sqrt(1-h))))
      }
    }
    rows[[i]] <- cbind(u, as.data.frame(z[setdiff(names(z),names(u))]),
      M0_full=full,M0_full_direct=full_direct,M0_on_M1=matched,M0_on_M1_direct=direct,
      M1=adjusted, M0_status=if(archive_ok) "ESTIMABLE" else "HOLD",
      M1_status=if(is.finite(adjusted)) "ESTIMABLE" else "HOLD",
      M1_HOLD_reason=if(is.finite(adjusted)) "" else if(!archive_ok) paste(
        unique(c(gate, if (!is.na(z$reason) && nzchar(z$reason)) z$reason)),collapse=" | ") else z$reason,
      D_knots=if(is.null(a$bases)) NA else paste(a$bases$D$knots,collapse="|"),
      D_boundary=if(is.null(a$bases)) NA else paste(a$bases$D$boundary,collapse="|"),
      residual_sd=residual_sd,residual_sd_S=residual_sd_S,residual_sd_R=residual_sd_R,
      max_hat=max_hat,max_abs_studentized=max_abs_studentized)
  }
}
dir.create("tables",showWarnings=FALSE)
write.csv(do.call(rbind,rows),"tables/five_fu_units.csv.part",row.names=FALSE,na="")
cat("R3_UNIT_FITS", sum(vapply(rows,function(z) is.finite(z$M0_full),logical(1))),
    sum(vapply(rows,function(z) is.finite(z$M1),logical(1))), "\n")
