# Frozen M2 support and identical-row M1/M2 contrasts.
suppressPackageStartupMessages(library(jsonlite))
options(digits=17)
case_root <- normalizePath(".", winslash="/", mustWork=TRUE)
source(file.path(case_root, "../../cross_cancer_state_refinement_20261110/support_lib.R"), encoding="UTF-8")
roster <- read.csv("roster.csv", stringsAsFactors=FALSE, check.names=FALSE)
counts <- fromJSON("coverage_counts.json", simplifyVector=FALSE)
native_version <- "common_raw4_remove_all11"
rows <- list()
support <- list()
first_eligible <- list()
for (j in seq_len(nrow(roster))) {
    u <- roster[j,]
    conn <- gzfile(file.path("cells",paste0(u$unit,".csv.gz")), "rt")
    d <- read.csv(conn, check.names=FALSE, na.strings=c("","NA"))
    close(conn)
    stopifnot(nrow(d)==u$n_registered)
    d$set__joint__label <- c("outside","pred_R","pred_S")[1L+d$joint]
    d$set__joint__score <- d$score
    d[[paste0("cycle_program__",native_version)]] <- d$cycle164
    for (v in c("primary","full","common")) {
        spec <- list(signature_id="set",method="joint",program="repair",version=native_version,
                     cohort="all",base_model="M2",unit_id=u$unit,donor_id=u$donor,dataset_id=u$dataset_id)
        d[[paste0("repair__",native_version)]] <- d[[v]]
        coverage <- counts[[u$study]][[v]]
        pf <- preflight(if (isTRUE(coverage$sufficient)) d else NULL,spec,"insufficient_gene_coverage")
        z <- pf$summary; use <- pf$support
        support[[length(support)+1L]] <- as.data.frame(c(z,list(geneset=v)))
        for (m in c("depth","depth_cycle")) {
            effect <- NA_real_
            if (z$status=="eligible_support") {
                s <- spec
                if (m=="depth") s$base_model <- "M1"
                X <- design(d[use,,drop=FALSE],s,pf$bases)$X
                stopifnot(qr(X)$rank==ncol(X),sum(X[,"G"]==1)==z$n_support_S)
                effect <- unname(lm.fit(X, d[[v]][use])$coefficients["G"])
                stopifnot(is.finite(effect))
                if (v=="primary" && is.null(first_eligible[[u$study]])) first_eligible[[u$study]] <- u$unit
                if (v=="primary" && identical(first_eligible[[u$study]], u$unit)) {
                    t <- as.data.frame(X)
                    names(t) <- c("intercept","G",paste0("spline_",seq_len(ncol(X)-2L)))
                    t$cell_index_zero_based <- use-1L
                    t$y <- d[[v]][use]
                    write.csv(t,file.path("cells",paste0(u$unit,"_",m,"_design.csv")),row.names=FALSE)
                }
            }
            rows[[length(rows)+1L]] <- data.frame(study=u$study,donor=u$donor,unit=u$unit,model=m,geneset=v,
                      high_n=z$n_support_S,low_n=z$n_support_R,n_genes=coverage$n_genes,
                      status=if(z$status=="eligible_support")"estimated" else "HOLD",reason=z$reason,effect=effect)
        }
    }
}
write.csv(do.call(rbind, rows),"donor_effects.csv",row.names=FALSE,na="")
write.csv(do.call(rbind, support),"support_audit.csv",row.names=FALSE,na="")

