src <- "../r3_crc_and_manuscript_20261120/inputs/scoring/GSE294559_P001/cells.csv.gz"
case <- read.csv(gzfile(src),check.names=FALSE,na.strings="")
d <- read.csv("inputs/audit_P001_BG001_ready.csv",check.names=FALSE)
rows <- list()
for (sid in unique(d$signature_id)) for (method in unique(d$method)) {
  f <- d[d$signature_id==sid & d$method==method,,drop=FALSE]
  depth <- log1p(case$n_counts)
  lab <- case[[paste(sid,method,"label",sep="__")]]
  scores <- case[[paste(sid,method,"score",sep="__")]]
  good <- is.finite(scores)&is.finite(case$cycle_program__common_raw4_remove_all11)&is.finite(depth)
  S <- good&lab=="pred_S"
  Q <- good&lab=="pred_R"
  lo <- max(quantile(depth[S],.05,type=7),quantile(depth[Q],.05,type=7))
  hi <- min(quantile(depth[S],.95,type=7),quantile(depth[Q],.95,type=7))
  keep <- (S|Q)&depth>=lo&depth<=hi
  stopifnot(identical(case$cell_id[keep],f$cell_id),identical(as.integer(S[keep]),f$G),
            max(abs(depth[keep]-f$D))<1e-12)
  beta <- unname(coef(lm(Y_from_counts ~ G + splines::ns(D,df=3),data=f,na.action=na.fail))["G"])
  expected <- unique(f$stored_weighted_effect)
  stopifnot(length(expected)==1L,is.finite(beta),abs(beta-expected)<1e-12)
  rows[[length(rows)+1]] <- data.frame(dataset_id="GSE294559",donor_id="GSE294559::P001",
     unit_id="GSE294559_P001",signature_id=sid,method=method,draw_id="BG001",
     n_S=sum(f$G==1),n_R=sum(f$G==0),OLS_effect=beta,weighted_effect=expected,absolute_error=abs(beta-expected))
}
r <- do.call(rbind,rows)
stopifnot(nrow(r)==6)
write.csv(r,"checks/P001_BG001_independent.csv",row.names=FALSE)
cat("BG001 from original counts, independently fitted with lm, all six P001 effects. Max abs difference",
    format(max(r$absolute_error),digits=17),"\n")
