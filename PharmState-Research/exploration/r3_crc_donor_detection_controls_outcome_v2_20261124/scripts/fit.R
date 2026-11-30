# The original project preflight, depth basis and M1 estimator, pointed at readonly
# score arrays, with archive parity required before fitting the two new banks.
suppressPackageStartupMessages(library(jsonlite))
source("../cross_cancer_state_refinement_20261110/support_lib.R",encoding="UTF-8")
options(digits=17)
plan <- fromJSON("protocol.json")
stopifnot(plan$version=="CRC-DD-R3-v2.0",file.exists("checks/outcome_from_raw.csv"))
old <- "../r3_irinotecan_matched_signature_controls_20261123"
blind <- "../r3_crc_donor_detection_controls_20261124"
spec0 <- list(dataset_id="GSE294559",cohort="all",version="common_raw4_remove_all11",signature_id="set",method="joint",
              base_model="M1",program="cycle_program")
units <- read.csv("inputs/units.csv",stringsAsFactors=FALSE)
arch <- read.csv(file.path(old,"tables/primary_real_replay.csv"),stringsAsFactors=FALSE)
truth <- arch[arch$dataset_id=="GSE294559",]
stopifnot(nrow(truth)==9,nrow(units)==9,sum(units$n_registered)==48827)
one <- function(bank,u) {
  src <- if(bank=="REAL")file.path(old,"scores/real",u$unit_id) else file.path(blind,"cache",bank,"scores/controls",u$unit_id)
  ids <- readLines(file.path(src,"set_ids.txt"))
  stopifnot(identical(ids,if(bank=="REAL")"REAL" else paste0(bank,"_C",sprintf("%03d",1:199))))
  output <- file.path("fits",bank,u$unit_id)
  dir.create(output,recursive=TRUE,showWarnings=FALSE)
  n <- u$n_registered
  yname <- plan$readout
  data <- read.csv(gzfile(file.path(u$raw_rel,"cells.csv.gz")),check.names=FALSE,na.strings="",stringsAsFactors=FALSE)
  dat <- data[,c("cell_id","D",yname)]
  stopifnot(identical(dat$cell_id,readLines(file.path(u$raw_rel,"cells.txt"),encoding="UTF-8")),nrow(dat)==n,
            !anyDuplicated(dat$cell_id),max(abs(log1p(data$n_counts)-dat$D))<1e-12)
  parents <- read.csv(file.path(src,"group_audit.csv"),stringsAsFactors=FALSE,na.strings="")
  gcon <- file(file.path(src,"joint.bin"),"rb");scon <- file(file.path(src,"ucell.bin"),"rb")
  out <- file(file.path(output,"native_support.bin.partial"),"wb")
  res <- vector("list",length(ids))
  spec <- c(list(unit_id=u$unit_id,donor_id=u$donor_id),spec0)
  tryCatch({
    for (j in seq_along(ids)) {
      grp <- readBin(gcon,"integer",n,size=1,signed=FALSE)
      score <- readBin(scon,"double",n,size=8,endian="little")
      stopifnot(length(grp)==n,length(score)==n,all(grp %in% 0:2))
      dat$set__joint__label <- c("outside","pred_R","pred_S")[grp+1L]
      dat$set__joint__score <- score
      h <- parents[parents$set_id==ids[j],]
      stopifnot(nrow(h)==2L)
      both <- all(h$status=="groupable")
      obj <- preflight(dat,spec)
      z <- obj$summary
      if (!both) {
        z$status<-"HOLD"
        z$reason<-paste(c(paste(h$method[h$status!="groupable"],h$status[h$status!="groupable"],sep=":"),z$reason),collapse=";")
      } else z$reason<-gsub("original_grouping_HOLD","joint_raw_tail_lt100",z$reason,fixed=TRUE)
      keep <- obj$support; codes <- raw(n)
      high <- dat[[yname]][keep[grp[keep]==2L]]; low <- dat[[yname]][keep[grp[keep]==1L]]
      effect <- NA_real_
      if (z$status=="eligible_support") {
        X<-design(dat[keep,,drop=FALSE],spec,obj$bases)$X
        stopifnot(qr(X)$rank==5L,sum(X[,"G"]==1)==z$n_support_S,sum(X[,"G"]==0)==z$n_support_R)
        effect<-unname(lm.fit(X,dat[[yname]][keep])$coefficients["G"])
        if (!is.finite(effect)) { z$status<-"HOLD"; z$reason<-"nonfinite_M1_effect";effect<-NA_real_ }
      }
      if(length(keep)) codes[keep]<-as.raw(grp[keep]+if (is.finite(effect)) 2L else 0L)
      writeBin(codes,out)
      z$set_id<-ids[j]; z$bank<-bank; z$GEX_gsm<-u$GEX_gsm; z$n_registered<-n
      z$both_groupable<-both;z$finite_outcome<-sum(is.finite(dat[[yname]]))
      z$var_high<-if(length(high)>1)var(high) else NA_real_;z$var_low<-if(length(low)>1)var(low) else NA_real_
      z$fit_high<-if(is.finite(effect))length(high) else 0L;z$fit_low<-if(is.finite(effect))length(low) else 0L
      # Preserve full binary64 precision through the text handoff.
      z$effect<-if(is.finite(effect))sprintf("%.17g",effect) else NA_character_
      res[[j]]<-as.data.frame(z,stringsAsFactors=FALSE)
      if(bank=="REAL") {
        ref<-truth[truth$unit_id==u$unit_id,]
        original<-readBin(file.path(old,"fits/real",u$unit_id,"support.bin"),"raw",n)
        stopifnot(nrow(ref)==1L,identical(original,codes),z$status==ref$status,abs(effect-ref$true_effect)<1e-12,
                  z$fit_high==ref$fit_S,z$fit_low==ref$fit_R)
      }
    }
  },finally={close(gcon);close(scon);close(out)})
  tmp<-file.path(output,"native_support.bin.partial"); final<-file.path(output,"native_support.bin")
  if(file.exists(final)) {
    stopifnot(identical(unname(tools::md5sum(final)),unname(tools::md5sum(tmp))))
    unlink(tmp)
  } else stopifnot(file.rename(tmp,final))
  tab<-do.call(rbind,res);write.csv(tab,file.path(output,"unit_effects.csv"),row.names=FALSE,na="")
  cat(bank,u$unit_id,sum(tab$status=="eligible_support"),"/",nrow(tab)," eligible\n");flush.console()
}
for (bank in c("REAL","A","B")) {
  for (i in seq_len(nrow(units))) one(bank,units[i,])
  if(bank=="REAL")cat("All nine real effects, native support memberships and fitted tail counts match the archive.\n")
}
