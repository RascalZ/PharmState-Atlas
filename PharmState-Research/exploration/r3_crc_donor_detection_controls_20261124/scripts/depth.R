# Run only the endpoint-free design from the prior preflight. The R quartiles are also
# an independent cross-check against the Python scoring path for every native nucleus.
suppressPackageStartupMessages({library(jsonlite);library(splines)})
options(digits=17)
source_named <- function(path,names) {
  found <- character()
  for (expr in parse(path,encoding="UTF-8")) {
    if (is.call(expr) && identical(expr[[1]],quote(`<-`)) && is.symbol(expr[[2]]) &&
        as.character(expr[[2]]) %in% names && is.call(expr[[3]]) && identical(expr[[3]][[1]],as.name("function"))) {
      eval(expr, .GlobalEnv)
      found <- c(found,as.character(expr[[2]]))
    }
  }
  stopifnot(setequal(found,names))
}
pre <- "../group_round3_matched_support_20261123"
source_named(file.path(pre,"scripts/depth_support.R"),c("read_block","reason_string","support_one"))
source_named("../cross_cancer_state_refinement_20261110/support_lib.R",c("basis","design"))
source_named("../r3_irinotecan_matched_signature_controls_20261123/scripts/independent.R","labels")
stopifnot(file.exists("checks/scoring.json"))
units <- read.csv("inputs/units.csv",stringsAsFactors=FALSE)
plan <- fromJSON("protocol.json")
stopifnot(identical(plan$version,"CRC-DD-R3-v1.0"),nrow(units)==9)
run_unit <- function(bank, u) {
  unit <- u$unit_id
  prod <- file.path("cache",bank,"scores/controls",unit)
  out <- file.path("cache",bank,"support",unit)
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  n <- u$n_registered
  ids <- paste0(bank,"_C",sprintf("%03d",1:199))
  dep <- read.csv(gzfile(file.path(pre,"inputs/native_depth",paste0(unit,".csv.gz"))))
  stopifnot(identical(readLines(file.path(prod,"set_ids.txt")),ids), nrow(dep)==n,
      identical(dep$cell_id,readLines(file.path(u$raw_rel,"cells.txt"),encoding="UTF-8")),
      max(abs(dep$D-log1p(dep$n_counts)))<1e-12)
  method <- read.csv(file.path(prod,"group_audit.csv"),stringsAsFactors=FALSE,check.names=FALSE)
  ug <- method[method$method=="ucell_signed",]; bg <- method[method$method=="bcs",]
  stopifnot(identical(ug$set_id,ids),identical(bg$set_id,ids))
  mem_file <- file(file.path(out,"membership.bin.tmp"),"wb")
  basis_file <- file(file.path(out,"depth_basis.bin.tmp"),"wb")
  all_rows <- vector("list",length(ids)); all_bins <- vector("list",length(ids))
  tryCatch({
    for (j in seq_along(ids)) {
      U <- read_block(file.path(prod,"ucell.bin"),j,n,double(),8)
      B <- read_block(file.path(prod,"bcs.bin"),j,n,double(),8)
      ul <- read_block(file.path(prod,"ucell_labels.bin"),j,n,integer(),1)
      bl <- read_block(file.path(prod,"bcs_labels.bin"),j,n,integer(),1)
      g <- read_block(file.path(prod,"joint.bin"),j,n,integer(),1)
      ru <- labels(U); rb <- labels(B)
      rg <- ifelse(ru==4L & rb==4L,2L,ifelse(ru==3L & rb==3L,1L,0L))
      stopifnot(identical(ru,ul),identical(rb,bl),identical(rg,g))
      ok <- ug$status[j]=="groupable" && bg$status[j]=="groupable"
      est <- support_one(dep$D,U,B,g,ok)
      z <- est$summary
      all_rows[[j]] <- data.frame(version=plan$version,dataset_id=u$dataset_id,
          bank=bank,source_id=substring(ids[j],3),set_id=ids[j],donor_id=u$donor_id,unit_id=unit,GEX_gsm=u$GEX_gsm,
          n_registered=n,measured_up=ug$measured_up[j],measured_down=ug$measured_down[j],
          ucell_finite=ug$n_finite[j],bcs_finite=bg$n_finite[j],both_finite=sum(is.finite(U)&is.finite(B)),
          finite_fraction=sum(is.finite(U)&is.finite(B))/n,ucell_status=ug$status[j],bcs_status=bg$status[j],
          ucell_high=ug$n_S[j],ucell_low=ug$n_R[j],bcs_high=bg$n_S[j],bcs_low=bg$n_R[j],
          ucell_boundary=ug$n_boundary[j],bcs_boundary=bg$n_boundary[j],
          ucell_high_bcs_low=sum(ul==4L & bl==3L),ucell_low_bcs_high=sum(ul==3L & bl==4L),z,
          technical_status=if(z$depth_design_pass)"PASS_TECHNICAL_SUPPORT" else "HOLD",
          technical_reason=reason_string(c(if(!ok)c(paste("UCell",ug$status[j]),paste("Beyondcell",bg$status[j])),if(nchar(z$depth_design_reason))z$depth_design_reason)),
          r_label_difference_n=0L,outcome_status="NOT_RUN_SCIENTIFIC_HOLD",check.names=FALSE)
      if (!is.null(est$bins)) all_bins[[j]] <- cbind(data.frame(bank=bank,unit_id=unit,set_id=ids[j]),est$bins)
      writeBin(as.raw(est$code),mem_file)
      writeBin(as.double(est$basis),basis_file,size=8,endian="little")
    }
  },finally={close(mem_file);close(basis_file)})
  for (stem in c("membership.bin","depth_basis.bin")) {
    stopifnot(file.copy(file.path(out,paste0(stem,".tmp")),file.path(out,stem),overwrite=TRUE))
    unlink(file.path(out,paste0(stem,".tmp")))
  }
  data <- do.call(rbind,all_rows)
  write.csv(data,file.path(out,"donor_lists.csv"),row.names=FALSE,na="")
  bins <- do.call(rbind,all_bins)
  write.csv(bins,file.path(out,"bins.csv"),row.names=FALSE,na="")
  cat(bank,unit,nrow(data),sum(data$depth_design_pass),"supported\n");flush.console()
}
for(bank in c("A","B")) for (i in seq_len(nrow(units))) run_unit(bank,units[i,])
