# Reuse the released M1 preflight and fit routines for the fixed tissue comparison.
args <- commandArgs(TRUE)
stopifnot(length(args)==1L, args[1] %in% c("replay","preflight","estimate"))
mode <- args[1]
REF <- "../cross_cancer_state_refinement_20261110"
R3 <- "../r3_cycle_overlap_and_controls_20261120"
PREV <- "../branch_gbm_erlotinib_regions_20261123/followup_malignant_cycle_20261123"
source(file.path(REF,"support_lib.R"))
source_functions <- c("outcome","fit_on","check_intersection")
operators <- Filter(function(x) {
  is.call(x) && identical(x[[1]],as.name("<-")) && is.symbol(x[[2]]) &&
    as.character(x[[2]]) %in% source_functions
}, as.list(parse(file.path(R3,"scripts/pair_cycle.R"))))
stopifnot(length(operators)==length(source_functions))
for (operator in operators) eval(operator)

sig <- "sig-21304"
meth <- c("ucell_signed","bcs")
ver <- c("164"="common_raw4_remove_all11","312"="common_raw4")

read_csv <- function(file) read.csv(file,check.names=FALSE,na.strings=c("","NA"),fileEncoding="UTF-8-BOM")
read_old <- function(file) read.csv(gzfile(file),check.names=FALSE,na.strings=c("","NA"))
out_csv <- function(rows,file) write.csv(rows,file,row.names=FALSE,na="")
jwrite <- function(x,p) write_json(x,p,pretty=TRUE,auto_unbox=TRUE)
tissue <- subset(read_csv("tables/01_sample_label_counts.csv"),material=="tissue")
explant <- read_csv("tables/01_explant_roster.csv")
explant$material <- "explant"
explant$analysis_role <- "archived_numbered_explant"
meta_cols <- c("donor","region","gsm","material","analysis_role","source_sample",
               "n_all_cellranger","n_author_qc","n_malignant")
meta <- rbind(tissue[meta_cols],explant[meta_cols])
stopifnot(nrow(tissue)==11L,nrow(explant)==16L,!anyDuplicated(meta$gsm))
arch <- subset(read_csv(file.path(PREV,"tables/unit_cycle_estimates.csv")),
               cohort=="author_malignant_own_support")
spec <- function(id,method,version) {
  list(plan_id=paste(id,method,version,"author_malignant",sep="__"),unit_id=paste0("GSE173278__",id),
       signature_id=sig,method=method,program="cycle_program",version=ver[[version]],base_model="M1",
       cohort="author_malignant")
}

read_case <- function(gsm,material) {
  if (material=="tissue" || mode=="replay") {
    d <- read_csv(file.path("cache",gsm,"cells.csv"))
    stopifnot(all(d$gsm==gsm))
  } else {
    d <- read_old(file.path(REF,"inputs",paste0("GSE173278__",gsm),"cells.csv.gz"))
    stopifnot(all(d$unit_id==paste0("GSE173278__",gsm)))
  }
  d$author_cell_type[is.na(d$author_cell_type)] <- "unlabeled_author"
  stopifnot(!anyDuplicated(d$cell_id), all(abs(d$D-log1p(d$n_counts))<1e-12))
  d
}

prepare_case <- function(d,gsm,method,version) {
  s <- spec(gsm,method,version)
  z <- preflight(d,s)
  z$spec <- s
  z
}

assert_archive <- function(case,d,gsm,method,version,fit) {
  archived <- arch[arch$gsm==gsm & arch$method==method & arch$version==as.integer(version),]
  stopifnot(nrow(archived)==1L)
  current <- case$summary
  stopifnot(current$status==archived$status,
            current$n_original_S==archived$original_high,current$n_original_R==archived$original_low,
            current$n_complete_S==archived$complete_high,current$n_complete_R==archived$complete_low,
            current$n_support_S==archived$support_high,current$n_support_R==archived$support_low,
            abs(current$D_low-archived$depth_low)<1e-12,abs(current$D_high-archived$depth_high)<1e-12,
            abs(fit-archived$estimate)<1e-12)
  archived
}

fit_case <- function(d,case) {
  if (case$summary$status!="eligible_support") return(NA_real_)
  X <- design(d[case$support,,drop=FALSE],case$spec,case$bases)$X
  fit_on(d,case$spec,case$support,X)
}

if (mode=="replay") {
  proof <- fromJSON("checks/replay_scores.json")
  stopifnot(proof$status=="ALL_ARCHIVED_CELLS_SCORES_LABELS_AND_CYCLES_MATCH")
  id <- proof$gsm
  d <- read_case(id,"explant")
  history <- read_old(file.path(REF,"inputs",paste0("GSE173278__",id),"cells.csv.gz"))
  history$author_cell_type[is.na(history$author_cell_type)] <- "unlabeled_author"
  stopifnot(identical(d$cell_id,history$cell_id))
  results <- list()
  for (method in meth) for (version in names(ver)) {
    case <- prepare_case(d,id,method,version)
    old <- prepare_case(history,id,method,version)
    stopifnot(identical(case$support,old$support))
    value <- fit_case(d,case)
    archived <- assert_archive(case,d,id,method,version,value)
    results[[length(results)+1L]] <- data.frame(
      gsm=id,method=method,version=version,original_high=case$summary$n_original_S,
      original_low=case$summary$n_original_R,malignant_high=case$summary$n_subset_S,
      malignant_low=case$summary$n_subset_R,support_high=case$summary$n_support_S,
      support_low=case$summary$n_support_R,archived_estimate=archived$estimate,replayed_estimate=value,
      absolute_error=abs(archived$estimate-value),support_cells_replayed=TRUE)
  }
  res <- do.call(rbind,results)
  out_csv(res,"checks/replay_M1.csv")
  jwrite(list(status="MATCH_ARCHIVED_M1",gsm=id,rows=nrow(res),maximum_error=max(res$absolute_error),
              R=as.character(getRversion()),splines=as.character(packageVersion("splines")),
              prior_support_and_both_versions=TRUE),"checks/replay_M1.json")
  cat("REPLAY_M1_MATCH",id,nrow(res),"cases\n")
  quit(save="no",status=0)
}

stopifnot(fromJSON("checks/replay_M1.json")$status=="MATCH_ARCHIVED_M1")

make_eligibility <- function(meta_row,case,d,method,version) {
  z <- case$summary
  value <- d[[paste0(sig,"__",method,"__score")]]
  finite <- value[is.finite(value)]
  q <- if(length(finite)) quantile(finite,c(.25,.75),type=7,names=FALSE) else rep(NA_real_,2)
  # These diagnostics remain visible even when the frozen grouping step is HOLD.
  strict <- if (all(is.finite(q))) c(sum(finite>q[2]),sum(finite<q[1])) else c(NA_integer_,NA_integer_)
  stage <- if (!length(finite) || length(finite)<400L) "finite_scores_lt400"
  else if (length(unique(finite))<4L) "distinct_scores_lt4"
  else if (q[1]>=q[2]) "quartile_boundaries_collapsed"
  else if (min(strict)<100L) "strict_tails_lt100"
  else if (min(z$n_complete_S,z$n_complete_R)<100L) "malignant_complete_tails_lt100"
  else if (min(z$n_support_S,z$n_support_R)<100L) "malignant_depth_support_lt100"
  else if (z$status=="HOLD") "overlap_or_model_gate" else "eligible"
  finiteness <- if(z$n_original_S && z$n_original_R)
    z$n_subset_S/z$n_original_S-z$n_subset_R/z$n_original_R else NA_real_
  cbind(meta_row,data.frame(method=method,version=version,n_type_unknown_in_qc=sum(d$author_cell_type=="unlabeled_author"),
    n_finite=z$n_original_finite,n_distinct=length(unique(finite)),q25=q[1],q75=q[2],
    diagnostic_strict_high=strict[1],diagnostic_strict_low=strict[2],
    grouped_high=z$n_original_S,grouped_low=z$n_original_R,malignant_high=z$n_subset_S,malignant_low=z$n_subset_R,
    complete_high=z$n_complete_S,complete_low=z$n_complete_R,
    support_high=z$n_support_S,support_low=z$n_support_R,overlap_high=z$n_mixed_S,overlap_low=z$n_mixed_R,
    depth_low=z$D_low,depth_high=z$D_high,rank=z$design_rank,kappa=z$scaled_kappa,residual_fraction=z$G_residual_fraction,
    malignant_fraction_high_minus_low=finiteness,earliest_failed_stage=stage,status=z$status,reason=z$reason))
}

case_key <- function(gsm,method,version) paste(gsm,method,version,sep=":")

if (mode=="preflight") {
  banks <- frames <- results <- list()
  for (i in seq_len(nrow(meta))) {
    sample <- meta[i,]
    gsm <- sample$gsm
    d <- read_case(gsm,sample$material)
    stopifnot(nrow(d)==sample$n_author_qc,sum(d$author_cell_type=="malignant")==sample$n_malignant)
    frames[[gsm]] <- d
    for (method in meth) for (version in names(ver)) {
      case <- prepare_case(d,gsm,method,version)
      banks[[case_key(gsm,method,version)]] <- case
      results[[length(results)+1L]] <- make_eligibility(sample,case,d,method,version)
    }
  }
  eligible <- do.call(rbind,results)
  stopifnot(nrow(eligible)==108L)
  out_csv(eligible,"tables/02_sample_method_eligibility.csv")
  saveRDS(list(banks=banks,frames=frames,eligible=eligible),"cache/eligibility_checkpoint.rds",compress=FALSE)
  jwrite(list(status="QUALIFICATION_FROZEN_PRIOR_TO_TISSUE_FITS",rows=nrow(eligible),
              sampled_tissue_libraries=nrow(tissue),archived_explant_units=nrow(explant),
              table_md5=unname(tools::md5sum("tables/02_sample_method_eligibility.csv")),
              cache_md5=unname(tools::md5sum("cache/eligibility_checkpoint.rds"))),
         "checks/prefit_eligibility.json")
  cat("QUALIFICATION_WRITTEN",nrow(eligible),"rows\n")
  quit(save="no",status=0)
}

lock <- fromJSON("checks/prefit_eligibility.json")
stopifnot(lock$status=="QUALIFICATION_FROZEN_PRIOR_TO_TISSUE_FITS",
          lock$table_md5==unname(tools::md5sum("tables/02_sample_method_eligibility.csv")),
          lock$cache_md5==unname(tools::md5sum("cache/eligibility_checkpoint.rds")))
cache <- readRDS("cache/eligibility_checkpoint.rds")
banks <- cache$banks
frames <- cache$frames
units <- cache$eligible
units$estimate <- NA_real_
units$estimate_origin <- ""
for (i in seq_len(nrow(units))) {
  u <- units[i,]
  if (u$status!="eligible_support") next
  gsm <- u$gsm
  case <- banks[[case_key(gsm,u$method,u$version)]]
  d <- frames[[gsm]]
  beta <- fit_case(d,case)
  if (u$material=="explant") {
    archived <- assert_archive(case,d,gsm,u$method,u$version,beta)
    units$estimate[i] <- archived$estimate
    units$estimate_origin[i] <- "frozen_archived_explant"
  } else {
    units$estimate[i] <- beta
    units$estimate_origin[i] <- "raw_tissue_M1"
  }
}
units$near_zero <- !is.na(units$estimate) & units$estimate!=0 & abs(units$estimate)<.01
out_csv(units,"tables/03_unit_effects.csv")

get_common_units <- function(donor,region) {
  u <- units[units$donor==donor & units$region==region & units$version=="164" &
    units$analysis_role %in% c("primary_representative","primary_candidate","archived_numbered_explant"),]
  pick <- tapply(u$status=="eligible_support",u$gsm,function(x) length(x)==2L && all(x))
  picked <- names(pick)[pick]
  selected <- unique(u[u$gsm %in% picked,c("gsm","material")])
  if (length(unique(selected$material))==2L) selected else NULL
}

intersection_rows <- list()
reranked <- list()
for (donor in unique(meta$donor)) for (region in 1:2) {
  chosen <- get_common_units(donor,region)
  if (is.null(chosen)) next
  for (method in meth) {
    own <- lapply(chosen$gsm,function(gsm) banks[[case_key(gsm,method,"164")]])
    low <- max(vapply(own,function(x) x$summary$D_low,numeric(1)))
    high <- min(vapply(own,function(x) x$summary$D_high,numeric(1)))
    for (j in seq_len(nrow(chosen))) {
      gsm <- chosen$gsm[j]
      d <- frames[[gsm]]
      case <- own[[j]]
      ss <- case$support
      ix <- if (low<high) ss[d$D[ss]>=low & d$D[ss]<=high] else integer()
      lab <- d[[paste0(sig,"__",method,"__label")]]
      kept <- c(sum(lab[ix]=="pred_S"),sum(lab[ix]=="pred_R"))
      gate <- if (min(kept)<100L) list(reason=if(low>=high) "empty_cross_material_window" else "intersection_tail_lt100")
              else check_intersection(d,case,case,ix)
      estimate <- if (nzchar(gate$reason)) NA_real_ else fit_on(d,case$spec,ix,gate$X)
      intersection_rows[[length(intersection_rows)+1L]] <- data.frame(
        donor=donor,region=region,gsm=gsm,material=chosen$material[j],method=method,version=164,
        D_low=low,D_high=high,support_high=kept[1],support_low=kept[2],
        status=if(nzchar(gate$reason)) "HOLD" else "ESTIMABLE",reason=gate$reason,estimate=estimate)
    }
  }
  selected_measurements <- units[units$version=="164" & units$gsm %in% chosen$gsm,]
  imbalance <- max(abs(selected_measurements$malignant_fraction_high_minus_low),na.rm=TRUE)
  if (is.finite(imbalance) && imbalance>=.20) {
    for (j in seq_len(nrow(chosen))) for (method in meth) {
      gsm <- chosen$gsm[j]
      d <- frames[[gsm]]
      score <- paste0(sig,"__",method,"__score")
      label <- paste0(sig,"__",method,"__label")
      d[[score]][d$author_cell_type!="malignant"] <- NA_real_
      x <- d[[score]]
      f <- is.finite(x)
      lab <- rep("not_scored",nrow(d))
      if (sum(f)>=400L && length(unique(x[f]))>=4L) {
        q <- quantile(x[f],c(.25,.75),type=7,names=FALSE)
        if (q[1]<q[2] && min(sum(x[f]<q[1]),sum(x[f]>q[2]))>=100L) {
          lab[f] <- "middle";lab[f & (x==q[1] | x==q[2])] <- "boundary_tie"
          lab[f & x<q[1]] <- "pred_R";lab[f & x>q[2]] <- "pred_S"
        }
      }
      d[[label]] <- lab
      case <- prepare_case(d,gsm,method,"164")
      z <- case$summary
      reranked[[length(reranked)+1L]] <- data.frame(donor,region,gsm,material=chosen$material[j],method,
        trigger_max_absolute_malignant_fraction_difference=imbalance,
        n_malignant_finite=z$n_original_finite,grouped_high=z$n_original_S,grouped_low=z$n_original_R,
        support_high=z$n_support_S,support_low=z$n_support_R,status=z$status,reason=z$reason,estimate=fit_case(d,case))
    }
  }
}

write_planned <- function(data,headers,path) {
  if (length(data)) out_csv(do.call(rbind,data),path)
  else out_csv(as.data.frame(setNames(rep(list(character()),length(headers)),headers)),path)
}
write_planned(intersection_rows,c("donor","region","gsm","material","method","version","D_low","D_high",
              "support_high","support_low","status","reason","estimate"),"tables/04_cross_material_depth_unit_effects.csv")
write_planned(reranked,c("donor","region","gsm","material","method","trigger_max_absolute_malignant_fraction_difference",
              "n_malignant_finite","grouped_high","grouped_low","support_high","support_low","status","reason","estimate"),
              "tables/04_malignant_first_unit_effects.csv")
jwrite(list(status="ESTIMATION_FINISHED",own_unit_rows=nrow(units),cross_material_unit_rows=length(intersection_rows),
            malignant_first_rows=length(reranked),R=as.character(getRversion()),splines=as.character(packageVersion("splines")),
            prefit_table_md5=lock$table_md5),"checks/fit_done.json")
cat("ESTIMATION_FINISHED",nrow(units),"own-support rows\n")
