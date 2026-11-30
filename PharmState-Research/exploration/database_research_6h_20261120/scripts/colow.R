# Actual event fractions. Archive-based and fresh-source support use the same criterion.
source("../cross_cancer_independent_validation_20261110/support_lib.R")
phase <- commandArgs(trailingOnly=TRUE)[1]
stopifnot(phase %in% c("baseline","gse214295","gse296813"))
meta <- read.csv(paste0("inputs/colow_",phase,".csv"),stringsAsFactors=FALSE,na.strings="")
gene_sets <- read_json("inputs/colow_programs.json",simplifyVector=TRUE)
endpoint_programs <- c("EMT_program","hypoxia_program","apoptosis_program")
endpoint_versions <- c("fixed_full","apoptosis_remove_GPX1_158")
sign_id <- "sig-21426"
methods <- c("ucell_signed","bcs")
baseline <- phase=="baseline"
read_data <- function(file) {
  input <- if (endsWith(file,".gz")) gzfile(file) else file
  read.csv(input,check.names=FALSE,stringsAsFactors=FALSE,na.strings="")
}
archived_case <- function(cases,method,program) {
  hit <- Filter(function(a) {
    z <- a$summary
    z$method==method && z$program==program && z$signature_id==sign_id &&
      z$version=="common_raw4" && z$base_model=="M2" && z$cohort=="all"
  },cases)
  stopifnot(length(hit)==1)
  hit[[1]]
}
make_spec <- function(u,method,program) {
  list(plan_id=paste(u$unit_id,sign_id,method,program,"M2",sep="__"),unit_id=u$unit_id,
       dataset_id=u$dataset_id,donor_id=u$donor_id,stratum="baseline_PDO",
       cohort="all",version="common_raw4",signature_id=sign_id,method=method,
       program=program,base_model="M2")
}
same_numbers <- function(a,b,tol=0) {
  stopifnot(length(a)==length(b),all(is.na(a)==is.na(b)),
            all(abs(a[!is.na(a)]-b[!is.na(b)])<=tol))
}
base_row <- function(u,method,version) {
  list(dataset_id=u$dataset_id,unit_id=u$unit_id,donor_id=u$donor_id,
       gsm=if("gsm" %in% names(u)) u$gsm else NA_character_,data_type=u$data_type,
       n_input_cells=u$n_cells,signature_id=sign_id,signature_source="CTRP",method=method,
       version=version,apoptosis_genes=if(version=="fixed_full") 159L else 158L,
       EMT_genes=194L,hypoxia_genes=190L,status="HOLD",reason="",
       candidate_n_S=NA_integer_,candidate_n_R=NA_integer_,n_S=NA_integer_,n_R=NA_integer_,
       n_finite_score=NA_integer_,original_n_S=NA_integer_,original_n_R=NA_integer_,
       events_S=NA_integer_,events_R=NA_integer_,S_fraction=NA_real_,R_fraction=NA_real_,
       difference_pp=NA_real_,q25_EMT=NA_real_,q25_hypoxia=NA_real_,q25_apoptosis=NA_real_,
       n_equal_q25_EMT=NA_integer_,n_equal_q25_hypoxia=NA_integer_,n_equal_q25_apoptosis=NA_integer_,
       model_status=if(baseline && version=="fixed_full") NA_character_ else "descriptive_only",
       model_reason="",parent_support_same=NA,EMT_support_status="",hypoxia_support_status="",
       apoptosis_support_status="",case_source=u$case_file,count_source=u$source,
       archived_outcome_source=if(baseline) u$events else u$legacy_hold_file)
}
describe <- function(z,Y,g) {
  stopifnot(is.matrix(Y),ncol(Y)==3,nrow(Y)==length(g),all(g %in% c("pred_S","pred_R")),
            min(sum(g=="pred_S"),sum(g=="pred_R"))>=100,all(is.finite(Y)))
  q <- apply(Y,2,quantile,probs=.25,type=7,names=FALSE)
  flag <- rowSums(sweep(Y,2,q,FUN="<"))==3L
  at_threshold <- colSums(sweep(Y,2,q,FUN="=="))
  s <- g=="pred_S"; r <- !s
  z["status"] <- "ESTIMABLE_ACTUAL"
  z[c("n_S","n_R","events_S","events_R")] <- list(sum(s),sum(r),sum(flag&s),sum(flag&r))
  pS <- mean(flag[s]); pR <- mean(flag[r])
  z[c("S_fraction","R_fraction","difference_pp")] <- list(pS,pR,100*(pS-pR))
  z[c("q25_EMT","q25_hypoxia","q25_apoptosis")] <- as.list(q)
  z[c("n_equal_q25_EMT","n_equal_q25_hypoxia","n_equal_q25_apoptosis")] <- as.list(at_threshold)
  list(row=z,event=flag)
}
check_variation <- function(Y,g) {
  min(apply(Y[g=="pred_S",,drop=FALSE],2,var),apply(Y[g=="pred_R",,drop=FALSE],2,var))>1e-12
}
rows <- list()
pairs <- list()
support_diagnostics <- list()
for (i in seq_len(nrow(meta))) {
  u <- meta[i,]
  if (baseline) {
    d <- read_data(u$case_file)
    cases <- readRDS(u$support_file)
    ids <- readLines(u$cells,encoding="UTF-8")
    genes <- readLines(u$genes,encoding="UTF-8")
    stopifnot(identical(as.character(d$cell_id),ids),!anyDuplicated(genes),
              file.info(u$normalized)$size==8*length(ids)*length(genes))
    values <- readBin(u$normalized,what="double",n=length(genes)*length(ids),
                      size=8,endian="little")
    counts_log <- matrix(values,nrow=length(genes),ncol=length(ids))
    rm(values)
    stopifnot(all(is.finite(counts_log)), min(counts_log)>=0)
    score <- function(gene_list) {
      idx <- match(gene_list,genes)
      stopifnot(!anyNA(idx))
      rowMeans(t(counts_log[idx,,drop=FALSE]))
    }
    Yfull <- vapply(gene_sets[endpoint_programs],score,numeric(nrow(d)))
    Yred <- Yfull
    Yred[,3] <- score(gene_sets$apoptosis_program_158)
    for (p in endpoint_programs)
      same_numbers(Yfull[,p],d[[paste0(p,"__common_raw4")]],1e-8)
    previous <- read_data(u$events)
    thresholds <- read_data(u$thresholds)
    supports <- read_data(u$support)
  } else if (u$base_qualification=="PASS") {
    d <- read_data(u$case_file)
  } else {
    d <- NULL
  }
  if (!is.null(d)) {
    stopifnot(nrow(d)==u$n_cells,!anyDuplicated(d$cell_id))
  }
  for (method in methods) {
    label_col <- paste0(sign_id,"__",method,"__label")
    score_col <- paste0(sign_id,"__",method,"__score")
    labels <- if (is.null(d)) character() else d[[label_col]]
    root <- lapply(endpoint_versions,function(v) base_row(u,method,v))
    if (!is.null(d)) {
      fields <- c("n_finite_score","original_n_S","original_n_R")
      for (j in seq_along(root)) root[[j]][fields] <- list(
        sum(is.finite(d[[score_col]])),sum(labels=="pred_S"),sum(labels=="pred_R"))
    }
    if (baseline) {
      o <- subset(previous,method==root[[1]]$method & variant=="fixed_full" & event=="joint_low")
      os <- subset(supports,method==root[[1]]$method)
      stopifnot(nrow(o)==1,nrow(os)==1)
      support <- lapply(endpoint_programs,function(p) archived_case(cases,method,p))
      checks <- vapply(support,function(a) a$summary$status,character(1))
      ix <- sort(support[[1]]$support)
      equal <- all(vapply(support,function(a) identical(ix,sort(a$support)),logical(1)))
      g <- labels[ix]
      same_numbers(c(sum(g=="pred_S"),sum(g=="pred_R")),c(os$n_S,os$n_R))
      any_events <- !is.na(o$n_event_S) && !is.na(o$n_event_R)
      root[[1]]$model_status <- o$status
      root[[1]]$model_reason <- o$reason
      full <- red <- NULL
      for (j in seq_along(root)) {
        root[[j]][c("candidate_n_S","candidate_n_R","parent_support_same",
                    "EMT_support_status","hypoxia_support_status","apoptosis_support_status")] <-
          c(list(os$n_S,os$n_R,equal),as.list(checks))
      }
      if (any_events) {
        stopifnot(equal,all(checks=="eligible_support"),check_variation(Yfull[ix,,drop=FALSE],g))
        full <- describe(root[[1]],Yfull[ix,,drop=FALSE],g)
        same_numbers(unlist(full$row[c("n_S","n_R","events_S","events_R")]),
                     unlist(o[c("n_S","n_R","n_event_S","n_event_R")]))
        same_numbers(full$row$difference_pp,100*o$raw_S_minus_R,1e-10)
        q <- subset(thresholds,method==root[[1]]$method & variant=="fixed_full")
        same_numbers(unlist(full$row[c("q25_EMT","q25_hypoxia","q25_apoptosis")]),
                     q$q25[match(endpoint_programs,q$program)],1e-12)
        event_case <- file.path("../cross_study_results_synthesis_20261116/inputs/cases",
                               paste(u$unit_id,method,"fixed_full.csv",sep="__"))
        if (file.exists(event_case)) {
          archived <- read_data(event_case)
          stopifnot(identical(as.character(archived$cell_id),as.character(d$cell_id[ix])),
                    all(as.integer(full$event)==archived$y),
                    all(as.integer(g=="pred_S")==archived$G))
        }
        root[[1]] <- full$row
        if (check_variation(Yred[ix,,drop=FALSE],g)) {
          red <- describe(root[[2]],Yred[ix,,drop=FALSE],g)
          stopifnot(red$row$q25_EMT==full$row$q25_EMT,
                    red$row$q25_hypoxia==full$row$q25_hypoxia)
          root[[2]] <- red$row
        } else {
          root[[2]]$reason <- "reduced_apoptosis_degenerate_on_original_support"
        }
      } else {
        stopifnot(o$status=="HOLD")
        root[[1]]$reason <- root[[2]]$reason <- o$reason
      }
      pair <- as.list(u[c("dataset_id","donor_id","unit_id")])
      pair$method <- method
      pair$status <- if(is.null(full)||is.null(red)) "HOLD" else "ESTIMABLE_PAIRED"
      pair$reason <- if(is.null(full)) root[[1]]$reason else root[[2]]$reason
      pair$delta_pp <- if(pair$status=="ESTIMABLE_PAIRED") red$row$difference_pp-full$row$difference_pp else NA_real_
      for (arm in c("S","R")) {
        older <- root[[1]]
        newer <- root[[2]]
        take <- g==paste0("pred_",arm)
        pair[[paste0("n_",arm)]] <- older[[paste0("n_",arm)]]
        pair[[paste0("old_events_",arm)]] <- older[[paste0("events_",arm)]]
        pair[[paste0("new_events_",arm)]] <- newer[[paste0("events_",arm)]]
        pair[[paste0("gain_",arm)]] <- if(pair$status=="ESTIMABLE_PAIRED") sum(!full$event&red$event&take) else NA_integer_
        pair[[paste0("loss_",arm)]] <- if(pair$status=="ESTIMABLE_PAIRED") sum(full$event&!red$event&take) else NA_integer_
        if (pair$status=="ESTIMABLE_PAIRED")
          stopifnot(pair[[paste0("old_events_",arm)]]+pair[[paste0("gain_",arm)]]-
                    pair[[paste0("loss_",arm)]]==pair[[paste0("new_events_",arm)]])
      }
      pair$old_difference_pp <- root[[1]]$difference_pp
      pair$new_difference_pp <- root[[2]]$difference_pp
      pair$event_case_checked <- any_events && file.exists(event_case)
      pairs[[length(pairs)+1L]] <- as.data.frame(pair)
    } else {
      for (j in seq_along(root)) {
        if (is.null(d)) {
          root[[j]]$reason <- u$qualification_reason
          next
        }
        version_data <- d
        if (j==2) version_data[["apoptosis_program__common_raw4"]] <- d$apoptosis_program_158
        ycols <- paste0(endpoint_programs,"__common_raw4")
        supports <- lapply(endpoint_programs,function(p) preflight(version_data,make_spec(u,method,p),""))
        for (s in supports)
          support_diagnostics[[length(support_diagnostics)+1L]] <-
            as.data.frame(c(s$summary,list(endpoint_version=endpoint_versions[j])))
        status <- vapply(supports,function(a) a$summary$status,character(1))
        why <- vapply(supports,function(a) a$summary$reason,character(1))
        ix <- supports[[1]]$support
        equal <- all(vapply(supports,function(a) identical(ix,a$support),logical(1)))
        root[[j]][c("candidate_n_S","candidate_n_R","parent_support_same",
                    "EMT_support_status","hypoxia_support_status","apoptosis_support_status")] <-
          c(list(supports[[1]]$summary$n_support_S,supports[[1]]$summary$n_support_R,equal),as.list(status))
        if (any(vapply(version_data[ycols],function(y) all(!is.finite(y)),logical(1)))) {
          root[[j]]$reason <- "full_159_gene_coverage_HOLD_missing_GPX1"
        } else if (any(status!="eligible_support")) {
          root[[j]]$reason <- paste(unique(why[nzchar(why)]),collapse=" | ")
        } else if (!equal) {
          root[[j]]$reason <- "three_program_support_mismatch"
        } else {
          root[[j]] <- describe(root[[j]],as.matrix(version_data[ix,ycols]),labels[ix])$row
        }
      }
      if (phase=="gse214295") {
        o <- read_data(u$legacy_hold_file)
        old <- subset(o,unit_id==u$unit_id & method==root[[1]]$method)
        stopifnot(nrow(old)==1,old$status=="HOLD",root[[1]]$status=="HOLD")
        same_numbers(c(old$candidate_n_S,old$candidate_n_R),
                     unlist(root[[1]][c("candidate_n_S","candidate_n_R")]))
        root[[1]]$reason <- paste(old$reason,"GPX1 absent 158/159",sep=" | ")
      }
    }
    rows <- c(rows,lapply(root,as.data.frame))
  }
  cat("R4",phase,u$unit_id,"\n"); flush.console()
}
dir.create("tables",showWarnings=FALSE)
results <- do.call(rbind,rows)
stopifnot(nrow(results)==4*nrow(meta),!anyDuplicated(results[c("unit_id","method","version")]))
write.csv(results,paste0("tables/colow_",phase,".csv.part"),row.names=FALSE,na="")
if (baseline) write.csv(do.call(rbind,pairs),"tables/colow_version_pairs.csv.part",row.names=FALSE,na="")
if (length(support_diagnostics)>0)
  write.csv(do.call(rbind,support_diagnostics),paste0("tables/colow_",phase,"_support.csv.part"),
            row.names=FALSE,na="")
