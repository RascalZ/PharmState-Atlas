# Build and save all denominators before reading the first new cycle outcome.
source("scripts/type_support.R")
study <- study_tables()
u <- study$units
old <- study$old[study$old$version==main_version,,drop=FALSE]
labels <- read.csv(gzfile("support/nucleus_labels.csv.gz"),check.names=FALSE,na.strings="")
auth <- read.csv("tables/author_match_denominators.csv",check.names=FALSE,na.strings="")
cv <- read.csv("tables/normal_reference_cv.csv",check.names=FALSE,na.strings="")
ref <- jsonlite::fromJSON("checks/normal_reference_final_model.json")
stopifnot(nrow(u)==18L,nrow(old)==36L,nrow(auth)==36L,!anyDuplicated(labels$cell_id))
base <- eligible <- long <- list()
dir.create("support/provisional_models",showWarnings=FALSE)
label_column <- setNames(paste0(sig,"__",methods,"__label"),methods)
for (i in seq_len(nrow(u))) {
  unit <- u[i,]
  d <- read_case(unit$case_path,c("cell_id","D","n_counts",unname(label_column)))
  b <- read.csv(gzfile(paste0("support/original_B/",unit$unit_id,".csv.gz")),
                check.names=FALSE,na.strings="")
  b <- b[b$version==main_version,,drop=FALSE]
  lookup <- labels[labels$unit_id==unit$unit_id,,drop=FALSE]
  join <- match(d$cell_id,lookup$cell_id)
  stopifnot(nrow(d)==nrow(lookup),!anyNA(join),!anyDuplicated(join))
  lookup <- lookup[join,,drop=FALSE]
  stopifnot(identical(lookup$row_index,seq_len(nrow(d))),all(lookup$tissue==unit$tissue),
            all(lookup$gsm==unit$gsm),all(lookup$library==unit$library),all(lookup$donor==unit$donor))
  known <- lookup$lineage!="unknown"
  sample_gates <- list()
  for (m in methods) {
    o <- old[old$unit_id==unit$unit_id & old$method==m,,drop=FALSE]
    a <- auth[auth$unit_id==unit$unit_id & auth$method==m,,drop=FALSE]
    z <- b[b$method==m,,drop=FALSE]
    gname <- d[[label_column[[m]]]]
    sr <- ifelse(gname=="pred_S",1L,ifelse(gname=="pred_R",0L,NA_integer_))
    idx <- z$row_index
    stopifnot(nrow(o)==1L,nrow(a)==1L,length(sr)==a$n_scored_input,!anyDuplicated(idx),
              identical(z$cell_id,d$cell_id[idx]),all(z$G==sr[idx]),max(abs(z$D-d$D[idx]))<1e-12)
    bS <- z$G==1L
    bR <- z$G==0L
    k <- lookup[idx,,drop=FALSE]
    id <- data.frame(unit_id=unit$unit_id,donor=unit$donor,tissue=unit$tissue,gsm=unit$gsm,
                     library=unit$library,method=m,stringsAsFactors=FALSE)
    elig_types <- if(unit$tissue=="normal") named_types else "unresolved_tumor"
    for(t in elig_types) {
      named <- t!="unresolved_tumor"
      ii <- if(named) which(k$lineage==t) else which(k$lineage=="unknown")
      zz <- z[ii,,drop=FALSE]
      accepted <- named && t %in% ref$accepted_lineages
      v <- cv[cv$lineage==t,,drop=FALSE]
      g <- if(accepted) depth_gate(zz) else depth_gate(zz[FALSE,])
      why <- if(accepted) g$facts$hold_reason else {
        if(!named) "no_source_appropriate_tumor_reference"
        else paste0("reference_holdout_failed",if(!is.na(v$hold_reason)) paste0("+",v$hold_reason) else "")
      }
      stage <- if(nzchar(why)) "HOLD" else "depth_eligible"
      g$facts$hold_reason <- why
      g$facts$S_before_depth <- sum(zz$G==1)
      g$facts$R_before_depth <- sum(zz$G==0)
      x <- cbind(id,lineage=t,label_basis=if(named) "independent_normal_PDO_reference" else "unavailable",
                reference_lineage_valid=accepted, status_pre_outcome=stage,
                S_original_with_label=sum(gname=="pred_S" & lookup$lineage==t),
                R_original_with_label=sum(gname=="pred_R" & lookup$lineage==t),as.data.frame(g$facts))
      eligible[[length(eligible)+1L]] <- x
      if(stage=="depth_eligible") {
        take <- zz[g$idx,,drop=FALSE]
        stopifnot(length(g$bin)==nrow(take) && sum(take$G==1)==g$facts$S_after_depth)
        sample_gates[[length(sample_gates)+1L]] <- cbind(take,lineage=t,depth_bin=g$bin)
      }
    }
    # Long label strata preserve original middle, ties and unscored and distinguish each rejection.
    bycell <- data.frame(group=gname,lineage=lookup$lineage,label_source=lookup$label_source,
           transfer_status=lookup$transfer_status,n_input=1L,n_B164=as.integer(seq_len(nrow(d)) %in% idx))
    tall <- aggregate(cbind(n_input,n_B164)~group+lineage+label_source+transfer_status,bycell,sum)
    long[[length(long)+1L]] <- cbind(id[rep(1L,nrow(tall)),,drop=FALSE],tall)
    stopifnot(sum(tall$n_input)==nrow(d),sum(tall$n_B164)==nrow(z))
    ss <- sum(bS & known[idx])
    rr <- sum(bR & known[idx])
    us <- sum(bS)-ss
    ur <- sum(bR)-rr
    bpos <- Filter(function(e)e$method==m && e$unit_id==unit$unit_id && e$status_pre_outcome=="depth_eligible",eligible)
    eS <- sum(vapply(bpos,function(f)as.numeric(f$S_after_depth),numeric(1)))
    eR <- sum(vapply(bpos,function(f)as.numeric(f$R_after_depth),numeric(1)))
    in_ready <- lookup$lineage[idx] %in% vapply(bpos,function(f)f$lineage,character(1))
    rs <- sum(bS&in_ready)
    rt <- sum(bR&in_ready)
    stopifnot(eS<=rs,rs<=ss,eR<=rt,rt<=rr,
              sum(bS)==a$original_B_S,sum(bR)==a$original_B_R,
              sum(gname=="pred_S")==a$original_S,sum(gname=="pred_R")==a$original_R,
              a$n_native==a$n_scored_input,
              a$author_matched_B_S==0L,a$author_matched_B_R==0L,
              a$author_unmatched_B_S==sum(bS),a$author_unmatched_B_R==sum(bR))
    base[[length(base)+1L]] <- cbind(a,
       eligible_label_source=if(unit$tissue=="normal") "capeling_reference_inferred_exploratory" else "none",
       n_reference_labelled_input=sum(known),n_unknown_input=sum(!known),
       n_ref_labelled_original_S=sum(gname=="pred_S" & known),
       n_ref_labelled_original_R=sum(gname=="pred_R" & known),
       B_reference_labelled_S=ss,B_reference_labelled_R=rr,B_unknown_S=us,B_unknown_R=ur,
       B_unknown_fraction_S=us/sum(bS),B_unknown_fraction_R=ur/sum(bR),
       B_unknown_fraction_S_minus_R=us/sum(bS)-ur/sum(bR),
       depth_eligible_S=eS,depth_eligible_R=eR,n_depth_eligible_types=length(bpos),
       B_S_labelled_but_type_HOLD=ss-rs,B_R_labelled_but_type_HOLD=rr-rt,
       B_S_eligible_type_outside_support=rs-eS,B_R_eligible_type_outside_support=rt-eR,
       B_final_coverage_S=eS/sum(bS),B_final_coverage_R=eR/sum(bR), 
       original_S_not_in_B=a$original_S-sum(bS),original_R_not_in_B=a$original_R-sum(bR))
  }
  if(length(sample_gates)) {
    f <- do.call(rbind,sample_gates)
  } else {
    f <- cbind(b[FALSE,],lineage=character(),depth_bin=integer())
  }
  stopifnot(!anyDuplicated(f[,c("method","cell_id")]))
  write_gz(f,support_path(unit$unit_id))
}
den <- do.call(rbind,base)
gate <- do.call(rbind,eligible)
gg <- do.call(rbind,long)
stopifnot(nrow(den)==36,nrow(gate)==90,
   all(den$original_B_S==den$B_unknown_S+den$B_S_labelled_but_type_HOLD+
                         den$B_S_eligible_type_outside_support+den$depth_eligible_S),
   all(den$original_B_R==den$B_unknown_R+den$B_R_labelled_but_type_HOLD+
                         den$B_R_eligible_type_outside_support+den$depth_eligible_R),
   all(den$n_scored_input==den$original_S+den$original_R+den$middle+den$boundary_tie+
                          den$unscored+den$unclassifiable_finite))
write.csv(den,"tables/denominators.csv",row.names=FALSE,na="")
write.csv(gg,"tables/label_counts_by_group.csv",row.names=FALSE,na="")
write.csv(gate,"tables/type_eligibility.csv",row.names=FALSE,na="")
cat("PRE_OUTCOME_DENOMINATORS",nrow(den),nrow(gg),nrow(gate),sum(gate$status_pre_outcome=="depth_eligible"),"\n")
