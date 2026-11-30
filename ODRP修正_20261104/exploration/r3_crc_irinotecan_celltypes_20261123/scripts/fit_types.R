# Run only after the outcome-blind denominator and support snapshot has been verified.
source("scripts/type_support.R")
seal <- jsonlite::fromJSON("checks/type_support_freeze.json")
stopifnot(seal$status=="PASS",!seal$effect_columns_read)
project <- study_tables()
d0 <- read.csv("tables/denominators.csv",check.names=FALSE,na.strings="")
t0 <- read.csv("tables/type_eligibility.csv",check.names=FALSE,na.strings="")
ycol <- paste0("cycle_program__",main_version)
yfull <- paste0("cycle_program__",full_version)
phases <- c("retained_312_sensitivity_on_same_nuclei",
           "within_type_S_mean","within_type_R_mean","within_type_delta","within_type_abs_delta",
           "stance","within_type_near_zero","variance_S","variance_R","model_rank","model_condition",
           "model_group_residual","pooled_reference_D_mean","pooled_reference_D_min","pooled_reference_D_max",
           "depth_boundary_1","depth_knot_1","depth_knot_2","depth_boundary_2",
           "final_S","final_R","final_support_source")
fit_one <- function(z,y) {
  stopifnot(length(y)==nrow(z),all(is.finite(z$D)))
  var_s <- var(y[z$G==1])
  var_r <- var(y[z$G==0])
  a <- m1_stability(z)
  reason <- if(any(!is.finite(y)) || any(!is.finite(c(var_s,var_r))) ||
               min(var_s,var_r)<=1e-12) "outcome_degenerate_or_nonfinite" else a$design_reason
  out <- list(hold_reason=reason,var_S=var_s,var_R=var_r,diagnostics=a)
  if(nzchar(reason)) return(out)
  nz <- scoped_design(z)
  x <- nz$X
  beta <- lm.fit(x,y)$coefficients
  starter <- colMeans(x)
  low <- high <- starter
  low["G"] <- 0
  high["G"] <- 1
  mu_s <- as.numeric(high%*%beta)
  mu_r <- as.numeric(low%*%beta)
  delta <- unname(beta["G"])
  stopifnot(all(is.finite(c(mu_s,mu_r,delta))),abs((mu_s-mu_r)-delta)<1e-12)
  c(out,list(mu_s=mu_s,mu_r=mu_r,delta=delta,bases=nz$bases$D))
}

near <- function(x) if(is.na(x)) NA else (x!=0 && abs(x)<.01)
direction <- function(x) if(is.na(x)) "HOLD" else if(x>0) "positive" else if(x<0) "negative" else "zero"
fit_rows <- position_rows <- weight_rows <- sensitivity_rows <- list()
dir.create("support/final_models",showWarnings=FALSE)
for(i in seq_len(nrow(project$units))) {
  u <- project$units[i,]
  z0 <- read.csv(gzfile(support_path(u$unit_id)),check.names=FALSE,na.strings="")
  # The stored case row identifier and the original G group remain fixed at this stage.
  if(nrow(z0)) {
    case <- read_case(u$case_path,c("cell_id","D",ycol,yfull,paste0(sig,"__",methods,"__label")))
    stopifnot(identical(z0$cell_id,case$cell_id[z0$row_index]),max(abs(z0$D-case$D[z0$row_index]))<1e-12)
  }
  prior <- read.csv(gzfile(file.path("support","original_B",paste0(u$unit_id,".csv.gz"))),
                    check.names=FALSE,na.strings="")
  final <- list()
  for(m in methods) {
    original <- project$old[project$old$unit_id==u$unit_id & project$old$method==m,,drop=FALSE]
    bmain <- original[original$version==main_version,,drop=FALSE]
    bfull <- original[original$version==full_version,,drop=FALSE]
    d <- d0[d0$unit_id==u$unit_id & d0$method==m,,drop=FALSE]
    t <- t0[t0$unit_id==u$unit_id & t0$method==m,,drop=FALSE]
    stopifnot(nrow(bmain)==1L,nrow(bfull)==1L,nrow(d)==1)
    a <- prior[prior$method==m & prior$version==main_version,,drop=FALSE]
    b <- prior[prior$method==m & prior$version==full_version,,drop=FALSE]
    all_common <- setequal(a$cell_id,b$cell_id)
    same_in_B <- function(ids) all(ids %in% a$cell_id) && all(ids %in% b$cell_id)
    pooled_312 <- bfull$replicated_effect
    sensitivity_rows[[length(sensitivity_rows)+1L]] <- data.frame(
      unit_id=u$unit_id,donor=u$donor,tissue=u$tissue,method=m,scope="original_archived_B",
      lineage="all_original_B",S164=sum(a$G==1),R164=sum(a$G==0),S312=sum(b$G==1),R312=sum(b$G==0),
      exact_same_164_312_nuclei=all_common,n_same_S=sum(a$G==1 & a$cell_id %in% b$cell_id),
      n_same_R=sum(a$G==0 & a$cell_id %in% b$cell_id),cycle164=bmain$replicated_effect,
      cycle312=pooled_312,diff312_minus164=pooled_312-bmain$replicated_effect,
      flips_164_312=pooled_312*bmain$replicated_effect<0,hold_reason="")
    z <- z0[z0$method==m,,drop=FALSE]
    if(nrow(z)) stopifnot(all(z$G==as.integer(case[[paste0(sig,"__",m,"__label")]][z$row_index]=="pred_S")))
    within <- list()
    used <- list()
    for(j in seq_len(nrow(t))) {
      g <- t[j,,drop=FALSE]
      w <- g
      for(nm in phases) w[[nm]] <- NA
      w$status_within <- "HOLD"
      w$hold_reason_final <- if(is.na(g$hold_reason)) "" else g$hold_reason
      w$stance <- "HOLD"
      w$final_S <- 0L
      w$final_R <- 0L
      cs <- z[z$lineage==g$lineage,,drop=FALSE]
      if(g$status_pre_outcome=="depth_eligible") {
        stopifnot(sum(cs$G==1)==g$S_after_depth,sum(cs$G==0)==g$R_after_depth)
        y <- case[[ycol]][cs$row_index]
        f <- fit_one(cs,y)
        w$variance_S <- f$var_S
        w$variance_R <- f$var_R
        w$hold_reason_final <- f$hold_reason
        if(!nzchar(f$hold_reason)) {
          w$status_within <- "estimated"
          w$within_type_S_mean <- f$mu_s
          w$within_type_R_mean <- f$mu_r
          w$within_type_delta <- f$delta
          w$within_type_abs_delta <- abs(f$delta)
          w$stance <- direction(f$delta)
          w$within_type_near_zero <- near(f$delta)
          w$model_rank <- f$diagnostics$design_rank
          w$model_condition <- f$diagnostics$scaled_kappa
          w$model_group_residual <- f$diagnostics$group_residual_fraction
          w$pooled_reference_D_mean <- mean(cs$D)
          w$pooled_reference_D_min <- min(cs$D)
          w$pooled_reference_D_max <- max(cs$D)
          w$depth_boundary_1 <- f$bases$boundary[1]
          w$depth_boundary_2 <- f$bases$boundary[2]
          w$depth_knot_1 <- f$bases$knots[1]
          w$depth_knot_2 <- f$bases$knots[2]
          w$final_S <- g$S_after_depth
          w$final_R <- g$R_after_depth
          w$final_support_source <- file.path("support","final_models",paste0(u$unit_id,".csv.gz"))
          cs$cycle164 <- y
          used[[length(used)+1L]] <- cs
          if(same_in_B(cs$cell_id)) {
            f312 <- fit_one(cs,case[[yfull]][cs$row_index])
            h <- if(nzchar(f312$hold_reason)) NA_real_ else f312$delta
            reason <- f312$hold_reason
          } else {
            h <- NA_real_
            reason <- "some_164_typed_nuclei_outside_archived_312_B"
          }
          w$retained_312_sensitivity_on_same_nuclei <- h
          sensitivity_rows[[length(sensitivity_rows)+1L]] <- data.frame(
            unit_id=u$unit_id,donor=u$donor,tissue=u$tissue,method=m,scope="fixed_164_type_retained_B",
            lineage=w$lineage,S164=w$final_S,R164=w$final_R,S312=if(is.finite(h))w$final_S else NA_integer_,
            R312=if(is.finite(h))w$final_R else NA_integer_,exact_same_164_312_nuclei=is.finite(h),
            n_same_S=sum(cs$G==1 & cs$cell_id %in% b$cell_id),n_same_R=sum(cs$G==0 & cs$cell_id %in% b$cell_id),
            cycle164=f$delta,cycle312=h,diff312_minus164=h-f$delta,flips_164_312=h*f$delta<0,hold_reason=reason)
          within[[length(within)+1L]] <- w
        }
      } else {
        stopifnot(nrow(cs)==0L)
      }
      fit_rows[[length(fit_rows)+1L]] <- w
    }
    original_delta <- bmain$replicated_effect
    status <- "HOLD"
    hold <- "no_lineage_passed_joint_depth_gate"
    comp_hold <- hold
    nS <- nR <- 0L
    retained <- 0L
    values <- as.list(setNames(rep(NA_real_,14L),c(
      "same_nuclei_M1","own_proportions_delta","common_proportions_delta","composition_contribution_own_minus_common",
      "selection_same_nuclei_minus_original_M1","estimand_own_minus_same_nuclei",
      "reweighting_common_minus_own","total_common_minus_original","decomposition_residual",
      "same_M1_RNA_312_sensitivity","own_proportions_S_mean","own_proportions_R_mean",
      "common_proportions_S_mean","common_proportions_R_mean")))
    displayed_type <- ""
    if(u$tissue=="tumor") hold <- comp_hold <- "no_source_appropriate_tumor_reference"
    if(length(within)==0L && nrow(z)>0L) hold <- comp_hold <- "all_depth_eligible_type_outcomes_failed"
    if(length(within)) {
      ts <- do.call(rbind,within)
      on <- do.call(rbind,used)
      stopifnot(!anyDuplicated(on$cell_id))
      nS <- sum(on$G==1)
      nR <- sum(on$G==0)
      retained <- nrow(ts)
      hold <- ""
      comp_hold <- if(retained==1L) "only_one_eligible_type" else ""
      status <- if(retained==1L) "one_type_only" else "multiple_types"
      displayed_type <- paste(ts$lineage,collapse="|")
      ps <- ts$final_S/nS
      pr <- ts$final_R/nR
      pw <- (ps+pr)/2
      mu_s <- ts$within_type_S_mean
      mu_r <- ts$within_type_R_mean
      own <- ps*mu_s-pr*mu_r
      ct <- pw*(mu_s-mu_r)
      diff_term <- (ps-pr)*(mu_s+mu_r)/2
      stopifnot(abs(sum(ps)-1)<1e-12,abs(sum(pr)-1)<1e-12,abs(sum(pw)-1)<1e-12,
                abs(sum(own)-sum(ct)-sum(diff_term))<1e-12)
      values$own_proportions_delta <- sum(own)
      values$common_proportions_delta <- sum(ct)
      values$own_proportions_S_mean <- sum(ps*mu_s)
      values$own_proportions_R_mean <- sum(pr*mu_r)
      values$common_proportions_S_mean <- sum(pw*mu_s)
      values$common_proportions_R_mean <- sum(pw*mu_r)
      values$total_common_minus_original <- sum(ct)-original_delta
      if(retained>=2L) {
        values$composition_contribution_own_minus_common <- sum(diff_term)
        values$reweighting_common_minus_own <- sum(ct)-sum(own)
      }
      pooled <- fit_one(on,on$cycle164)
      if(!nzchar(pooled$hold_reason)) {
        values$same_nuclei_M1 <- pooled$delta
        values$selection_same_nuclei_minus_original_M1 <- pooled$delta-original_delta
        values$estimand_own_minus_same_nuclei <- sum(own)-pooled$delta
        residual <- (sum(ct)-original_delta)-(pooled$delta-original_delta)-
                    (sum(own)-pooled$delta)-(sum(ct)-sum(own))
        stopifnot(abs(residual)<1e-12)
        values$decomposition_residual <- residual
        if(same_in_B(on$cell_id)) {
          pooled_full <- fit_one(on,case[[yfull]][on$row_index])
          if(!nzchar(pooled_full$hold_reason)) values$same_M1_RNA_312_sensitivity <- pooled_full$delta
        }
      } else {
        hold <- paste0("same_nuclei_M1_",pooled$hold_reason)
      }
      weight_rows[[length(weight_rows)+1L]] <- data.frame(
        unit_id=u$unit_id,donor=u$donor,tissue=u$tissue,method=m,lineage=ts$lineage,
        S_type=ts$final_S,R_type=ts$final_R,S_union=nS,R_union=nR,p_S=ps,p_R=pr,common_weight=pw,
        mu_S=mu_s,mu_R=mu_r,within_type_delta=ts$within_type_delta,own_component=own,
        common_component=ct,arithmetic_own_minus_common_component=diff_term,
        composition_reportable=retained>=2L,composition_component=if(retained>=2L) diff_term else NA_real_)
      final[[length(final)+1L]] <- on
    }
    position_rows[[length(position_rows)+1L]] <- cbind(d,
       original_B_164_M1=original_delta,original_B_312_M1=pooled_312,
       original_direct_sign=direction(original_delta),original_near_zero=near(original_delta),
       status_position=status,position_hold_or_pooled_reason=hold,composition_hold_reason=comp_hold,
       n_types=retained,retained_types=displayed_type,final_S=nS,final_R=nR,
       outcome_gate_excluded_S=d$depth_eligible_S-nS,outcome_gate_excluded_R=d$depth_eligible_R-nR,
       final_coverage_S=nS/d$original_B_S,final_coverage_R=nR/d$original_B_R,
       final_coverage_all=(nS+nR)/(d$original_B_S+d$original_B_R),
       common_delta_sign=direction(values$common_proportions_delta),
       common_delta_near_zero=near(values$common_proportions_delta),
       opposite_to_original=values$common_proportions_delta*original_delta<0,
       as.data.frame(values))
  }
  file <- file.path("support","final_models",paste0(u$unit_id,".csv.gz"))
  model_nuclei <- if(length(final)) do.call(rbind,final) else cbind(z0[FALSE,],cycle164=numeric())
  stopifnot(!anyDuplicated(model_nuclei[,c("method","cell_id")]))
  write_gz(model_nuclei,file)
}
ty <- do.call(rbind,fit_rows)
pos <- do.call(rbind,position_rows)
sen <- do.call(rbind,sensitivity_rows)
wt <- if(length(weight_rows)) do.call(rbind,weight_rows) else 
  data.frame(unit_id=character(),donor=character(),tissue=character(),method=character(),lineage=character(),
     S_type=integer(),R_type=integer(),S_union=integer(),R_union=integer(),p_S=numeric(),p_R=numeric(),
     common_weight=numeric(),mu_S=numeric(),mu_R=numeric(),within_type_delta=numeric(),own_component=numeric(),
     common_component=numeric(),arithmetic_own_minus_common_component=numeric(),
     composition_reportable=logical(),composition_component=numeric())
stopifnot(nrow(pos)==36L,nrow(ty)==90L,nrow(wt)==sum(ty$status_within=="estimated"),
          all(pos$original_B_S==pos$B_unknown_S+pos$B_S_labelled_but_type_HOLD+
                                pos$B_S_eligible_type_outside_support+pos$outcome_gate_excluded_S+pos$final_S),
          all(pos$original_B_R==pos$B_unknown_R+pos$B_R_labelled_but_type_HOLD+
                                pos$B_R_eligible_type_outside_support+pos$outcome_gate_excluded_R+pos$final_R))
write.csv(ty,"tables/type_effects.csv",row.names=FALSE,na="")
write.csv(wt,"tables/type_weights.csv",row.names=FALSE,na="")
write.csv(pos,"tables/donor_positions.csv",row.names=FALSE,na="")
write.csv(sen,"tables/cycle312_same_B_support_sensitivity.csv",row.names=FALSE,na="")
cat("FITTED_TYPES",nrow(ty),sum(ty$status_within=="estimated"),nrow(pos),sum(pos$n_types>0),sum(pos$n_types>=2L),"\n")
