# Post-match fits on the frozen equal-count bin samples, without a second asymmetric trim.
stopifnot(file.exists("checks/support_freeze.json"))
source("../cross_cancer_state_refinement_20261110/support_lib.R")
options(digits=17)
b<-read.csv("tables/rank_depth_balance.csv",check.names=FALSE,na.strings="")
con<-gzfile("support/matched_rank_depth_cells.csv.gz","rt")
m<-read.csv(con,na.strings="",check.names=FALSE);close(con)
r<-read.csv("../r3_cycle_overlap_and_controls_20261120/inputs/unit_roster.csv",na.strings="")
ys<-"cycle_program__common_raw4_remove_all11"
rows<-list()
for(i in seq_len(nrow(r))){
 u<-r[i,]; d<-NULL
 for(pair in c("ucell_only","bcs_only")){
  w<-b[b$unit_id==u$unit_id & b$pair==pair & b$arm=="S",]
  stopifnot(nrow(w)==1)
  pair_rows<-list()
  for(comp in c("both",pair)){
   z<-m[m$unit_id==u$unit_id & m$pair==pair & m$comparison==comp,,drop=FALSE]
   reason<-if(w$balance_status=="balance_pass") "" else as.character(w$reason)
   nS<-sum(z$arm=="S");nR<-sum(z$arm=="R")
   status<-"HOLD";beta<-NA_real_;rank<-kappaX<-fracG<-mixedS<-mixedR<-NA_real_
   if(!nzchar(reason)){
    if(is.null(d)){
      con<-gzfile(file.path("../r3_cycle_overlap_and_controls_20261120",u$input_file),"rt")
      d<-read.csv(con,na.strings="",check.names=FALSE);close(con)
    }
    sel<-match(z$cell_id,d$cell_id);stopifnot(!anyNA(sel),!anyDuplicated(sel),max(abs(z$D-d$D[sel]))<1e-12)
    G<-as.integer(z$arm=="S");D<-d$D[sel];y<-d[[ys]][sel]
    if(min(nS,nR)<100 || length(unique(D))<4) reason<-"fixed_support_tail_or_depth"
    if(!nzchar(reason)){
     bin<-cut(D,unique(quantile(D,seq(0,1,.2),type=7)),include.lowest=TRUE)
     counts<-table(bin,factor(G,levels=0:1));both<-colSums(counts[apply(counts>0,1,all),,drop=FALSE])
     mixedR<-unname(both[1]);mixedS<-unname(both[2])
     if(min(both)<100 || min(both/c(nR,nS))<.5)reason<-"fixed_support_mixed_bins_inadequate"
     else if(!all(is.finite(y)) || min(tapply(y,G,var))<=1e-12)reason<-"fixed_support_outcome_degenerate"
    }
    if(!nzchar(reason)){
     X<-cbind(Intercept=1,G=G,basis(D));rank<-qr(X)$rank
     kappaX<-kappa(cbind(1,scale(X[,-1,drop=FALSE])),exact=TRUE)
     fracG<-sum(qr.resid(qr(X[,-2,drop=FALSE]),G)^2)/sum((G-mean(G))^2)
     if(rank<5 || !is.finite(kappaX) || kappaX>1e8 || fracG<.05)reason<-"fixed_support_unstable_design"
     else {beta<-unname(lm.fit(X,y)$coefficients["G"]);status<-"eligible"}
    }
   }
   pair_rows[[comp]]<-data.frame(dataset_id=u$dataset_id,donor_id=u$donor_id,unit_id=u$unit_id,pair=pair,comparison=comp,
      matched_S=nS,matched_R=nR,design_rank=rank,scaled_kappa=kappaX,G_residual_fraction=fracG,mixed_S=mixedS,mixed_R=mixedR,
      local_status=status,reason=reason,effect164=beta)
  }
  p<-do.call(rbind,pair_rows);p$pair_eligible<-all(p$local_status=="eligible")
  rows[[length(rows)+1L]]<-p
 }
}
write.csv(do.call(rbind,rows),"tables/rank_depth_matched_effects.csv",row.names=FALSE,na="")
