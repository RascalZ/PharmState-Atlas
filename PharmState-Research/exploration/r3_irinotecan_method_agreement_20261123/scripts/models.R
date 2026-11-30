# Within-culture joint groups. Gate mode saves counts and IDs without fitting outcome coefficients.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1,args %in% c("gate","fit"))
mode <- args[1]
stopifnot(file.exists("checks/membership_freeze.json"))
if (mode=="fit") stopifnot(file.exists("checks/support_freeze.json"))
source("../cross_cancer_state_refinement_20261110/support_lib.R")
options(digits=17)
sig <- "sig-20898"
version <- "common_raw4_remove_all11"
rna <- paste0("cycle_program__",version)
full <- "cycle_program__common_raw4"
newrna <- paste0("response__",version)
newz <- paste0("accessibility__",version)
groups <- c("both","ucell_only","bcs_only")
roster <- read.csv("../r3_cycle_overlap_and_controls_20261120/inputs/unit_roster.csv",check.names=FALSE,na.strings="")
meta <- read.csv("tables/unit_membership.csv",check.names=FALSE,na.strings="")
ref <- read.csv("../r3_cycle_overlap_and_controls_20261120/tables/r3_cycle_unit_pairs.csv",na.strings="",check.names=FALSE)
ref <- ref[ref$signature_id==sig,,drop=FALSE]
readgz <- function(p) {con<-gzfile(p,"rt",encoding="UTF-8");on.exit(close(con));read.csv(con,check.names=FALSE,na.strings="")}
writegz <- function(x,p) {con<-gzfile(p,"wt");on.exit(close(con));write.csv(x,con,row.names=FALSE,na="")}
tables <- cells <- qc_rows <- old <- allfits <- list()
file_of <- function(unit) file.path("support",paste0(unit,".rds"))
spec_of <- function(u,comp,model) list(unit_id=u$unit_id,dataset_id=u$dataset_id,donor_id=u$donor_id,
     signature_id=sig,version=version,method="joint",cohort="all",base_model=model,program="response",comparison=comp)
ax_for <- function(u,d){
  f<-file.path("../r3_irinotecan_crc_multiome_20261120/inputs/atac",sub(".*::","",u$donor_id))
  for (p in c("count_receipt","assignment_receipt","motif_receipt"))stopifnot(read_json(file.path(f,paste0(p,".json")))$status=="PASS")
  n<-readgz(file.path(f,"native_axis.csv.gz")); q<-readgz(file.path(f,"blind_QC.csv.gz")); a<-readgz(file.path(f,"chromVAR_nuclei.csv.gz"))
  stopifnot(identical(n$cell_id,d$cell_id),identical(n$cell_id,q$cell_id),identical(n$cell_id,a$cell_id),
     identical(n$barcode,d$native_id),identical(n$barcode,q$barcode),identical(n$barcode,a$barcode),
     all(d$n_counts==n$n_counts_RNA),all(q$usable_fragments==a$usable_fragments),all(a$motif_id=="MA0024.3"))
  d$qc_flag<-tolower(q$ATAC_qc)=="true"
  d$usable_fragments<-q$usable_fragments
  d$zscore<-a$chromVAR_Z
  ok<-d$qc_flag & is.finite(d$zscore) & is.finite(d[[newrna]])
  d[[newrna]][!ok]<-NA_real_
  d[[newz]]<-ifelse(ok,d$zscore,NA_real_)
  # The archived M2 design reads its second depth from this field.
  d[[rna]]<-log1p(d$usable_fragments)
  d
}
for (i in seq_len(nrow(roster))) {
 u<-roster[i,]
 h<-meta[meta$unit_id==u$unit_id,,drop=FALSE]
 stopifnot(nrow(h)==1)
 present<-!is.na(u$input_file)
 d<-a<-NULL
 if(present){
  d<-readgz(file.path("../r3_cycle_overlap_and_controls_20261120",u$input_file))
  mem<-readgz(file.path("inputs/membership",paste0(u$unit_id,".csv.gz")))
  stopifnot(identical(mem$cell_id,d$cell_id),all(mem$n_counts==d$n_counts),max(abs(mem$D-d$D))<1e-12)
  d$arm<-mem$arm; d$comparison<-mem$comparison; d$native_id<-mem$native_id
  d[[newrna]]<-d[[rna]]
  if(u$dataset_id=="GSE294559") a<-ax_for(u,d)
 }
 # Re-evaluate inherited M1 using its actual nuclear/cell evidence and archived coefficient weights.
 if (mode=="gate" && present) {
  refs<-ref[ref$unit_id==u$unit_id & is.finite(ref$reduced_effect),,drop=FALSE]
  if(nrow(refs)){
   archive<-readgz(file.path("../r3_cycle_overlap_and_controls_20261120",refs$support_source[1]))
   for(k in seq_len(nrow(refs))){
    f<-refs[k,]; ev<-archive[archive$signature_id==sig & archive$method==f$method,,drop=FALSE]
    scope<-if("original_164" %in% ev$scope) "original_164" else "paired"
    ev<-ev[ev$scope==scope,,drop=FALSE]
    orig<-spec_of(u,"original","M1");orig$method<-f$method;orig$program<-"cycle_program"
    gate<-preflight(d,orig)
    stopifnot(gate$summary$status=="eligible_support",identical(d$cell_id[gate$support],ev$cell_id),
      all(as.integer(d[[paste0(sig,"__",f$method,"__label")]][gate$support]=="pred_S")==ev$G),
      sum(ev$G==1)==f$reduced_support_S,sum(ev$G==0)==f$reduced_support_R)
    y<-d[[rna]][gate$support];X<-design(d[gate$support,],orig,gate$bases)$X
    b<-unname(lm.fit(X,y)$coefficients["G"])
    err<-max(abs(c(b,sum(ev$beta_weight*y))-f$reduced_effect))
    stopifnot(err<1e-11)
    old[[length(old)+1L]]<-data.frame(unit_id=u$unit_id,method=f$method,S=sum(ev$G==1),R=sum(ev$G==0),
      scope=scope,old=f$reduced_effect,refit=b,max_abs_error=err,IDs_identical=TRUE)
   }
  }
 }
 specs<-lapply(groups,function(g)spec_of(u,g,"M1"))
 if(u$dataset_id=="GSE294559")specs<-c(specs,list(spec_of(u,"both","M2")))
 store<-if(mode=="gate")list() else readRDS(file_of(u$unit_id))
 for(s in specs){
   model<-s$base_model; comp<-s$comparison; id<-paste(comp,model,sep="/")
   df<-if(model=="M2")a else d
   if(present){
    arm<-ifelse(!is.na(df$comparison) & df$comparison==comp,df$arm,NA_character_)
    df[[paste0(sig,"__joint__label")]]<-ifelse(is.na(arm),"outside",paste0("pred_",arm))
    df[[paste0(sig,"__joint__score")]]<-df[[paste0(sig,"__ucell_signed__score")]]
   }
   if(mode=="gate"){
    g<-preflight(df,s,if(!present)as.character(u$input_hold_reason) else "")
    z<-g$summary
    if(present){
      # Original group qualification was tested on each full culture, before the three contrasts.
      if(isTRUE(tolower(h$both_groupable)=="true")) z$reason<-gsub("original_grouping_HOLD","comparison_raw_tail_lt100",z$reason,fixed=TRUE)
      else {z$status<-"HOLD"; z$reason<-paste(unique(c("original_method_grouping_ineligible",strsplit(z$reason,";",fixed=TRUE)[[1]])),collapse=";")}
      if(model=="M2"){
        sz<-s;sz$program<-"accessibility"; gz<-preflight(df,sz)
        stopifnot(identical(g$support,gz$support),identical(g$complete,gz$complete))
        if(gz$summary$status!="eligible_support" && gz$summary$reason!=g$summary$reason){
          z$status<-"HOLD";z$reason<-joinreason(z$reason,gz$summary$reason)
        }
        for(ar in c("S","R")){
         take<-!is.na(arm)&arm==ar
         qc_rows[[length(qc_rows)+1L]]<-data.frame(unit_id=u$unit_id,donor_id=u$donor_id,arm=ar,n_native=nrow(df),
            raw=sum(take),fragment_matched=sum(take & df$usable_fragments>0),ATAC_qc=sum(take & df$qc_flag),
            finite_Z_after_QC=sum(take & df$qc_flag & is.finite(df$zscore)),complete=z[[paste0("n_complete_",ar)]],
            joint_range=z[[paste0("n_support_",ar)]],fit=if(z$status=="eligible_support")z[[paste0("n_support_",ar)]] else 0)
        }
      }
    }
    if(length(g$support)){
     ix<-g$support
     cells[[length(cells)+1L]]<-data.frame(unit_id=u$unit_id,comparison=comp,model=model,cell_id=df$cell_id[ix],
                   arm=arm[ix],used_in_fit=z$status=="eligible_support")
    }
    z$n_registered<-u$n_registered;z$both_groupable<-tolower(h$both_groupable)=="true";z$input_present<-present
    tables[[length(tables)+1L]]<-as.data.frame(z)
    store[[id]]<-list(summary=z,support=g$support,bases=g$bases,cell_ids=if(present) df$cell_id[g$support] else character())
   } else {
    g<-store[[id]];z<-g$summary;b164<-b312<-bz<-NA_real_; sf<-"primary_HOLD"
    if(z$status=="eligible_support"){
      ix<-g$support;dd<-df[ix,,drop=FALSE];stopifnot(identical(dd$cell_id,g$cell_ids))
      X<-design(dd,s,g$bases)$X;G<-X[,"G"];stopifnot(qr(X)$rank==ncol(X),sum(G==1)==z$n_support_S,sum(G==0)==z$n_support_R)
      b164<-unname(lm.fit(X,dd[[newrna]])$coefficients["G"])
      if(model=="M1"){
       y2<-dd[[full]]
       if(all(is.finite(y2))&&min(tapply(y2,G,var))>1e-12){b312<-unname(lm.fit(X,y2)$coefficients["G"]);sf<-"same_IDs_and_X"}
       else sf<-"312_incomplete_or_degenerate_on_fixed_164_IDs"
      } else {bz<-unname(lm.fit(X,dd[[newz]])$coefficients["G"]);sf<-"joint_RNA_ATAC_same_IDs_and_X"}
      stopifnot(is.finite(b164),if(model=="M2")is.finite(bz) else TRUE)
    }
    z$effect164<-b164;z$effect312<-b312;z$effect_ATAC_Z<-bz;z$sensitivity_status<-sf
    z$fit_S<-if(is.finite(b164))z$n_support_S else 0L;z$fit_R<-if(is.finite(b164))z$n_support_R else 0L
    allfits[[length(allfits)+1L]]<-as.data.frame(z)
   }
 }
 if(mode=="gate") saveRDS(store,file_of(u$unit_id),version=2)
}
if(mode=="gate"){
 summary<-do.call(rbind,tables)
 write.csv(summary,"tables/support_gates.csv",row.names=FALSE,na="")
 writegz(do.call(rbind,cells),"support/depth_supported_cells.csv.gz")
 write.csv(do.call(rbind,qc_rows),"tables/ATAC_retention.csv",row.names=FALSE,na="")
 write.csv(do.call(rbind,old),"checks/original_coefficient_replay.csv",row.names=FALSE,na="")
 cat("SUPPORT_BEFORE_EFFECT",nrow(summary),"gate rows;",length(old),"old coefficients replayed\n")
} else {
 effects<-do.call(rbind,allfits)
 write.csv(effects[effects$base_model=="M1",],"tables/unit_effects.csv",row.names=FALSE,na="")
 write.csv(effects[effects$base_model=="M2",],"tables/ATAC_effects.csv",row.names=FALSE,na="")
 cat("ESTIMATES",nrow(effects),sum(is.finite(effects$effect164)),"\n")
}
