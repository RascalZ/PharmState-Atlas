source("../cross_cancer_independent_validation_20261110/support_lib.R")
stopifnot(length(commandArgs(TRUE))==1)
batch<-commandArgs(TRUE)[1]
stopifnot(batch %in% c("real","controls"))
folder<-file.path("inputs","matched_reference")
m<-read.csv(file.path(folder,"reference_unit_axes.csv"),stringsAsFactors=FALSE)
gname<-"sig-21426"
v<-"common_raw4"
out<-list()
pr<-programs[-1]
for(i in seq_len(nrow(m))) {
  u<-m[i,]
  d0<-read.csv(gzfile(u$input_file),stringsAsFactors=FALSE,check.names=FALSE,na.strings="")
  d<-d0[,c("D",paste0(programs,"__",v)),drop=FALSE]
  stopifnot(nrow(d)==u$n_cells,!anyDuplicated(d0$cell_id))
  dest<-file.path(folder,u$unit_id)
  grp<-read.csv(file.path(dest,paste0(batch,"_groups.csv")),stringsAsFactors=FALSE,na.strings="")
  cnum<-nrow(grp)
  sc<-matrix(readBin(file.path(dest,paste0(batch,"_scores.bin")),"double",n=nrow(d)*cnum,size=8,endian="little"),nrow=nrow(d))
  la<-matrix(readBin(file.path(dest,paste0(batch,"_labels.bin")),"integer",n=nrow(d)*cnum,size=1,signed=TRUE),nrow=nrow(d))
  stopifnot(ncol(sc)==cnum,ncol(la)==cnum,all(la %in% -1:4))
  status_map<-c("pred_R","not_scored","pred_S","boundary_tie","middle","unclassifiable")
  ul<-list()
  for(k in seq_len(cnum)) {
    a<-grp[k,]
    scs<-paste0(gname,"__",a$method,"__score")
    labs<-paste0(gname,"__",a$method,"__label")
    d[[scs]]<-sc[,k]
    d[[labs]]<-status_map[la[,k]+2L]
    stopifnot(sum(d[[labs]]=="pred_S")==a$n_S,sum(d[[labs]]=="pred_R")==a$n_R,sum(is.finite(sc[,k]))==a$n_finite)
    spec<-list(plan_id=paste(u$unit_id,a$control_id,a$method,sep="__"),unit_id=u$unit_id,
      dataset_id=u$dataset_id,donor_id=u$donor_id,stratum="reference_original_pool",
      cohort="all",version=v,signature_id=gname,method=a$method,base_model="M2")
    ss<-lapply(pr,function(p) preflight(d,c(spec,list(program=p))))
    idx<-ss[[1]]$support
    ok<-all(vapply(ss,function(t)t$summary$status=="eligible_support",logical(1)))
    eq<-all(vapply(ss,function(t)identical(t$support,idx),logical(1)))
    reason<-paste(vapply(ss,function(t)t$summary$reason,character(1)),collapse="|")
    z<-list(control_id=a$control_id,unit_id=u$unit_id,dataset_id=u$dataset_id,donor_id=u$donor_id,
            method=a$method,signature_id=gname,signature_source="CTRP",program_version="fixed_full",
            n_input=u$n_cells,score_n_finite=a$n_finite,score_n_distinct=a$n_distinct,
            original_n_S=a$n_S,original_n_R=a$n_R,n_boundary=a$n_boundary,
            n_support_S=ss[[1]]$summary$n_support_S,n_support_R=ss[[1]]$summary$n_support_R,
            grouping_status=a$status,comparison_status="HOLD",reason=reason,all_support_equal=eq,
            n_event_S=NA_integer_,n_event_R=NA_integer_,fraction_S=NA_real_,fraction_R=NA_real_,
            gap_pp=NA_real_,q25_EMT=NA_real_,q25_hypoxia=NA_real_,q25_apoptosis=NA_real_,
            q25_ties_EMT=NA_integer_,q25_ties_hypoxia=NA_integer_,q25_ties_apoptosis=NA_integer_)
    if(ok && eq) {
      w<-d[idx,,drop=FALSE]
      Y<-w[,paste0(pr,"__",v),drop=FALSE]
      q<-vapply(Y,function(x)quantile(x,.25,type=7,names=FALSE),numeric(1))
      event<-rowSums(sweep(Y,2,q,"<"))==3
      ties<-colSums(sweep(Y,2,q,"=="))
      S<-w[[labs]]=="pred_S"; R<-w[[labs]]=="pred_R"
      stopifnot(all(S|R),min(sum(S),sum(R))>=100,sum(S)==z$n_support_S,sum(R)==z$n_support_R)
      z$comparison_status<-"ESTIMABLE_ACTUAL"
      z$reason<-""
      z$n_event_S<-sum(event&S);z$n_event_R<-sum(event&R)
      z$fraction_S<-mean(event[S]);z$fraction_R<-mean(event[R])
      z$gap_pp<-100*(z$fraction_S-z$fraction_R)
      z$q25_EMT<-q[1];z$q25_hypoxia<-q[2];z$q25_apoptosis<-q[3]
      z$q25_ties_EMT<-ties[1];z$q25_ties_hypoxia<-ties[2];z$q25_ties_apoptosis<-ties[3]
    } else if(ok && !eq) {
      z$reason<-"different_support_across_programs"
    }
    ul[[length(ul)+1]]<-as.data.frame(z,stringsAsFactors=FALSE)
  }
  vv<-do.call(rbind,ul)
  write.csv(vv,file.path(dest,paste0(batch,"_events.csv")),row.names=FALSE,na="")
  out[[length(out)+1]]<-vv
  cat("REFERENCE_OUTCOMES",u$unit_id,batch,nrow(vv),sum(is.finite(vv$gap_pp)),"\n")
  flush.console()
}
write.csv(do.call(rbind,out),paste0("tables/matched_reference_",batch,"_donors.csv"),row.names=FALSE,na="")
