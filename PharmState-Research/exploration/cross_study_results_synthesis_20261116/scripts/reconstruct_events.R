suppressPackageStartupMessages(library(jsonlite))
suppressPackageStartupMessages(library(splines))
protocol<-read_json('protocol.json',simplifyVector=FALSE)
freeze<-read_json('checks/binary_freeze_receipt.json',simplifyVector=TRUE)
hashcheck<-read_json('checks/binary_input_hashes.json',simplifyVector=TRUE)
stopifnot(identical(hashcheck$status,'PASS_FROZEN_SOURCE_HASHES'),identical(hashcheck$protocol_sha256,freeze$protocol_sha256))
units<-read.csv('inputs/units_ascii.csv',stringsAsFactors=FALSE,check.names=FALSE)
prior<-read.csv('inputs/previous_events.csv',stringsAsFactors=FALSE,check.names=FALSE,na.strings='')
thr<-read.csv('inputs/previous_thresholds.csv',stringsAsFactors=FALSE,check.names=FALSE,na.strings='')
stopifnot(nrow(units)==16,nrow(prior)==64,nrow(thr)==192,!anyDuplicated(units$unit_id))
sets<-read_json('inputs/derived_diagnostic_gene_sets.json',simplifyVector=FALSE)
genes<-readLines('inputs/selected_gene_union.txt',encoding='UTF-8')
programs<-c('EMT_program','hypoxia_program','apoptosis_program')
refenv<-new.env(parent=globalenv());indenv<-new.env(parent=globalenv())
sys.source('scripts/ref_support_lib.R',envir=refenv);sys.source('scripts/ind_support_lib.R',envir=indenv)
dir.create('inputs/cases',recursive=TRUE,showWarnings=FALSE)
results<-list();threshold_audit<-list()
add<-function(L,x){L[[length(L)+1]]<-as.data.frame(x,stringsAsFactors=FALSE,check.names=FALSE);L}
prior_case<-function(uid,method,variant){x<-prior[prior$unit_id==uid & prior$method==method & prior$variant==variant,,drop=FALSE];stopifnot(nrow(x)==1);x}
findcase<-function(cases,method,program){
 ix<-which(vapply(cases,function(x){s<-x$summary;identical(s$signature_id,'sig-21426')&&identical(s$method,method)&&identical(s$cohort,'all')&&identical(s$version,'common_raw4')&&identical(s$base_model,'M2')&&identical(s$program,program)},logical(1)))
 stopifnot(length(ix)==1);cases[[ix]]
}
start<-as.POSIXct(substr(protocol$frozen_utc,1,19),format='%Y-%m-%dT%H:%M:%S',tz='UTC')
for(i in seq_len(nrow(units))){
 if(as.numeric(difftime(Sys.time(),start,units='hours'))>protocol$resources$wall_budget_hours)stop('frozen wall budget reached')
 u<-units[i,,drop=FALSE];uid<-u$unit_id;source<-if(u$dataset_id=='Krieger2021_PDAC')'../cross_cancer_state_refinement_20261110' else '../cross_cancer_independent_validation_20261110'
 env<-if(u$dataset_id=='Krieger2021_PDAC')refenv else indenv
 old<-paste0('../pdac_oxaliplatin_cooccurrence_20261113/inputs/',uid,'/')
 df<-read.csv(gzfile(paste0(source,'/inputs/',uid,'/cells.csv.gz')),stringsAsFactors=FALSE,check.names=FALSE,na.strings='')
 axis<-readLines(paste0(old,'cell_ids.txt'),encoding='UTF-8')
 stopifnot(nrow(df)==u$n_cells,identical(as.character(df$cell_id),axis),all(df$unit_id==uid),all(df$donor_id==u$donor_id))
 cases<-readRDS(paste0(source,'/support/',uid,'.rds'))
 con<-file(paste0(old,'normalized_selected.bin'),'rb');a<-readBin(con,'double',n=length(genes)*nrow(df),size=8,endian='little');close(con)
 stopifnot(length(a)==length(genes)*nrow(df),all(is.finite(a)));Y<-matrix(a,nrow=length(genes));rm(a)
 for(method in c('ucell_signed','bcs')){
  cs<-lapply(programs,function(p)findcase(cases,method,p));names(cs)<-programs
  for(variant in c('fixed_full','exclusive3_remove_all11')){
   p<-prior_case(uid,method,variant);key<-paste(uid,method,variant,sep='__')
   entry<-list(dataset_id=u$dataset_id,unit_id=uid,donor_id=u$donor_id,method=method,variant=variant,case_id=key,prior_status=p$status,prior_reason=if(is.na(p$reason))'' else p$reason,n_S=p$n_S,n_R=p$n_R,n_event_S=p$n_event_S,n_event_R=p$n_event_R,reconstruction_status='',threshold_mode='',threshold_max_abs_delta=NA_real_,design_rank=NA_integer_,n_design_columns=NA_integer_,reason='',case_file='')
   if(p$status=='HOLD'){
    entry$reconstruction_status<-'HOLD_PRIOR_SUPPORT';entry$reason<-entry$prior_reason;results<-add(results,entry);next
   }
   result<-tryCatch((function(){
    stopifnot(all(vapply(cs,function(z)z$summary$status=='eligible_support',logical(1))))
    stopifnot(all(vapply(cs[-1],function(z)identical(sort(z$support),sort(cs[[1]]$support)),logical(1))))
    ix<-sort(cs[[1]]$support);d<-df[ix,,drop=FALSE];labels<-d[[paste0('sig-21426__',method,'__label')]]
    stopifnot(all(labels%in%c('pred_S','pred_R')));G<-as.integer(labels=='pred_S');stopifnot(sum(G==1)==p$n_S,sum(G==0)==p$n_R,min(sum(G==1),sum(G==0))>=100)
    scores<-sapply(programs,function(name){gg<-unlist(sets[[name]][[variant]],use.names=FALSE);ids<-match(gg,genes);stopifnot(length(ids)>0,!anyNA(ids));rowMeans(t(Y[ids,ix,drop=FALSE]))})
    scores<-as.matrix(scores);stopifnot(all(is.finite(scores)));colnames(scores)<-programs
    trows<-thr[thr$unit_id==uid & thr$method==method & thr$variant==variant,,drop=FALSE]
    trows<-trows[match(programs,trows$program),,drop=FALSE];stopifnot(nrow(trows)==3,all(trows$status=='eligible'),all(is.finite(trows$q25)))
    saved<-trows$q25
    verify<-function(q){
      low<-sapply(seq_len(3),function(j)scores[,j]<q[j]);eq<-vapply(seq_len(3),function(j)sum(scores[,j]==q[j]),integer(1));ls<-colSums(low[G==1,,drop=FALSE]);lr<-colSums(low[G==0,,drop=FALSE]);joint<-as.integer(rowSums(low)==3)
      list(ok=identical(as.integer(eq),as.integer(trows$n_equal_q25))&&identical(as.integer(ls),as.integer(trows$n_low_S))&&identical(as.integer(lr),as.integer(trows$n_low_R))&&sum(joint[G==1])==p$n_event_S&&sum(joint[G==0])==p$n_event_R,q=q,joint=joint,eq=eq,ls=ls,lr=lr)
    }
    v<-verify(saved);mode<-'saved_q25_exact';maxdelta<-0
    if(!v$ok){restored<-apply(scores,2,quantile,probs=.25,type=7,names=FALSE);maxdelta<-max(abs(restored-saved));stopifnot(is.finite(maxdelta),maxdelta<=1e-12);v<-verify(restored);stopifnot(v$ok);mode<-'original_q25_precision_recovered'}
    for(j in seq_along(programs)) threshold_audit<<-add(threshold_audit,list(dataset_id=u$dataset_id,unit_id=uid,donor_id=u$donor_id,method=method,variant=variant,program=programs[j],q25_saved=saved[j],q25_used=v$q[j],abs_delta=abs(saved[j]-v$q[j]),prior_ties=trows$n_equal_q25[j],rebuilt_ties=v$eq[j],prior_low_S=trows$n_low_S[j],rebuilt_low_S=v$ls[j],prior_low_R=trows$n_low_R[j],rebuilt_low_R=v$lr[j],mode=mode))
    entry$threshold_mode<-mode;entry$threshold_max_abs_delta<-maxdelta
    if(p$status=='HOLD_conditional'){
      stopifnot(sum(v$joint[G==1])%in%c(0,sum(G==1)) || sum(v$joint[G==0])%in%c(0,sum(G==0)))
      entry$reconstruction_status<-'HOLD_PRIOR_ZERO_EVENT';entry$reason<-entry$prior_reason;return(entry)
    }
    stopifnot(p$status=='eligible',sum(v$joint[G==1])>0,sum(v$joint[G==1])<sum(G==1),sum(v$joint[G==0])>0,sum(v$joint[G==0])<sum(G==0))
    X<-env$design(d,cs[[1]]$summary,cs[[1]]$bases)$X
    stopifnot(identical(colnames(X),c('(Intercept)','G','D1','D2','D3','C1','C2','C3')),all(is.finite(X)),nrow(X)==length(v$joint))
    entry$design_rank<-qr(X,tol=1e-7)$rank;entry$n_design_columns<-ncol(X)
    if(entry$design_rank<ncol(X)){entry$reconstruction_status<-'HOLD_DESIGN_RANK';entry$reason<-'design_rank_deficient';return(entry)}
    casefile<-paste0('inputs/cases/',key,'.csv')
    write.csv(data.frame(cell_id=d$cell_id,y=v$joint,X,check.names=FALSE),casefile,row.names=FALSE,na='')
    entry$reconstruction_status<-'READY';entry$case_file<-casefile;entry
   })(),error=function(err){entry$reconstruction_status<-'HOLD_RECONSTRUCTION';entry$reason<-conditionMessage(err);entry})
   results<-add(results,result)
  }
 }
 cat('RECONSTRUCTED',uid,'\n');flush.console();rm(Y,df);gc(verbose=FALSE)
}
out<-do.call(rbind,results);ta<-if(length(threshold_audit))do.call(rbind,threshold_audit)else data.frame()
stopifnot(nrow(out)==64,!anyDuplicated(out$case_id))
write.csv(out,'checks/event_reconstruction_64.csv',row.names=FALSE,na='')
write.csv(ta,'checks/threshold_precision_audit.csv',row.names=FALSE,na='')
write_json(list(status='RECONSTRUCTION_COMPLETE_WITH_EXPLICIT_HOLDS',n_plan=nrow(out),status_counts=as.list(table(out$reconstruction_status)),n_threshold_rows=nrow(ta),n_restored_cases=sum(out$threshold_mode=='original_q25_precision_recovered',na.rm=TRUE),protocol_sha256=freeze$protocol_sha256,no_new_group_selection=TRUE), 'checks/event_reconstruction_receipt.json',pretty=TRUE,auto_unbox=TRUE)
cat('RECONSTRUCTION_COMPLETE',nrow(out),'ready',sum(out$reconstruction_status=='READY'),'\n')
