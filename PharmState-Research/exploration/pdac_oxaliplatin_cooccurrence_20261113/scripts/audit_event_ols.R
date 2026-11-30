suppressPackageStartupMessages(library(jsonlite))
suppressPackageStartupMessages(library(splines))
units<-read.csv('inputs/units_ascii.csv',stringsAsFactors=FALSE,check.names=FALSE)
stopifnot(nrow(units)==16,!anyDuplicated(units$unit_id))
genes<-readLines('assets/selected_gene_union.txt',encoding='UTF-8')
sets<-read_json('assets/derived_diagnostic_gene_sets.json',simplifyVector=FALSE)
old_env<-new.env(parent=globalenv());new_env<-new.env(parent=globalenv())
sys.source('../cross_cancer_state_refinement_20261110/support_lib.R',envir=old_env)
sys.source('../cross_cancer_independent_validation_20261110/support_lib.R',envir=new_env)
programs<-c('EMT_program','hypoxia_program','apoptosis_program')
variants<-c('fixed_full','remove_all11','exclusive3','exclusive3_remove_all11')
rows<-list()
for(i in seq_len(nrow(units))){
 u<-units[i,,drop=FALSE];uid<-u$unit_id
 base<-if(u$dataset_id=='Krieger2021_PDAC')'../cross_cancer_state_refinement_20261110' else '../cross_cancer_independent_validation_20261110'
 env<-if(u$dataset_id=='Krieger2021_PDAC')old_env else new_env
 df<-read.csv(gzfile(paste0(base,'/inputs/',uid,'/cells.csv.gz')),stringsAsFactors=FALSE,check.names=FALSE,na.strings='')
 stopifnot(nrow(df)==u$n_cells)
 support<-readRDS(paste0(base,'/support/',uid,'.rds'))
 evt<-read.csv(paste0('results/per_unit_validated/',uid,'_events.csv'),stringsAsFactors=FALSE,check.names=FALSE,na.strings='')
 ttable<-read.csv(paste0('results/per_unit_validated/',uid,'_thresholds.csv'),stringsAsFactors=FALSE,check.names=FALSE,na.strings='')
 con<-file(paste0('inputs/',uid,'/normalized_selected.bin'),'rb');v<-readBin(con,'double',n=length(genes)*nrow(df),size=8,endian='little');close(con)
 stopifnot(length(v)==length(genes)*nrow(df));Y<-matrix(v,nrow=length(genes));rm(v)
 for(method in c('ucell_signed','bcs')){
  a<-support[[which(vapply(support,function(z){s<-z$summary;identical(s$signature_id,'sig-21426')&&identical(s$method,method)&&identical(s$cohort,'all')&&identical(s$version,'common_raw4')&&identical(s$program,'EMT_program')&&identical(s$base_model,'M2')},logical(1)))[1]]]
  mrows<-evt[evt$method==method,,drop=FALSE]
  if(all(mrows$status=='HOLD'))next
  stopifnot(a$summary$status=='eligible_support')
  ix<-sort(a$support);d<-df[ix,,drop=FALSE];lab<-d[[paste0('sig-21426__',method,'__label')]];G<-as.integer(lab=='pred_S');X<-env$design(d,a$summary,a$bases)$X
  for(variant in variants){
   ev<-mrows[mrows$variant==variant,,drop=FALSE]
   if(all(ev$status=='HOLD'))next
   mat<-sapply(programs,function(p){gg<-unlist(sets[[p]][[variant]],use.names=FALSE);colMeans(Y[match(gg,genes),ix,drop=FALSE])})
   qlo<-apply(mat,2,quantile,.25,type=7,names=FALSE);qhi<-apply(mat,2,quantile,.75,type=7,names=FALSE)
   for(j in seq_along(programs)){
    saved<-ttable[ttable$method==method&ttable$variant==variant&ttable$program==programs[j],,drop=FALSE]
    stopifnot(nrow(saved)==1,abs(saved$q25-qlo[j])<1e-10,abs(saved$q75-qhi[j])<1e-10)
   }
   low<-sapply(seq_len(3),function(j)mat[,j]<qlo[j]);high<-sapply(seq_len(3),function(j)mat[,j]>qhi[j])
   for(event in c('joint_low','joint_high')){
    z<-as.numeric(rowSums(if(event=='joint_low')low else high)==3L)
    rr<-ev[ev$event==event,,drop=FALSE];stopifnot(nrow(rr)==1)
    stopifnot(rr$n_event_S==sum(z[G==1]),rr$n_event_R==sum(z[G==0]),abs(rr$raw_S_minus_R-(mean(z[G==1])-mean(z[G==0])))<1e-12)
    delta<-NA_real_;outside_delta<-NA_real_
    if(rr$status=='eligible'){
     fit<-lm.fit(X,z);stopifnot(fit$rank==ncol(X));delta<-abs(unname(fit$coefficients[2])-rr$conditional_M2)
     outside<-mean(fit$fitted.values<0|fit$fitted.values>1);outside_delta<-abs(outside-rr$model_prediction_outside_0_1_fraction)
     stopifnot(delta<1e-10,outside_delta<1e-12)
    }else stopifnot(rr$status=='HOLD_conditional'&&(var(z[G==1])<=1e-12||var(z[G==0])<=1e-12),is.na(rr$conditional_M2))
    rows[[length(rows)+1L]]<-data.frame(dataset_id=u$dataset_id,unit_id=uid,method=method,variant=variant,event=event,status=rr$status,n_S=sum(G==1),n_R=sum(G==0),n_event_S=sum(z[G==1]),n_event_R=sum(z[G==0]),direct_OLS_abs_delta=delta,prediction_outside_abs_delta=outside_delta,stringsAsFactors=FALSE)
   }
  }
 }
 cat('AUDITED',uid,'\n');flush.console();rm(Y,df);gc(verbose=FALSE)
}
checks<-do.call(rbind,rows)
write.csv(checks,'checks/event_direct_lm_audit.csv',row.names=FALSE,na='')
max_error<-if(any(is.finite(checks$direct_OLS_abs_delta)))max(checks$direct_OLS_abs_delta,na.rm=TRUE) else NA_real_
write_json(list(status='PASS_NUMERIC_ONLY',rows=nrow(checks),eligible_OLS=sum(checks$status=='eligible'),conditional_HOLD=sum(checks$status=='HOLD_conditional'),max_direct_OLS_abs_delta=max_error,no_cell_P_q_CI=TRUE), 'checks/event_direct_lm_audit.json',pretty=TRUE,auto_unbox=TRUE)
cat('EVENT_OLS_AUDIT_PASS',nrow(checks),'max_error',max_error,'\n')
