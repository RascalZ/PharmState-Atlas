suppressPackageStartupMessages(library(jsonlite))
protocol<-read_json('protocol.json',simplifyVector=FALSE)
freeze<-read_json('checks/binary_freeze_receipt.json',simplifyVector=TRUE)
sep_receipt<-read_json('checks/separation_receipt.json',simplifyVector=TRUE)
stopifnot(identical(freeze$protocol_sha256,sep_receipt$protocol_sha256))
recon<-read.csv('checks/event_reconstruction_64.csv',stringsAsFactors=FALSE,check.names=FALSE,na.strings='')
sep<-read.csv('checks/separation_64.csv',stringsAsFactors=FALSE,check.names=FALSE,na.strings='')
prior<-read.csv('inputs/previous_events.csv',stringsAsFactors=FALSE,check.names=FALSE,na.strings='')
stopifnot(nrow(recon)==64,nrow(sep)==64,nrow(prior)==64,!anyDuplicated(recon$case_id),!anyDuplicated(sep$case_id))
colnames_expected<-c('(Intercept)','G','D1','D2','D3','C1','C2','C3')
start<-as.POSIXct(substr(protocol$frozen_utc,1,19),format='%Y-%m-%dT%H:%M:%S',tz='UTC')
out<-list();betas<-list()
for(i in seq_len(nrow(recon))){
 c<-recon[i,,drop=FALSE];s<-sep[match(c$case_id,sep$case_id),,drop=FALSE]
 p<-prior[prior$unit_id==c$unit_id & prior$method==c$method & prior$variant==c$variant,,drop=FALSE];stopifnot(nrow(p)==1)
 z<-list(case_id=c$case_id,dataset_id=c$dataset_id,unit_id=c$unit_id,donor_id=c$donor_id,method=c$method,variant=c$variant,n_S=c$n_S,n_R=c$n_R,n_event_S=c$n_event_S,n_event_R=c$n_event_R,prior_status=c$prior_status,reconstruction_status=c$reconstruction_status,separation=s$separation,fit_status='',hold_reason='',warnings='',iteration=NA_integer_,converged=NA,boundary=NA,rank=NA_integer_,fitted_min=NA_real_,fitted_max=NA_real_,counterfactual_min=NA_real_,counterfactual_max=NA_real_,weighted_condition=NA_real_,normalized_score_max=NA_real_,standardized_p_S=NA_real_,standardized_p_R=NA_real_,standardized_difference=NA_real_)
 if(c$reconstruction_status!='READY'){
  z$fit_status<-c$reconstruction_status;z$hold_reason<-c$reason
 }else if(s$separation!='NO_SEPARATION_WITHIN_TOLERANCE'){
  z$fit_status<-'HOLD_SEPARATION_DIAGNOSTIC';z$hold_reason<-s$separation
 }else if(as.numeric(difftime(Sys.time(),start,units='hours'))>protocol$resources$wall_budget_hours){
  z$fit_status<-'HOLD_WALL_BUDGET';z$hold_reason<-'frozen four-hour wall budget reached'
 }else{
  caught<-character()
  attempt<-tryCatch((function(){
    d<-read.csv(c$case_file,stringsAsFactors=FALSE,check.names=FALSE)
    stopifnot(nrow(d)==c$n_S+c$n_R,all(colnames_expected%in%colnames(d)),all(d$y%in%c(0,1)),all(d$G%in%c(0,1)))
    X<-as.matrix(d[,colnames_expected,drop=FALSE]);storage.mode(X)<-'double';y<-d$y
    stopifnot(all(is.finite(X)),qr(X,tol=1e-7)$rank==8,sum(X[,'G']==1)==c$n_S,sum(X[,'G']==0)==c$n_R,sum(y[X[,'G']==1])==c$n_event_S,sum(y[X[,'G']==0])==c$n_event_R)
    fit<-withCallingHandlers(glm.fit(x=X,y=y,family=binomial(link='logit'),control=glm.control(epsilon=1e-8,maxit=50,trace=FALSE),singular.ok=FALSE),warning=function(w){caught<<-c(caught,conditionMessage(w));invokeRestart('muffleWarning')})
    z$iteration<-fit$iter;z$converged<-fit$converged;z$boundary<-fit$boundary;z$rank<-fit$rank;z$warnings<-paste(caught,collapse=' | ')
    b<-fit$coefficients;pfit<-fit$fitted.values
    stopifnot(length(b)==8,all(is.finite(b)),all(is.finite(pfit)))
    z$fitted_min<-min(pfit);z$fitted_max<-max(pfit)
    Xs<-X;Xr<-X;Xs[,'G']<-1;Xr[,'G']<-0;ps<-as.vector(plogis(Xs%*%b));pr<-as.vector(plogis(Xr%*%b))
    stopifnot(all(is.finite(ps)),all(is.finite(pr)))
    z$counterfactual_min<-min(ps,pr);z$counterfactual_max<-max(ps,pr)
    w<-sqrt(pfit*(1-pfit));wx<-X*w;norms<-sqrt(colSums(wx^2));stopifnot(all(is.finite(norms)),all(norms>0))
    z$weighted_condition<-kappa(sweep(wx,2,norms,'/'),exact=TRUE)
    z$normalized_score_max<-max(abs(crossprod(X,y-pfit))/pmax(1,colSums(abs(X))))
    bad<-character()
    if(length(caught))bad<-c(bad,'glm_warning')
    if(!isTRUE(fit$converged))bad<-c(bad,'nonconvergence')
    if(isTRUE(fit$boundary))bad<-c(bad,'boundary_flag')
    if(fit$rank<8)bad<-c(bad,'rank_below_8')
    if(min(pfit)<=1e-8 || max(pfit)>=1-1e-8)bad<-c(bad,'fitted_probability_near_boundary')
    if(any(ps==0|ps==1|pr==0|pr==1))bad<-c(bad,'counterfactual_probability_exact_boundary')
    if(!is.finite(z$weighted_condition)||z$weighted_condition>1e8)bad<-c(bad,'weighted_design_condition')
    if(!is.finite(z$normalized_score_max)||z$normalized_score_max>1e-6)bad<-c(bad,'normalized_score')
    if(length(bad)){z$fit_status<-'HOLD_MODEL_DIAGNOSTIC';z$hold_reason<-paste(bad,collapse=';')}
    else{z$fit_status<-'ESTIMABLE';z$standardized_p_S<-mean(ps);z$standardized_p_R<-mean(pr);z$standardized_difference<-mean(ps-pr)}
    betas[[length(betas)+1]]<<-data.frame(case_id=c$case_id,t(b),check.names=FALSE)
    z
   })(),error=function(e){z$fit_status<-'HOLD_FIT_EXCEPTION';z$hold_reason<-conditionMessage(e);z$warnings<-paste(caught,collapse=' | ');z})
  z<-attempt
 }
 out[[length(out)+1]]<-as.data.frame(z,stringsAsFactors=FALSE,check.names=FALSE)
 write.csv(do.call(rbind,out),'checks/glm_checkpoint.csv',row.names=FALSE,na='')
 cat(c$case_id,z$fit_status,'\n');flush.console()
}
res<-do.call(rbind,out);stopifnot(nrow(res)==64,!anyDuplicated(res$case_id))
write.csv(res,'checks/glm_fit_64.csv',row.names=FALSE,na='')
if(length(betas))write.csv(do.call(rbind,betas),'checks/glm_coefficients.csv',row.names=FALSE,na='')
write_json(list(status='ALL_PLANNED_CASES_ACCOUNTED',counts=as.list(table(res$fit_status)),protocol_sha256=freeze$protocol_sha256), 'checks/glm_receipt.json',pretty=TRUE,auto_unbox=TRUE)
cat('GLM_ALL_PLANNED_ACCOUNTED',nrow(res),'estimable',sum(res$fit_status=='ESTIMABLE'),'\n')
