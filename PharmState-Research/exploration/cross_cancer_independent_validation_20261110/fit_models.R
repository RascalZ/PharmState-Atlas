source('support_lib.R')
mode<-commandArgs(trailingOnly=TRUE)[1]
units<-read.csv('metadata/units.csv',stringsAsFactors=FALSE,check.names=FALSE,na.strings='')
fit_case<-function(df,a){
 z<-a$summary;results<-list();mods<-if(z$base_model=='M0')'M0_full' else if(z$base_model=='M1')c('M0_on_M1','M1')else if(z$version=='common_raw4')c('M0_on_M2','M1_on_M2','M2')else c('M0_on_M2','M2')
 for(mod in mods){
  out<-z;out$model<-mod;out$effect<-out$M0_direct<-out$residual_sd<-out$residual_sd_S<-out$residual_sd_R<-out$max_hat<-out$max_abs_studentized<-NA_real_
  if(z$status=='eligible_support'){
   d<-df[a$support,,drop=FALSE];yy<-d[[paste0(z$program,'__',z$version)]];s<-z;s$base_model<-if(startsWith(mod,'M0'))'M0' else if(startsWith(mod,'M1'))'M1'else'M2';des<-design(d,s,a$bases);X<-des$X;G<-X[,'G']
   # Explicit data frame and fixed basis; no lm(subset=...) evaluation ambiguity.
   dat<-data.frame(Y=yy,X[,-1,drop=FALSE],check.names=FALSE);fit<-lm(Y~.,data=dat,x=TRUE,y=TRUE,na.action=na.fail)
   if(fit$rank<ncol(X)||!is.finite(coef(fit)['G'])){out$status<-'HOLD';out$reason<-'fit_rank_or_coefficient_failure'}else{
    out$effect<-unname(coef(fit)['G']);out$M0_direct<-mean(yy[G==1])-mean(yy[G==0]);res<-residuals(fit);out$residual_sd<-sd(res);out$residual_sd_S<-sd(res[G==1]);out$residual_sd_R<-sd(res[G==0]);h<-hatvalues(fit);out$max_hat<-max(h);sig<-sqrt(sum(res^2)/df.residual(fit));out$max_abs_studentized<-if(sig>0)max(abs(res/(sig*sqrt(1-h))))else NA_real_
    if(startsWith(mod,'M0'))stopifnot(abs(out$effect-out$M0_direct)<1e-10)
   }
  };results[[length(results)+1]]<-as.data.frame(out,stringsAsFactors=FALSE)
 };do.call(rbind,results)
}
if(mode=='check'){
 chosen<-NULL;uf<-NULL;adata<-NULL
 for(i in seq_len(nrow(units))){
  if(is.na(units$input_file[i]))next
  aa<-readRDS(paste0('support/',units$unit_id[i],'.rds'));ok<-which(vapply(aa,function(x)x$summary$status=='eligible_support'&&x$summary$base_model=='M0',logical(1)))
  if(length(ok)){chosen<-aa[[ok[1]]];uf<-units[i,];adata<-read.csv(gzfile(uf$input_file),check.names=FALSE,stringsAsFactors=FALSE);break}
 }
 stopifnot(!is.null(chosen));a<-fit_case(adata,chosen);revcase<-chosen;revcase$support<-rev(chosen$support);b<-fit_case(adata,revcase);err<-max(abs(a$effect-b$effect));stopifnot(err<1e-10)
 # Pure fixture for equal-unit aggregation: a large unit has no extra donor weight.
 toy<-data.frame(donor=c('A','A','B'),effect=c(1,3,9),cells=c(100,10000,200));don<-aggregate(effect~donor,toy,mean);stopifnot(mean(don$effect)==5.5)
 allcases<-readRDS(paste0('support/',uf$unit_id,'.rds'));extra<-list()
 for(mod in c('M1','M2')){
  ix<-which(vapply(allcases,function(x)x$summary$status=='eligible_support'&&x$summary$base_model==mod,logical(1)))
  if(length(ix)){c<-allcases[[ix[1]]];d<-fit_case(adata,c);c$support<-rev(c$support);f<-fit_case(adata,c);ee<-max(abs(d$effect-f$effect));stopifnot(ee<1e-10);extra[[mod]]<-ee}
 }
 write_json(list(status='PASS_IMPLEMENTATION_NOT_SCIENTIFIC_VALIDATION',unit_id=uf$unit_id,plan_id=chosen$summary$plan_id,M0_effect=a$effect,M0_direct=a$M0_direct,row_order_error=err,additional_row_order_errors=extra,donor_equal_weight_fixture=TRUE,no_scores_or_labels_changed=TRUE,R=as.character(getRversion()),time_utc=format(Sys.time(),tz='UTC',usetz=TRUE)),'checks/implementation_check.json',pretty=TRUE,auto_unbox=TRUE)
 cat('IMPLEMENTATION_PASS',uf$unit_id,'\n')
}else{
 stopifnot(mode=='fit',file.exists('checks/implementation_check.json'))
 for(i in seq_len(nrow(units))){
  u<-units[i,];dest<-paste0('models/',u$unit_id,'.csv');receipt<-paste0('models/',u$unit_id,'.json');if(file.exists(receipt)){cat('REUSE_FIT',u$unit_id,'\n');next}
  aa<-readRDS(paste0('support/',u$unit_id,'.rds'));df<-if(!is.na(u$input_file))read.csv(gzfile(u$input_file),check.names=FALSE,stringsAsFactors=FALSE)else NULL
  rows<-do.call(rbind,lapply(aa,function(a)fit_case(df,a)));write.csv(rows,dest,row.names=FALSE,na='')
  write_json(list(unit_id=u$unit_id,rows=nrow(rows),eligible=sum(is.finite(rows$effect)),time_utc=format(Sys.time(),tz='UTC',usetz=TRUE),no_cell_p_values=TRUE),receipt,pretty=TRUE,auto_unbox=TRUE)
  cat('FIT',u$unit_id,sum(is.finite(rows$effect)),'/',nrow(rows),'\n');flush.console()
 }
}
