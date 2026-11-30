source('support_lib.R')
units<-read.csv('metadata/units.csv',stringsAsFactors=FALSE,check.names=FALSE,na.strings='')
all<-list();k<-0;bins<-list();bidx<-0
for(i in seq_len(nrow(units))){
 u<-units[i,];df<-if(!is.na(u$input_file))read.csv(gzfile(u$input_file),stringsAsFactors=FALSE,check.names=FALSE)else NULL
 spec<-make_specs(u);res<-lapply(spec,function(s)preflight(df,s,if(!is.na(u$pre_score_hold))u$pre_score_hold else 'missing_prior_input'))
 saveRDS(res,file=paste0('support/',u$unit_id,'.rds'),compress=TRUE)
 con<-gzfile(paste0('support/',u$unit_id,'_members.csv.gz'),'wt');writeLines('plan_id,cell_id,G,complete_case,in_support',con)
 for(a in res){
  k<-k+1;all[[k]]<-as.data.frame(a$summary,stringsAsFactors=FALSE)
  if(length(a$complete)){
   z<-a$summary;lab<-df[[paste0(z$signature_id,'__',z$method,'__label')]];m<-data.frame(plan_id=z$plan_id,cell_id=df$cell_id[a$complete],G=as.integer(lab[a$complete]=='pred_S'),complete_case=TRUE,in_support=a$complete%in%a$support)
   write.table(m,con,sep=',',row.names=FALSE,col.names=FALSE,quote=TRUE)
  }
  if(!is.null(a$bins)){bidx<-bidx+1;bins[[bidx]]<-cbind(plan_id=a$summary$plan_id,a$bins)}
 };close(con);cat('SUPPORT',u$unit_id,sum(vapply(res,function(x)x$summary$status=='eligible_support',logical(1))),'/',length(res),'\n');flush.console()
}
write.csv(do.call(rbind,all),'tables/support_preflight.csv',row.names=FALSE,na='')
write.csv(do.call(rbind,bins),'tables/support_grid_bins.csv',row.names=FALSE,na='')
write_json(list(stage='support/complete-case diagnostics only; no outcome regression',R=as.character(getRversion()),splines=as.character(packageVersion('splines')),n_planned=length(all),time_utc=format(Sys.time(),tz='UTC',usetz=TRUE)),'checks/support_preflight.json',pretty=TRUE,auto_unbox=TRUE)
cat('SUPPORT_COMPLETE',length(all),'\n')
