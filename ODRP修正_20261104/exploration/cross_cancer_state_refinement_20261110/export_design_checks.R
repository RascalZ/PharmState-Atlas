source('support_lib.R')
units<-read.csv('metadata/units.csv',stringsAsFactors=FALSE,na.strings='')
knots<-list();k<-0;chosen<-list()
targets<-list(c('all','common_raw4','M0'),c('all','common_raw4','M1'),c('all','common_raw4','M2'),c('all','common_raw4_remove_all11','M2'),c('author_malignant','common_raw4','M1'),c('author_malignant','common_raw4','M2'))
for(i in seq_len(nrow(units))){
 u<-units[i,];rr<-readRDS(paste0('support/',u$unit_id,'.rds'));df<-NULL
 for(a in rr){
  z<-a$summary
  if(!is.null(a$bases))for(nm in c('D','C'))if(!is.null(a$bases[[nm]])){b<-a$bases[[nm]];k<-k+1;knots[[k]]<-data.frame(plan_id=z$plan_id,covariate=nm,inner1=b$knots[1],inner2=b$knots[2],boundary_low=b$boundary[1],boundary_high=b$boundary[2])}
  if(z$status!='eligible_support')next
  for(j in seq_along(targets))if(is.null(chosen[[as.character(j)]])&&all(c(z$cohort,z$version,z$base_model)==targets[[j]])){
   if(is.null(df))df<-read.csv(gzfile(u$input_file),check.names=FALSE,stringsAsFactors=FALSE)
   d<-df[a$support,,drop=FALSE];des<-design(d,z,a$bases);Y<-d[[paste0(z$program,'__',z$version)]];X<-des$X;fit<-lm.fit(X,Y);revfit<-lm.fit(X[nrow(X):1,,drop=FALSE],rev(Y));err<-max(abs(fit$coefficients-revfit$coefficients));stopifnot(err<1e-10)
   file<-paste0('checks/design_fixture_',j,'.csv');write.csv(data.frame(Y=Y,X,check.names=FALSE),file,row.names=FALSE)
   chosen[[as.character(j)]]<-list(plan_id=z$plan_id,file=file,G_coefficient=unname(fit$coefficients['G']),row_order_error=err,labels_original=TRUE)
  }
 }
}
write.csv(do.call(rbind,knots),'tables/spline_knots.csv',row.names=FALSE)
write_json(chosen,'checks/design_fixtures.json',digits=NA,pretty=TRUE,auto_unbox=TRUE)
cat('KNOTS_AND_DESIGNS',length(knots),length(chosen),'\n')
