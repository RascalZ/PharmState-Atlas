# Independent rebuild directly from archived score tables. No project model or membership helpers.
options(digits=17)
r<-read.csv("../r3_cycle_overlap_and_controls_20261120/inputs/unit_roster.csv",na.strings="")
r<-r[grepl("::JK152$",r$donor_id)|r$unit_id=="GSE294559_P001",]
f<-read.csv("tables/unit_effects.csv",na.strings="")
readg<-function(p){con<-gzfile(p,"rt");on.exit(close(con));read.csv(con,check.names=FALSE,na.strings="")}
support<-readg("support/depth_supported_cells.csv.gz")
support<-support[support$model=="M1",]
save<-list()
for(j in seq_len(nrow(r))){
 u<-r[j,];d<-readg(file.path("../r3_cycle_overlap_and_controls_20261120",u$input_file))
 k<-if(u$dataset_id=="GSE173278"){
   a<-readg(file.path("../r3_cycle_overlap_and_controls_20261120",u$labels_file))
   a<-a[a$signature_id=="sig-20898",];a<-a[match(d$cell_id,a$cell_id),]
   stopifnot(identical(d$cell_id,a$cell_id),!anyDuplicated(a$cell_id))
   data.frame(a=a$ucell_signed_label,b=a$bcs_label)
 } else data.frame(a=d[["sig-20898__ucell_signed__label"]],b=d[["sig-20898__bcs__label"]])
 mem<-readg(file.path("inputs/membership",paste0(u$unit_id,".csv.gz")))
 for(comp in c("both","ucell_only","bcs_only")){
  pos<-switch(comp,both=k$a=="pred_S"&k$b=="pred_S",ucell_only=k$a=="pred_S"&k$b=="middle",bcs_only=k$a=="middle"&k$b=="pred_S")
  neg<-switch(comp,both=k$a=="pred_R"&k$b=="pred_R",ucell_only=k$a=="pred_R"&k$b=="middle",bcs_only=k$a=="middle"&k$b=="pred_R")
  original<-mem[which(mem$comparison==comp),]
  stopifnot(setequal(original$cell_id[original$arm=="S"],d$cell_id[pos]),setequal(original$cell_id[original$arm=="R"],d$cell_id[neg]))
  y<-d[["cycle_program__common_raw4_remove_all11"]];log_depth<-log1p(d$n_counts)
  pos<-pos&is.finite(y);neg<-neg&is.finite(y)
  lo<-max(quantile(log_depth[pos],.05,type=7),quantile(log_depth[neg],.05,type=7))
  hi<-min(quantile(log_depth[pos],.95,type=7),quantile(log_depth[neg],.95,type=7))
  use<-(pos|neg)&log_depth>=lo&log_depth<=hi
  ids<-support[support$unit_id==u$unit_id & support$comparison==comp,]
  stopifnot(setequal(ids$cell_id[ids$arm=="S"],d$cell_id[use&pos]),setequal(ids$cell_id[ids$arm=="R"],d$cell_id[use&neg]))
  fit<-f[f$unit_id==u$unit_id & f$comparison==comp,]
  beta<-err<-NA_real_
  if(fit$status=="eligible_support"){
    # Subset to the final rows before spline creation. R's formula subset= would use the wrong knots.
    dat<-data.frame(Y=y[use],high=as.integer(pos[use]),L=log_depth[use])
    beta<-unname(coef(lm(Y~high+splines::ns(L,df=3),data=dat))["high"])
    err<-abs(beta-fit$effect164);stopifnot(err<1e-12)
  }
  save[[length(save)+1L]]<-data.frame(unit_id=u$unit_id,comparison=comp,raw_S=sum(pos),raw_R=sum(neg),
     depth_S=sum(use&pos),depth_R=sum(use&neg),same_IDs=TRUE,status=fit$status,independent_beta=beta,table_beta=fit$effect164,abs_error=err)
 }
}
write.csv(do.call(rbind,save),"checks/independent_P001_JK152.csv",row.names=FALSE,na="")
cat("INDEPENDENT_REPLAY",length(save),"rows\n")
