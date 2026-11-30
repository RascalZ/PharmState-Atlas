# Independent quartile assignment and native-cell M1 formula on the true signature and first two controls.
args<-commandArgs(TRUE);ph<-args[1];suppressPackageStartupMessages(library(jsonlite))
r<-read.csv("inputs/roster.csv",na.strings="");prim<-c("GSE294559","Krieger2021_PDAC")
r<-r[(if(ph=="primary")r$dataset_id%in%prim else !r$dataset_id%in%prim)&tolower(r$input_present)=="true",]
chunk<-function(p,index,n,kind,size){f<-file(p,"rb");on.exit(close(f));seek(f,as.double(index-1)*n*size,"start");readBin(f,kind,n=n,size=size,endian="little",signed=size!=1)}
labels<-function(scores){
 valid<-is.finite(scores);v<-scores[valid];n<-length(scores);lab<-integer(n)
 if(length(v)<400||length(unique(v))<4){lab[valid]<-5L;return(lab)}
 q<-quantile(v,c(.25,.75),type=7);lo<-scores<q[1]&valid;hi<-scores>q[2]&valid
 if(q[1]>=q[2]||min(sum(lo),sum(hi))<100){lab[valid]<-5L;return(lab)}
 lab[valid]<-1L;lab[valid&(scores==q[1]|scores==q[2])]<-2L;lab[lo]<-3L;lab[hi]<-4L;lab
}
out<-list()
for(i in seq_len(nrow(r))){
 u<-r[i,];file<-file.path("../..",sub("^[^/]*/","",u$case_file,useBytes=TRUE));con<-gzfile(file,"rt")
 original<-read.csv(con,na.strings="",check.names=FALSE);close(con)
 L<-log1p(original$n_counts);Y<-original$cycle_program__common_raw4_remove_all11;n<-nrow(original)
 for(mode in c("real","controls")){
   s<-file.path("scores",mode,u$unit_id);g<-file.path("fits",mode,u$unit_id)
   sets<-head(readLines(file.path(s,"set_ids.txt")),2)
   tab<-read.csv(file.path(g,"unit_effects.csv"),na.strings="")
   for(j in seq_along(sets)){
     up<-labels(chunk(file.path(s,"ucell.bin"),j,n,"double",8));bp<-labels(chunk(file.path(s,"bcs.bin"),j,n,"double",8))
     stopifnot(all(up==chunk(file.path(s,"ucell_labels.bin"),j,n,"integer",1)),all(bp==chunk(file.path(s,"bcs_labels.bin"),j,n,"integer",1)))
     grp<-ifelse(up==4&bp==4,2L,ifelse(up==3&bp==3,1L,0L));oldg<-chunk(file.path(s,"joint.bin"),j,n,"integer",1)
     stopifnot(identical(as.integer(grp),oldg))
     hi<-grp==2&is.finite(L)&is.finite(Y);lo<-grp==1&is.finite(L)&is.finite(Y)
     sel<-hi|lo
     if(any(hi)&&any(lo)){
       qa<-quantile(L[hi],c(.05,.95),type=7);qb<-quantile(L[lo],c(.05,.95),type=7)
       low<-max(qa[1],qb[1]);high<-min(qa[2],qb[2]);sel<-sel&low<high&L>=low&L<=high
     }
     saved<-chunk(file.path(g,"support.bin"),j,n,"integer",1);stopifnot(all((saved>0)==sel))
     v<-tab[tab$set_id==sets[j],];e<-err<-NA_real_
     if(v$status=="eligible_support"){
       d<-data.frame(y=Y[sel],high=as.integer(hi[sel]),L=L[sel]);e<-unname(coef(lm(y~high+splines::ns(L,3),data=d))["high"])
       err<-abs(e-v$effect);stopifnot(err<1e-12,all((saved==3L)==(sel&lo)),all((saved==4L)==(sel&hi)))
     }
     out[[length(out)+1L]]<-data.frame(dataset_id=u$dataset_id,unit_id=u$unit_id,set_id=sets[j],n_native=n,raw_S=sum(hi),raw_R=sum(lo),
         depth_S=sum(hi&sel),depth_R=sum(lo&sel),IDs_equal=TRUE,status=v$status,independent=e,archived=v$effect,abs_error=err)
   }
 }
}
write.csv(do.call(rbind,out),file.path("checks",paste0(ph,"_independent_M1.csv")),row.names=FALSE,na="")
cat("INDEPENDENT_M1",length(out),"\n")
