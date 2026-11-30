# Fit the inherited common-depth M1 on each new joint grouping and preserve actual support.
args<-commandArgs(TRUE);stopifnot(length(args)==2, args[1]%in%c("primary","extension"),args[2]%in%c("real","controls"))
phase<-args[1];mode<-args[2];source("../cross_cancer_state_refinement_20261110/support_lib.R")
if(phase=="extension")stopifnot(isTRUE(fromJSON("checks/expansion_decision.json")$expand))
if(mode=="controls")stopifnot(fromJSON(paste0("checks/",phase,"_real_replay.json"))$status=="PASS")
options(digits=17)
roster<-read.csv("inputs/roster.csv",check.names=FALSE,na.strings="")
primary<-c("GSE294559","Krieger2021_PDAC")
roster<-roster[if(phase=="primary")roster$dataset_id%in%primary else !roster$dataset_id%in%primary,,drop=FALSE]
rd<-function(p){con<-gzfile(p,"rt");on.exit(close(con));read.csv(con,check.names=FALSE,na.strings="")}
read_at<-function(con,j,n,kind,sz){
 seek(con,where=as.double(j-1)*n*sz,origin="start");readBin(con,what=kind,n=n,size=sz,endian="little",signed=if(sz==1)FALSE else TRUE)
}
one<-function(u){
 src<-file.path("scores",mode,u$unit_id);dest<-file.path("fits",mode,u$unit_id)
 dir.create(dest,recursive=TRUE,showWarnings=FALSE);done<-file.path(dest,"model.json")
 if(file.exists(done)&&Sys.getenv("SG_FORCE_FIT")!="1"){return(invisible(NULL))}
 observed<-tolower(u$input_present)=="true"
 sets<-if(mode=="real")"REAL" else {
   bank<-fromJSON(file.path("checks",paste0(u$dataset_id,"_bank.json")),simplifyVector=FALSE)
   unlist(bank$accepted_ids,use.names=FALSE)
 }
 n<-u$n_registered; yname<-"cycle_program__common_raw4_remove_all11";v<-"common_raw4_remove_all11";df<-NULL
 if(observed){
   stopifnot(file.exists(file.path(src,"score.json")),identical(sets,readLines(file.path(src,"set_ids.txt"))))
   f<-file.path("../..",sub("^[^/]*/","",u$case_file,useBytes=TRUE))
   d<-rd(f);df<-d[,c("cell_id","D",yname)];stopifnot(nrow(d)==n,!anyDuplicated(d$cell_id))
   ga<-read.csv(file.path(src,"group_audit.csv"),stringsAsFactors=FALSE,na.strings="")
   jf<-file(file.path(src,"joint.bin"),"rb");sf<-file(file.path(src,"ucell.bin"),"rb")
   out<-file(file.path(dest,"support.bin.tmp"),"wb");on.exit({close(jf);close(sf);close(out)})
 }
 zlist<-list();spec<-list(unit_id=u$unit_id,donor_id=u$donor_id,dataset_id=u$dataset_id,cohort="all",version=v,signature_id="set",method="joint",base_model="M1",program="cycle_program")
 for(j in seq_along(sets)){
   both_ok<-FALSE
   if(observed){
     g<-read_at(jf,j,n,"integer",1);s<-read_at(sf,j,n,"double",8);stopifnot(length(g)==n,length(s)==n)
     df$set__joint__label<-c("outside","pred_R","pred_S")[g+1L];df$set__joint__score<-s
     h<-ga[ga$set_id==sets[j],];stopifnot(nrow(h)==2);both_ok<-all(h$status=="groupable")
   }
   t<-preflight(df,spec,if(!observed)u$source_hold_reason else "")
   z<-t$summary
   if(observed && !both_ok){z$status<-"HOLD";z$reason<-paste(c(paste(h$method[h$status!="groupable"],h$status[h$status!="groupable"],sep=":"),z$reason),collapse=";")}
   else if(observed)z$reason<-gsub("original_grouping_HOLD","joint_raw_tail_lt100",z$reason,fixed=TRUE)
   e<-NA_real_
   if(observed){
    use<-t$support;member<-raw(n)
    if(length(use))member[use]<-as.raw(g[use]+if(z$status=="eligible_support")2L else 0L)
    writeBin(member,out)
    if(z$status=="eligible_support"){
      X<-design(df[use,,drop=FALSE],spec,t$bases)$X;G<-X[,"G"]
      stopifnot(qr(X)$rank==5,sum(G==1)==z$n_support_S,sum(G==0)==z$n_support_R)
      e<-unname(lm.fit(X,df[[yname]][use])$coefficients["G"]);stopifnot(is.finite(e))
    }
   }
   z$set_id<-sets[j];z$n_registered<-n;z$input_present<-observed;z$both_groupable<-both_ok
   z$fit_S<-if(is.finite(e))z$n_support_S else 0L;z$fit_R<-if(is.finite(e))z$n_support_R else 0L;z$effect<-e
   zlist[[j]]<-as.data.frame(z)
 }
 if(observed){
   close(jf);close(sf);close(out);on.exit(NULL)
   tmp<-file.path(dest,"support.bin.tmp");final<-file.path(dest,"support.bin")
   if(file.exists(final)&&identical(unname(tools::md5sum(tmp)),unname(tools::md5sum(final)))){
     unlink(tmp)
   }else if(file.exists(final))stop("Rebuilt native support differs from the checked file for ",u$unit_id)
   else stopifnot(file.rename(tmp,final))
 }
 ans<-do.call(rbind,zlist);write.csv(ans,file.path(dest,"unit_effects.csv"),row.names=FALSE,na="")
 write_json(list(unit_id=u$unit_id,mode=mode,n_sets=length(sets),n_fit=sum(is.finite(ans$effect)),
        support_codes="uint8; 0 excluded, 1/2 R/S in depth range of held model, 3/4 supported R/S actually fitted",
        native_order="score folder set_ids.txt, raw culture cells.txt"),done,auto_unbox=TRUE,pretty=TRUE)
 cat("M1_COMPLETE",mode,u$unit_id,length(sets),sum(is.finite(ans$effect)),"\n");flush.console()
}
for(i in seq_len(nrow(roster)))one(roster[i,])
