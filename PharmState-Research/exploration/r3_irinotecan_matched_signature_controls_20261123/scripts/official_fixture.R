# Run the original package scoring APIs on selected native cells; verify both real and randomized arms.
suppressPackageStartupMessages({library(Matrix);library(UCell);library(Seurat);library(BiocParallel);library(jsonlite)})
args<-commandArgs(TRUE);ph<-args[1]
src_auth<-"../../eligibility/signature_scoring_review_20261105/sources"
source(file.path(src_auth,"beyondcell_R_objects.R"));source(file.path(src_auth,"beyondcell_Score.R"))
r<-read.csv("inputs/roster.csv",na.strings="");prim<-c("GSE294559","Krieger2021_PDAC")
r<-r[(if(ph=="primary")r$dataset_id%in%prim else !r$dataset_id%in%prim)&tolower(r$input_present)=="true",]
features<-fromJSON("../cross_cancer_independent_validation_20261110/assets/drug_signatures.json",simplifyVector=FALSE)
sig<-features[[which(vapply(features,function(x)x$signature_id=="sig-20898",logical(1)))]]
res<-list()
read_slice<-function(path,first,n,ty,size){f<-file(path,"rb");on.exit(close(f));seek(f,where=as.double(first)*size,origin="start");readBin(f,ty,n=n,size=size,endian="little")}
for(i in seq_len(nrow(r))){
 u<-r[i,];f<-file.path("../..",sub("^[^/]*/","",u$raw_folder,useBytes=TRUE))
 gene<-readLines(file.path(f,"genes.txt"),encoding="UTF-8");cells<-readLines(file.path(f,"cells.txt"),encoding="UTF-8")
 rp<-read_slice(file.path(f,"p.bin"),0,length(cells)+1,"integer",4)
 bank<-fromJSON(file.path("inputs",paste0(u$dataset_id,"_accepted_sets.json")),simplifyVector=FALSE)
 sets<-c(list(list(id="REAL",up=sig$up,down=sig$down)),head(bank,2))
 gl<-list();uc<-list()
 for(s in sets){gl[[s$id]]<-list(up=unlist(s$up),down=unlist(s$down));for(ar in c("up","down"))uc[[paste(s$id,ar,sep="__")]]<-intersect(gl[[s$id]][[ar]],gene)}
 base<-file.path("scores","real",u$unit_id);chk<-read.csv(file.path(base,"official_fixture.csv"),stringsAsFactors=FALSE)
 pick<-sort(unique(chk$raw_col));X<-matrix(0,nrow=length(gene),ncol=length(pick),dimnames=list(gene,cells[pick]))
 for(b in seq_along(pick)){
   p<-pick[b];start<-rp[p];n<-rp[p+1]-start
   ix<-read_slice(file.path(f,"i.bin"),start,n,"integer",4);val<-read_slice(file.path(f,"x.bin"),start,n,"double",8)
   X[ix+1,b]<-val
 }
 stopifnot(identical(cells[pick],chk$native_cell_id[seq_along(pick)]))
 val<-ScoreSignatures_UCell(as(X,"dgCMatrix"),features=uc,maxRank=1500,ties.method="average",name="",BPPARAM=SerialParam(),ncores=1,chunk.size=100)
 gs<-geneset(genelist=gl,n.genes=250,mode=c("up","down"),info=data.frame(),inverse.score=FALSE)
 mat<-log1p(sweep(X,2,colSums(X),"/")*10000)
 invisible(capture.output(auth<-bcScore(mat,gs,expr.thres=.1)))
 for(k in seq_along(sets)){
   id<-sets[[k]]$id;folder<-file.path("scores",if(k==1)"real" else "controls",u$unit_id)
   fixture<-read.csv(file.path(folder,"official_fixture.csv"),stringsAsFactors=FALSE)
   diff<-0
   for(arm in c("up","down")){
     z<-fixture[fixture$set_id==id&fixture$arm==arm,]
     diff<-max(diff,abs(val[z$native_cell_id,paste(id,arm,sep="__")]-z$ucell_arm))
   }
   # Matrix file contains the project signed BCS, already rounded and eligible-cell masked.
   set_ids<-readLines(file.path(folder,"set_ids.txt"));k0<-match(id,set_ids)
   b<-read_slice(file.path(folder,"bcs.bin"),(k0-1)*length(cells),length(cells),"double",8)[pick]
   authv<-as.numeric(auth@data[id,cells[pick]]);ok<-is.finite(b)
   bdiff<-if(any(ok))max(abs(b[ok]-authv[ok])) else NA_real_
   stopifnot(diff<1e-12,all(is.finite(authv[ok])),!any(ok)||bdiff<.0051)
   res[[length(res)+1]]<-data.frame(dataset_id=u$dataset_id,unit_id=u$unit_id,set_id=id,n_native=length(pick),
      n_BCS_eligible=sum(ok),max_official_UCell_arm_difference=diff,max_author_BCS_difference=bdiff)
 }
}
write.csv(do.call(rbind,res),file.path("checks",paste0(ph,"_official_fixtures.csv")),row.names=FALSE,na="")
cat("OFFICIAL_BOTH_VERIFIED",length(res),"rows\n")
quit(save="no",status=0,runLast=FALSE)
