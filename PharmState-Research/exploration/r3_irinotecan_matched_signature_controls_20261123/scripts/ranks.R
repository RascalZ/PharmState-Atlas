# Serialize official UCell 2.8.0 sparse ranks in integer half-rank units.
suppressPackageStartupMessages({library(Matrix);library(UCell);library(BiocParallel);library(jsonlite)})
stopifnot(as.character(packageVersion("UCell"))=="2.8.0",file.exists("checks/plan.json"))
args<-commandArgs(TRUE);phase<-args[1];stopifnot(phase%in%c("primary","extension"))
if(phase=="extension")stopifnot(identical(fromJSON("checks/expansion_decision.json")$expand,TRUE))
a<-read.csv("inputs/roster.csv",check.names=FALSE,na.strings="")
s0<-c("GSE294559","Krieger2021_PDAC")
a<-a[(tolower(a$input_present)=="true")&(if(phase=="primary")a$dataset_id%in%s0 else !a$dataset_id%in%s0),,drop=FALSE]
if(length(args)>1)a<-a[a$unit_id==args[2],,drop=FALSE]
read_slice<-function(path,start,n,kind,size){
 c<-file(path,"rb");on.exit(close(c));seek(c,where=as.double(start)*size,origin="start")
 readBin(c,kind,n=n,size=size,endian="little")
}
one<-function(w){
 dest<-file.path("cache",w$unit_id);dir.create(dest,recursive=TRUE,showWarnings=FALSE);done<-file.path(dest,"rank.json")
 if(file.exists(done)){
  k<-fromJSON(done);stopifnot(file.size(file.path(dest,"rank_i.bin"))==k$nnz*4,file.size(file.path(dest,"rank_deficit2.bin"))==k$nnz*2)
  return(invisible(NULL))
 }
 f<-file.path("../..",sub("^[^/]*/","",w$raw_folder,useBytes=TRUE))
 gene<-readLines(file.path(f,"genes.txt"),encoding="UTF-8");cell<-readLines(file.path(f,"cells.txt"),encoding="UTF-8")
 ng<-length(gene);nc<-length(cell);stopifnot(nc==w$n_registered)
 p<-read_slice(file.path(f,"p.bin"),0,nc+1,"integer",4)
 cached<-!is.na(w$official_rank_file)
 old<-if(cached)readRDS(file.path("../..",sub("^[^/]*/","",w$official_rank_file,useBytes=TRUE)))else NULL
 if(cached)stopifnot(identical(rownames(old),gene),identical(colnames(old),cell))
 outi<-file(file.path(dest,"rank_i.bin.tmp"),"wb");outv<-file(file.path(dest,"rank_deficit2.bin.tmp"),"wb")
 ptr<-integer(nc+1);nz<-0L
 tryCatch({
  for(a in seq.int(1L,nc,by=200L)){
   b<-min(nc,a+199L);j<-a:b
   if(cached) rk<-old[,j,drop=FALSE] else{
    first<-p[a];end<-p[b+1];nn<-end-first
    X<-new("dgCMatrix",x=read_slice(file.path(f,"x.bin"),first,nn,"double",8),
       i=read_slice(file.path(f,"i.bin"),first,nn,"integer",4),p=as.integer(p[a:(b+1)]-first),
       Dim=as.integer(c(ng,length(j))),Dimnames=list(gene,cell[j]))
    rk<-StoreRankings_UCell(X,maxRank=1500,chunk.size=100,ncores=1,BPPARAM=SerialParam(),ties.method="average",force.gc=FALSE)
   }
   stopifnot(identical(rownames(rk),gene),identical(colnames(rk),cell[j]))
   half<-2*(1500-rk@x);stopifnot(all(half>=0&half<=3000),all(half==floor(half)))
   writeBin(rk@i,outi,size=4,endian="little");writeBin(as.integer(half),outv,size=2,endian="little")
   ptr[j+1L]<-nz+rk@p[-1];nz<-ptr[b+1L]
  }
 },finally={close(outi);close(outv)})
 for(k in c("rank_i.bin","rank_deficit2.bin")){
   from<-file.path(dest,paste0(k,".tmp"));to<-file.path(dest,k);stopifnot(file.rename(from,to))
 }
 writeBin(ptr,file.path(dest,"rank_p.bin"),size=4,endian="little")
 write_json(list(unit=w$unit_id,shape=c(ng,nc),nnz=nz,source=if(cached)"verified archived official StoreRankings_UCell" else "official StoreRankings_UCell from raw counts",
       maxRank=1500,ties="average",UCell=as.character(packageVersion("UCell")),Matrix=as.character(packageVersion("Matrix"))),done,auto_unbox=TRUE,pretty=TRUE)
 cat("OFFICIAL_RANKS",w$unit_id,nc,nz,"\n");flush.console()
}
for(i in seq_len(nrow(a)))one(a[i,])
