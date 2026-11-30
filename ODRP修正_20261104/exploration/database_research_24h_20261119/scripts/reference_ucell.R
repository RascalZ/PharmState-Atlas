Sys.setenv(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",RCPP_PARALLEL_NUM_THREADS="1")
suppressPackageStartupMessages({library(Matrix);library(UCell);library(jsonlite);library(BiocParallel)})
a<-commandArgs(TRUE)
stopifnot(length(a)==2,a[2] %in% c("real","controls"))
uid<-a[1]
batch<-a[2]
root<-file.path("inputs","matched_reference")
m<-read.csv(file.path(root,"reference_unit_axes.csv"),stringsAsFactors=FALSE)
m<-m[m$unit_id==uid,,drop=FALSE]
stopifnot(nrow(m)==1)
dest<-file.path(root,uid)
folder<-m$matrix_dir
gene<-readLines(file.path(folder,"genes.txt"),encoding="UTF-8")
cell<-readLines(file.path(folder,"cells.txt"),encoding="UTF-8")
meta<-fromJSON(file.path(folder,"matrix.json"))
x<-readBin(file.path(folder,"x.bin"),"double",n=meta$nnz,size=8,endian="little")
i<-readBin(file.path(folder,"i.bin"),"integer",n=meta$nnz,size=4,endian="little")
p<-readBin(file.path(folder,"p.bin"),"integer",n=length(cell)+1,size=4,endian="little")
counts<-new("dgCMatrix",x=x,i=i,p=p,Dim=as.integer(c(length(gene),length(cell))),Dimnames=list(gene,cell))
rm(x,i,p); gc()
stopifnot(validObject(counts),sum(counts)==meta$total_UMI,!anyDuplicated(gene),!anyDuplicated(cell))
sigs<-fromJSON(file.path(root,"reference_signatures.json"),simplifyVector=FALSE)
request<-if(batch=="real") sigs[1] else sigs[-1]
arms<-function(sigs) {
  features<-list()
  for(s in sigs) for(arm in c("up","down")) {
    v<-intersect(unlist(s[[arm]]),gene)
    stopifnot(length(v)>=200)
    features[[paste(s$control_id,arm,sep="__")]]<-v
  }
  features
}
features<-arms(request)
calibration<-arms(if(batch=="real") sigs[1] else sigs[2:3])
cache<-if(m$dataset_id=="Krieger2021_PDAC") file.path("../pdac_r4_source_matched_controls_20261106/cache",paste0(m$source_specimen,".ranks.rds")) else file.path(dest,"ranks.rds")
if(file.exists(cache)) {
  ranks<-readRDS(cache)
} else {
  ranks<-StoreRankings_UCell(counts,maxRank=1500,chunk.size=100,BPPARAM=SerialParam(),ncores=1,ties.method="average",force.gc=TRUE)
  if(m$dataset_id!="Krieger2021_PDAC") {
    saveRDS(ranks,paste0(cache,".part"),compress=FALSE)
    stopifnot(file.rename(paste0(cache,".part"),cache))
  }
}
stopifnot(identical(rownames(ranks),gene),identical(colnames(ranks),cell))
pos<-unique(as.integer(floor(seq(0,length(cell)-1,length.out=12)))+1L)
direct<-ScoreSignatures_UCell(matrix=counts[,pos,drop=FALSE],features=calibration,maxRank=1500,name="",chunk.size=100,
                             ties.method="average",force.gc=TRUE,BPPARAM=SerialParam(),ncores=1)
stopifnot(setequal(rownames(direct),cell[pos]),setequal(colnames(direct),names(calibration)))
rm(counts);gc()
ranks@x<-1500-ranks@x
n<-lengths(features)
W<-sparseMatrix(i=rep(seq_along(features),n),j=match(unlist(features),gene),x=1,
                dims=c(length(features),length(gene)))
tot<-as.matrix(W %*% ranks)
minimum<-n*(n+1)/2
u<-1-((n*1500-tot)-minimum)/(n*1500-minimum)
rownames(u)<-names(features)
colnames(u)<-cell
compare<-direct[cell[pos],names(calibration),drop=FALSE]
err<-max(abs(t(u[names(calibration),pos,drop=FALSE])-as.matrix(compare)))
stopifnot(err<1e-12,all(is.finite(u)))
writeBin(as.numeric(u),file.path(dest,paste0(batch,"_ucell_arms.bin")),size=8,endian="little")
write_json(list(unit=uid,batch=batch,n_cells=length(cell),n_arms=nrow(u),native_n_arms=unname(n),
                official_12_sample_max_abs=err,source_total_UMI=sum(meta$total_UMI),
                UCell_version=as.character(packageVersion("UCell")),rank_cache=cache),
           file.path(dest,paste0(batch,"_ucell_check.json")),pretty=TRUE,auto_unbox=TRUE)
cat("UCELL_REFERENCE",uid,batch,err,"\n")
