suppressPackageStartupMessages({library(Matrix);library(UCell);library(jsonlite);library(BiocParallel)})
args<-commandArgs(TRUE);sid<-args[1];folder<-file.path('../../scoring/signature_validation_20261105/inputs',sid)
gene<-readLines(file.path(folder,'genes.txt'));cell<-readLines(file.path(folder,'cells.txt'));meta<-fromJSON(file.path(folder,'matrix.json'))
sigs<-fromJSON('assets/control_signatures.json',simplifyVector=FALSE)
features<-list();calibration<-list()
for(s in sigs)for(arm in c('up','down')){
 name<-paste(s$pair_id,s$study,arm,sep='__');features[[name]]<-unlist(s[[arm]])
 if(s$family=='real'||s$replicate<=2)calibration[[name]]<-unlist(s[[arm]])
}
rankfile<-file.path('cache',paste0(sid,'.ranks.rds'))
if(!file.exists(rankfile)){
 x<-readBin(file.path(folder,'x.bin'),'double',n=meta$nnz,size=8,endian='little');i<-readBin(file.path(folder,'i.bin'),'integer',n=meta$nnz,size=4,endian='little');p<-readBin(file.path(folder,'p.bin'),'integer',n=length(cell)+1,size=4,endian='little')
 counts<-new('dgCMatrix',x=x,i=i,p=p,Dim=as.integer(c(length(gene),length(cell))),Dimnames=list(gene,cell));rm(x,i,p);gc()
 stopifnot(sum(counts)==meta$total_UMI)
 ranks<-StoreRankings_UCell(counts,maxRank=1500,chunk.size=100,BPPARAM=SerialParam(),ncores=1,ties.method='average',force.gc=TRUE)
 saveRDS(ranks,rankfile,compress=FALSE);rm(counts);gc()
}else ranks<-readRDS(rankfile)
stopifnot(identical(rownames(ranks),gene),identical(colnames(ranks),cell))
# The installed precalc.ranks wrapper infers max(ranks)+1, which is 1500.5 for
# fractional tied ranks. Validate against the original direct-count maxRank=1500 API.
x<-readBin(file.path(folder,'x.bin'),'double',n=meta$nnz,size=8,endian='little');i<-readBin(file.path(folder,'i.bin'),'integer',n=meta$nnz,size=4,endian='little');p<-readBin(file.path(folder,'p.bin'),'integer',n=length(cell)+1,size=4,endian='little')
counts<-new('dgCMatrix',x=x,i=i,p=p,Dim=as.integer(c(length(gene),length(cell))),Dimnames=list(gene,cell));rm(x,i,p);gc()
official<-ScoreSignatures_UCell(matrix=counts,features=calibration,maxRank=1500,name='',chunk.size=100,ties.method='average',force.gc=TRUE,BPPARAM=SerialParam(),ncores=1)
rm(counts);gc()
deficit<-ranks;deficit@x<-1500-deficit@x
sz<-lengths(features);M<-sparseMatrix(i=rep(seq_along(features),sz),j=match(unlist(features),gene),x=1,dims=c(length(features),length(gene)))
v<-as.matrix(M%*%deficit);minimum<-sz*(sz+1)/2
scores<-1-((sz*1500-v)-minimum)/(sz*1500-minimum)
rownames(scores)<-names(features);colnames(scores)<-cell
stopifnot(setequal(rownames(official),cell),setequal(colnames(official),names(calibration)))
official<-official[cell,names(calibration),drop=FALSE]
err<-max(abs(t(scores[names(calibration),,drop=FALSE])-as.matrix(official)))
cat('OFFICIAL_NUMERICAL_ERROR',err,'\n')
stopifnot(err<1e-12,all(is.finite(scores)))
old<-read.csv(file.path(folder,'ucell.csv'),check.names=FALSE)
old_err<-max(vapply(c('CTRP','PRISM'),function(study){sig<-if(study=='CTRP')'sig-20980' else 'sig-21250';max(vapply(c('up','down'),function(arm)max(abs(scores[paste('real',study,arm,sep='__'),]-old[[paste0(sig,'__',arm)]])),numeric(1)))},numeric(1)))
stopifnot(old_err<1e-12)
writeBin(as.numeric(scores),file.path('cache',paste0(sid,'.ucell_arms.bin')),size=8,endian='little')
writeLines(rownames(scores),'assets/arm_names.txt')
write_json(list(source_id=sid,n_cells=length(cell),n_arms=nrow(scores),official_calibration_arms=length(calibration),max_official_difference=err,max_old_real_difference=old_err,UCell=as.character(packageVersion('UCell'))),file.path('cache',paste0(sid,'.ucell_receipt.json')),auto_unbox=TRUE,pretty=TRUE)
cat('UCELL_CACHED_COMPLETE',sid,nrow(scores),'arms',err,'\n')
