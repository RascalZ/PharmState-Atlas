# Archived UCell adapter with the frozen erlotinib signature only.
suppressPackageStartupMessages({library(Matrix);library(UCell);library(jsonlite);library(BiocParallel)})
arguments <- commandArgs(TRUE)
folder <- arguments[1]
gene <- readLines("cache/scoring_genes.txt", encoding="UTF-8")
cell <- readLines(file.path(folder,"cells.txt"),encoding="UTF-8")
m <- fromJSON(file.path(folder,"score_input.json"))
x <- readBin(file.path(folder,"x.bin"),"double",n=m$nnz,size=8,endian="little")
i <- readBin(file.path(folder,"i.bin"),"integer",n=m$nnz,size=4,endian="little")
p <- readBin(file.path(folder,"p.bin"),"integer",n=length(cell)+1,size=4,endian="little")
counts <- new("dgCMatrix",x=x,i=i,p=p,Dim=as.integer(c(length(gene),length(cell))),Dimnames=list(gene,cell))
rm(x,i,p)
stopifnot(validObject(counts),sum(counts)==m$total_UMI,!anyDuplicated(gene),!anyDuplicated(cell))
target <- fromJSON("cache/erlotinib_signature.json",simplifyVector=FALSE)
features <- lapply(target,unlist)
stopifnot(all(lengths(features)>=200L), all(unlist(features) %in% gene))
u <- ScoreSignatures_UCell(counts,features=features,maxRank=1500,name="",chunk.size=100,
                          BPPARAM=SerialParam(),ncores=1,ties.method="average",force.gc=TRUE)
stopifnot(identical(rownames(u),cell), all(is.finite(as.matrix(u))))
write.csv(data.frame(cell_id=cell,u,check.names=FALSE),file.path(folder,"ucell.csv"),row.names=FALSE)
write_json(list(R=as.character(getRversion()),UCell=as.character(packageVersion("UCell")),
                Matrix=as.character(packageVersion("Matrix")),BiocParallel=as.character(packageVersion("BiocParallel")),
                serial=TRUE, maxRank=1500),file.path(folder,"ucell_environment.json"),pretty=TRUE,auto_unbox=TRUE)
