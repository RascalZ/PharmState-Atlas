args<-commandArgs(TRUE)
suppressPackageStartupMessages({library(readxl);library(jsonlite)})
s<-excel_sheets(args[1])
out<-setNames(lapply(s,function(sheet) {
 a<-read_excel(args[1],sheet=sheet,col_names=FALSE,col_types="text",.name_repair="minimal")
 list(n=nrow(a),k=ncol(a),rows=unname(lapply(seq_len(nrow(a)),function(i) unname(as.character(a[i,])))))
}),s)
write_json(out,args[2],na="null",pretty=FALSE,auto_unbox=TRUE)

