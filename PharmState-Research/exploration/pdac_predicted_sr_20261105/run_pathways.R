suppressPackageStartupMessages({library(fgsea);library(jsonlite)})
dir.create('pathways',showWarnings=FALSE)
cat<-read.csv('DE/analysis_catalog.csv',check.names=FALSE);gmt<-gmtPathways('assets/h.all.v2025.1.Hs.symbols.gmt')
sigs<-fromJSON('assets/drug_signatures.json',simplifyVector=FALSE);own<-setNames(lapply(sigs,function(s)unique(c(unlist(s$up),unlist(s$down)))),vapply(sigs,function(s)s$signature_id,character(1)));allinput<-unique(unlist(own))
for(i in seq_len(nrow(cat))){
 a<-cat[i,];id<-a$analysis_id;f<-file.path('DE',paste0(id,'.results.csv.gz'));if(!file.exists(file.path('DE',paste0(id,'.receipt.json'))))next
 tab<-read.csv(gzfile(f),check.names=FALSE)
 for(mode in c('full','remove_all11_inputs')){
  out<-file.path('pathways',paste0(id,'__',mode,'.csv'));if(file.exists(out))next
  z<-if(mode=='full')tab else tab[!tab$gene %in% allinput,];z<-z[order(-z$rank_statistic,z$gene),];ranks<-setNames(z$rank_statistic,z$gene)
  set.seed(20261105);res<-fgseaMultilevel(pathways=gmt,stats=ranks,minSize=15,maxSize=500,nPermSimple=10000,eps=0,nproc=1)
  res<-as.data.frame(res);res$leading_edge_count<-lengths(res$leadingEdge);res$leading_edge_own_input_count<-vapply(res$leadingEdge,function(x)sum(x %in% own[[a$signature_id]]),integer(1));res$leading_edge_all11_input_count<-vapply(res$leadingEdge,function(x)sum(x %in% allinput),integer(1))
  res$pathway_own_input_count<-vapply(res$pathway,function(p)sum(gmt[[p]] %in% own[[a$signature_id]]),integer(1));res$pathway_all11_input_count<-vapply(res$pathway,function(p)sum(gmt[[p]] %in% allinput),integer(1));res$pathway_original_size<-vapply(res$pathway,function(p)length(gmt[[p]]),integer(1))
  res$leadingEdge<-vapply(res$leadingEdge,paste,character(1),collapse=';');res$analysis_id<-id;res$drug<-a$drug;res$family<-a$family;res$mode<-mode;res$n_ranked_genes<-length(ranks);res$n_tied_rank_values<-sum(duplicated(ranks));res$own_signature_id<-a$signature_id
  sizes<-vapply(gmt,function(g)sum(g %in% names(ranks)),integer(1));excluded<-data.frame(pathway=names(sizes),matched_size=sizes,reason=ifelse(sizes<15,'less_than15_matched_genes',ifelse(sizes>500,'more_than500_matched_genes','tested')));write.csv(excluded,paste0(out,'.coverage.csv'),row.names=FALSE)
  write.csv(res,out,row.names=FALSE);cat(i,'/',nrow(cat),id,mode,nrow(res),'pathways\n');flush.console()
 }
}
writeLines(capture.output(sessionInfo()),'pathways/R_session.txt');cat('PATHWAY_RUN_COMPLETE\n')
