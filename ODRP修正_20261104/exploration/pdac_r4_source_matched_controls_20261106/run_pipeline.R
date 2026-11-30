suppressPackageStartupMessages({library(edgeR);library(limma);library(matrixStats);library(jsonlite);library(fgsea);library(digest)})
args<-commandArgs(TRUE);worker<-as.integer(args[1]);nworkers<-as.integer(args[2]);phase<-args[3]
cat0<-read.csv('contrast_catalog.csv',check.names=FALSE);pdos<-read.csv('assets/PDO_metadata.csv');gene<-readLines('assets/genes.txt');groups<-read.csv('tables/group_summary.csv');gmt<-gmtPathways('assets/h.all.v2025.1.Hs.symbols.gmt');sigs<-fromJSON('assets/control_signatures.json',simplifyVector=FALSE);other9<-unlist(fromJSON('assets/other9_input_genes.json'))
own<-setNames(lapply(sigs,function(s)unique(c(unlist(s$up),unlist(s$down)))),vapply(sigs,function(s)paste(s$pair_id,s$study,sep='__'),character(1)))
input_pairs<-lapply(split(sigs,vapply(sigs,function(s)s$pair_id,character(1))),function(ss)unique(c(other9,unlist(lapply(ss,function(s)c(s$up,s$down))))))
freeze<-fromJSON('protocol_freeze.json');stopifnot(digest('protocol.json',algo='sha256',file=TRUE)==freeze$sha256)
codehash<-digest('run_pipeline.R',algo='sha256',file=TRUE);protocolhash<-freeze$sha256;budget<-fromJSON('execution_start.json')
extension<-if(file.exists('resource_extension.json'))fromJSON('resource_extension.json') else NULL
budget_hours<-if(is.null(extension))4 else extension$new_wall_clock_hours
compatible_codehash<-if(is.null(extension))codehash else c(codehash,extension$original_pipeline_sha256)
cat0$analysis_id<-cat0$contrast_id;cat0$omit_PDO<-''
if(phase=='calibration'){jobs<-cat0[cat0$family=='real'|cat0$replicate<=2,]}else{
 loo<-do.call(rbind,lapply(pdos$pdo_id,function(p){z<-cat0[cat0$family=='real',];z$omit_PDO<-p;z$analysis_id<-paste0(z$analysis_id,'__omit_',p);z}))
 jobs<-rbind(cat0[cat0$family=='real',],loo,cat0[cat0$family!='real',])
}
for(j in seq_len(nrow(jobs))){
 if((j-1L)%%nworkers!=worker-1L)next
 a<-jobs[j,];id<-a$analysis_id;out<-file.path('runs',id);dir.create(out,showWarnings=FALSE);receipt<-file.path(out,'receipt.json')
 if(file.exists(receipt)){r<-fromJSON(receipt);stopifnot(r$protocol_sha256==protocolhash,r$code_sha256%in%compatible_codehash);cat('REUSE',id,'\n');next}
 if(as.numeric(Sys.time())-budget$epoch>budget_hours*3600){cat('BUDGET_STOP',id,'\n');quit(status=75)}
 t0<-proc.time()[3]
 tryCatch({
 counts<-matrix(readBin(file.path('pseudobulk',paste0(a$contrast_id,'.counts.bin')),'integer',n=length(gene)*24,size=4,endian='little'),nrow=length(gene),dimnames=list(gene,NULL))
 stopifnot(ncol(counts)==24,all(counts>=0),all(is.finite(counts)))
 gr<-groups[groups$contrast_id==a$contrast_id,];gr<-gr[match(pdos$pdo_id,gr$pdo_id),];stopifnot(nrow(gr)==12)
 eligible<-which(gr$status=='groupable' & gr$n_R>=100 & gr$n_S>=100 & pdos$pdo_id!=a$omit_PDO)
 if(length(eligible)<6){write_json(list(status='NOT_TESTED_INSUFFICIENT_PAIRS',n_PDO=length(eligible),protocol_sha256=protocolhash,code_sha256=codehash),receipt,auto_unbox=TRUE,pretty=TRUE);next}
 cols<-as.vector(rbind(2*eligible-1,2*eligible));counts<-counts[,cols,drop=FALSE]
 meta<-data.frame(PDO=factor(rep(pdos$pdo_id[eligible],each=2)),group=factor(rep(c('pred_R','pred_S'),length(eligible)),levels=c('pred_R','pred_S')))
 colnames(counts)<-paste(meta$PDO,meta$group,sep='__');design<-model.matrix(~PDO+group,meta);stopifnot(qr(design)$rank==ncol(design),all(colSums(counts)>0))
 if(a$family=='real' && a$omit_PDO==''){
  oldid<-paste0('paclitaxel__',a$method,'__q25__',a$signature_id,'__culture');oldpath<-file.path('../pdac_predicted_sr_20261105/pseudobulk',paste0(oldid,'.counts.csv.gz'));oldcounts<-as.matrix(read.csv(gzfile(oldpath),row.names=1,check.names=FALSE));stopifnot(identical(dim(oldcounts),dim(counts)),all(oldcounts==counts));rm(oldcounts)
 }
 y<-DGEList(counts);keep<-filterByExpr(y,design=design);y<-y[keep,,keep.lib.sizes=FALSE];y<-calcNormFactors(y);lc<-cpm(y,log=TRUE,prior.count=2)
 # Input/metadata diagnostics before fitting, with no outcome-based sample removal.
 qc<-data.frame(PDO=meta$PDO,group=meta$group,raw_library=colSums(counts),retained_library=y$samples$lib.size,TMM=y$samples$norm.factors,n_detected=colSums(counts>0));write.csv(qc,file.path(out,'sample_QC.csv'),row.names=FALSE)
 if(phase=='calibration'){
  pc<-prcomp(t(lc),center=TRUE,scale.=FALSE);write.csv(data.frame(qc,PC1=pc$x[,1],PC2=pc$x[,2]),file.path(out,'pre_fit_PCA.csv'),row.names=FALSE)
 }
 if(a$family=='real' && a$omit_PDO==''){
  tab<-read.csv(gzfile(file.path('../pdac_predicted_sr_20261105/DE',paste0(oldid,'.results.csv.gz'))));tab<-tab[match(rownames(y),tab$gene),c('gene','logFC','logCPM','F','PValue','FDR','rank_statistic')];stopifnot(identical(tab$gene,rownames(y)));disp<-NA_real_;reused<-TRUE
 }else{
  y<-estimateDisp(y,design,robust=TRUE);fit<-glmQLFit(y,design,robust=TRUE);test<-glmQLFTest(fit,coef=which(colnames(design)=='grouppred_S'));tab<-topTags(test,n=Inf,sort.by='none')$table;tab$gene<-rownames(tab);disp<-y$common.dispersion;reused<-FALSE
  bad<-tab$F<0
  if(any(bad) && any(tab$F[bad] < -1e-4 | tab$PValue[bad]<.999999))stop('Material negative F')
  tab$rank_statistic<-sign(tab$logFC)*sqrt(pmax(tab$F,0))
 }
 stopifnot(all(is.finite(tab$rank_statistic)),all(is.finite(tab$PValue)))
 delta<-vapply(levels(meta$PDO),function(p)lc[,meta$PDO==p&meta$group=='pred_S']-lc[,meta$PDO==p&meta$group=='pred_R'],numeric(nrow(lc)));rownames(delta)<-rownames(lc);n<-ncol(delta);mu<-rowMeans(delta);se<-rowSds(delta)/sqrt(n)
 tab$paired_mean_logCPM<-mu;tab$paired_t_CI95_low<-mu-qt(.975,n-1)*se;tab$paired_t_CI95_high<-mu+qt(.975,n-1)*se;tab$n_PDO<-n;tab$n_PDO_positive<-rowSums(delta>0);tab$n_PDO_detected_both<-rowSums(y$counts[,seq(1,2*n,2)]>0&y$counts[,seq(2,2*n,2)]>0)
 tab$own_input<-tab$gene%in%own[[paste(a$pair_id,a$study,sep='__')]];tab$pair_input_union<-tab$gene%in%input_pairs[[a$pair_id]]
 write.csv(tab,gzfile(file.path(out,'gene_results.csv.gz'),compression=3),row.names=FALSE)
 write.csv(data.frame(gene=gene[!keep],reason='filterByExpr'),gzfile(file.path(out,'filtered_genes.csv.gz'),compression=3),row.names=FALSE)
 if(a$family=='real')write.csv(data.frame(gene=rownames(delta),delta,check.names=FALSE),gzfile(file.path(out,'gene_PDO_differences.csv.gz'),compression=3),row.names=FALSE)
 targetrows<-list()
 for(mode in c('full','remove_input_union')){
  z<-if(mode=='full')tab else tab[!tab$pair_input_union,];z<-z[order(-z$rank_statistic,z$gene),];ranks<-setNames(z$rank_statistic,z$gene)
  set.seed(20261105);res<-as.data.frame(fgseaMultilevel(pathways=gmt,stats=ranks,minSize=15,maxSize=500,nPermSimple=10000,eps=0,nproc=1))
  res$leading_edge_n<-lengths(res$leadingEdge);res$leading_edge_own_input_n<-vapply(res$leadingEdge,function(g)sum(g%in%own[[paste(a$pair_id,a$study,sep='__')]]),integer(1));res$leading_edge_union_input_n<-vapply(res$leadingEdge,function(g)sum(g%in%input_pairs[[a$pair_id]]),integer(1));res$leadingEdge<-vapply(res$leadingEdge,paste,character(1),collapse=';');res$mode<-mode;res$analysis_id<-id;res$pair_id<-a$pair_id;res$family<-a$family;res$study<-a$study;res$method<-a$method;res$omit_PDO<-a$omit_PDO;res$n_PDO<-n;res$n_ranked_genes<-nrow(z)
  write.csv(res,file.path(out,paste0('pathways_',mode,'.csv')),row.names=FALSE)
  sizes<-vapply(gmt,function(g)sum(g%in%names(ranks)),integer(1));write.csv(data.frame(pathway=names(sizes),matched_size=sizes,status=ifelse(sizes>=15&sizes<=500,'TESTED','NOT_TESTED_COVERAGE')),file.path(out,paste0('coverage_',mode,'.csv')),row.names=FALSE)
  for(term in c('HALLMARK_E2F_TARGETS','HALLMARK_G2M_CHECKPOINT')){
   matched<-intersect(gmt[[term]],z$gene);ii<-match(matched,rownames(delta));v<-colMeans(delta[ii,,drop=FALSE]);targetrows[[paste(mode,term)]]<-data.frame(analysis_id=id,pair_id=a$pair_id,family=a$family,study=a$study,method=a$method,omit_PDO=a$omit_PDO,mode=mode,pathway=term,pdo_id=colnames(delta),n_matched_genes=length(matched),mean_gene_logCPM_S_minus_R=v)
  }
 }
 write.csv(do.call(rbind,targetrows),file.path(out,'target_PDO_effects.csv'),row.names=FALSE)
 r<-list(status='COMPLETE_EXPLORATORY',analysis_id=id,pair_id=a$pair_id,family=a$family,study=a$study,method=a$method,omit_PDO=a$omit_PDO,n_PDO=n,n_tested_genes=nrow(y),raw_count_sum=sum(counts),n_input_union_native=sum(gene%in%input_pairs[[a$pair_id]]),common_dispersion=disp,existing_real_DE_reused=reused,seconds=unname(proc.time()[3]-t0),protocol_sha256=protocolhash,code_sha256=codehash,edgeR=as.character(packageVersion('edgeR')),fgsea=as.character(packageVersion('fgsea')))
 write_json(r,receipt,auto_unbox=TRUE,pretty=TRUE);cat('COMPLETE',id,r$seconds,'sec','\n');flush.console()
 rm(counts,y,tab,lc,delta);gc(verbose=FALSE)
 },error=function(e){write_json(list(status='FAILED',analysis_id=id,message=conditionMessage(e),protocol_sha256=protocolhash,code_sha256=codehash),receipt,auto_unbox=TRUE,pretty=TRUE);cat('FAILED',id,conditionMessage(e),'\n');flush.console()})
}
writeLines(capture.output(sessionInfo()),file.path('logs',paste0('R_session_',phase,'_',worker,'.txt')))
cat('WORKER_PHASE_COMPLETE',phase,worker,'\n')
