suppressPackageStartupMessages({library(edgeR);library(limma);library(matrixStats);library(jsonlite)})
dir.create('DE',showWarnings=FALSE)
args<-commandArgs(trailingOnly=TRUE);worker<-if(length(args))as.integer(args[1]) else 1L;nworkers<-if(length(args)>1)as.integer(args[2]) else 1L
catalog <- read.csv('contrast_catalog.csv',check.names=FALSE)
sigs <- fromJSON('assets/drug_signatures.json',simplifyVector=FALSE)
own <- setNames(lapply(sigs,function(s) unique(c(unlist(s$up),unlist(s$down)))),vapply(sigs,function(s)s$signature_id,character(1)))
all_input <- unique(unlist(own));programs <- fromJSON('assets/state_programs.json');state_input <- unique(unlist(programs));markers <- fromJSON('assets/lineage_markers.json',simplifyVector=FALSE);lineage_input <- unique(unlist(lapply(markers,function(x) unlist(x$genes))))
jobs <- catalog
jobs$model_covariate <- '';jobs$analysis_id <- jobs$contrast_id
main <- catalog[catalog$family=='primary_U25',]
for (cov in c('mean_log_UMI','mean_n_genes','mean_cycle_program')) {
 extra <- main;extra$model_covariate <- cov;extra$analysis_id <- paste0(extra$contrast_id,'__adjust_',cov);extra$family <- paste0('technical_',cov);jobs <- rbind(jobs,extra)
}
if(worker==1L)write.csv(jobs,'DE/analysis_catalog.csv',row.names=FALSE)
summary <- list()
for (j in seq_len(nrow(jobs))) {
 if((j-1L) %% nworkers != worker-1L)next
 a <- jobs[j,];id <- a$analysis_id;receipt <- file.path('DE',paste0(id,'.receipt.json'))
 if (file.exists(receipt)) {summary[[id]]<-fromJSON(receipt);cat('REUSE',id,'\n');next}
 if (a$status!='ready_for_preflight') {
  r<-list(analysis_id=id,contrast_id=a$contrast_id,drug=a$drug,family=a$family,status='NOT_TESTED_INSUFFICIENT_PDO_PAIRS',n_pairs=a$n_complete_PDO_pairs)
  write_json(r,file.path('DE',paste0(id,'.not_tested.json')),pretty=TRUE,auto_unbox=TRUE);summary[[id]]<-r;next
 }
 counts <- as.matrix(read.csv(gzfile(file.path('pseudobulk',paste0(a$contrast_id,'.counts.csv.gz'))),row.names=1,check.names=FALSE))
 meta <- read.csv(file.path('pseudobulk',paste0(a$contrast_id,'.samples.csv')),check.names=FALSE)
 stopifnot(identical(colnames(counts),meta$sample_id),all(counts>=0),all(counts==floor(counts)),all(colSums(counts)>0))
 meta$PDO<-factor(meta$pdo_id);meta$group<-factor(meta$group,levels=c('pred_R','pred_S'));base<-model.matrix(~PDO+group,meta)
 if(a$model_covariate!='') {
  z<-meta[[a$model_covariate]];meta$covariate<-(z-mean(z))/sd(z);design<-model.matrix(~PDO+group+covariate,meta)
 } else design<-base
 if (any(!is.finite(design)) || qr(design)$rank<ncol(design) || kappa(design)>1e8) {
  r<-list(analysis_id=id,contrast_id=a$contrast_id,drug=a$drug,family=a$family,status='NOT_TESTED_NON_IDENTIFIABLE_DESIGN',n_pairs=a$n_complete_PDO_pairs)
  write_json(r,file.path('DE',paste0(id,'.not_tested.json')),pretty=TRUE,auto_unbox=TRUE);summary[[id]]<-r;next
 }
 y<-DGEList(counts);keep<-filterByExpr(y,design=design)
 write.csv(data.frame(gene=rownames(counts)[!keep],reason='filterByExpr_low_expression'),gzfile(file.path('DE',paste0(id,'.not_tested_genes.csv.gz'))),row.names=FALSE)
 y<-y[keep,,keep.lib.sizes=FALSE];y<-calcNormFactors(y)
 cat('FITTING',id,'genes',nrow(y),'\n');flush.console()
 y<-estimateDisp(y,design,robust=TRUE);fit<-glmQLFit(y,design,robust=TRUE);test<-glmQLFTest(fit,coef=which(colnames(design)=='grouppred_S'))
 tab<-topTags(test,n=Inf,sort.by='none')$table;tab$gene<-rownames(tab)
 lc<-cpm(y,log=TRUE,prior.count=2)
 deltas<-vapply(levels(meta$PDO),function(pdo) lc[,meta$PDO==pdo & meta$group=='pred_S']-lc[,meta$PDO==pdo & meta$group=='pred_R'],numeric(nrow(lc)))
 n<-ncol(deltas);mu<-rowMeans(deltas);se<-rowSds(deltas)/sqrt(n);loo<-(rowSums(deltas)-deltas)/(n-1)
 tab$paired_mean_logCPM_difference<-mu;tab$paired_t_CI95_low<-mu-qt(.975,n-1)*se;tab$paired_t_CI95_high<-mu+qt(.975,n-1)*se
 tab$n_PDO<-n;tab$n_PDO_positive<-rowSums(deltas>0);tab$leave_one_PDO_mean_min<-rowMins(loo);tab$leave_one_PDO_mean_max<-rowMaxs(loo)
 tab$own_drug_signature_input<-tab$gene %in% own[[a$signature_id]];tab$any11_drug_signature_input<-tab$gene %in% all_input
 tab$state_program_input<-tab$gene %in% state_input;tab$lineage_marker_input<-tab$gene %in% lineage_input
 if(any(tab$F<0)) {
  write.csv(tab[tab$F<0,c('gene','logFC','F','PValue')],file.path('DE',paste0(id,'.negative_F_numerics.csv')),row.names=FALSE)
  cat('NEGATIVE_F_NUMERICS',id,'n=',sum(tab$F<0),'min=',min(tab$F),'\n');flush.console()
  bad<-tab$F<0
  if(any(tab$F[bad] < -1e-4 | tab$PValue[bad]<.999999))stop('Materially negative F statistic: investigate model before continuing')
 }
 tab$rank_statistic<-sign(tab$logFC)*sqrt(pmax(tab$F,0))
 stopifnot(all(is.finite(tab$logFC)),all(is.finite(tab$rank_statistic)),all(tab$PValue>=0 & tab$PValue<=1))
 write.csv(tab,gzfile(file.path('DE',paste0(id,'.results.csv.gz'))),row.names=FALSE)
 if(a$family=='primary_U25') {
  write.csv(data.frame(gene=rownames(deltas),deltas,check.names=FALSE),gzfile(file.path('DE',paste0(id,'.paired_effects.csv.gz'))),row.names=FALSE)
  saveRDS(list(design=design,samples=y$samples,common_dispersion=y$common.dispersion,df_residual=fit$df.residual,df_prior=fit$df.prior),file.path('DE',paste0(id,'.fit_diagnostics.rds')))
 }
 r<-list(analysis_id=id,contrast_id=a$contrast_id,drug=a$drug,family=a$family,status='TESTED_EXPLORATORY',n_pairs=n,n_genes_tested=nrow(tab),n_genes_filtered=sum(!keep),n_within_FDR05=sum(tab$FDR<.05),n_within_FDR05_absLFC05=sum(tab$FDR<.05 & abs(tab$logFC)>=.5),n_own_input=sum(tab$own_drug_signature_input),design=paste(colnames(design),collapse=' + '),model_covariate=a$model_covariate,edgeR_version=as.character(packageVersion('edgeR')))
 write_json(r,receipt,auto_unbox=TRUE,pretty=TRUE);summary[[id]]<-r
 cat(j,'/',nrow(jobs),id,'TESTED',nrow(tab),'genes',n,'pairs\n');flush.console()
 rm(counts,y,fit,test,tab,lc,deltas,loo);gc(verbose=FALSE)
}
write_json(summary,paste0('DE/run_summary_worker',worker,'.json'),pretty=TRUE,auto_unbox=TRUE)
writeLines(capture.output(sessionInfo()),paste0('DE/R_session_worker',worker,'.txt'))
cat('ALL_DE_COMPLETE\n')
