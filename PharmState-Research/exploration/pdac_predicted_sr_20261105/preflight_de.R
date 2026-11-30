suppressPackageStartupMessages({library(edgeR);library(matrixStats);library(jsonlite)})
dir.create('qc',showWarnings=FALSE)
catalog <- read.csv('contrast_catalog.csv',check.names=FALSE)
main <- catalog[catalog$family=='primary_U25',]
qc <- list()
pdf('qc/main_six_PCA.pdf',width=12,height=8)
par(mfrow=c(2,3),mar=c(4,4,3,1))
for (j in seq_len(nrow(main))) {
 c <- main[j,];id <- c$contrast_id
 if (c$status!='ready_for_preflight') {plot.new();title(paste(c$drug,'NOT TESTED'));next}
 counts <- as.matrix(read.csv(gzfile(file.path('pseudobulk',paste0(id,'.counts.csv.gz'))),row.names=1,check.names=FALSE))
 meta <- read.csv(file.path('pseudobulk',paste0(id,'.samples.csv')),check.names=FALSE)
 stopifnot(identical(colnames(counts),meta$sample_id),all(counts>=0),all(counts==floor(counts)),all(colSums(counts)>0),all(meta$n_cells>=100))
 meta$PDO <- factor(meta$pdo_id);meta$group <- factor(meta$group,levels=c('pred_R','pred_S'))
 design <- model.matrix(~PDO+group,meta);stopifnot(qr(design)$rank==ncol(design))
 y <- DGEList(counts);keep <- filterByExpr(y,design=design);y <- calcNormFactors(y[keep,,keep.lib.sizes=FALSE]);lc <- cpm(y,log=TRUE,prior.count=2)
 k <- head(order(rowVars(lc),decreasing=TRUE),1000);pca <- prcomp(t(lc[k,,drop=FALSE]));frac <- 100*pca$sdev^2/sum(pca$sdev^2)
 col <- ifelse(meta$group=='pred_S','#0072B2','#D55E00');plot(pca$x[,1:2],col=col,pch=ifelse(meta$group=='pred_S',16,17),main=c$drug,xlab=sprintf('PC1 %.1f%%',frac[1]),ylab=sprintf('PC2 %.1f%%',frac[2]))
 for (pdo in levels(meta$PDO)) {idx <- which(meta$PDO==pdo);lines(pca$x[idx,1],pca$x[idx,2],col='#AAAAAA')}
 text(pca$x[,1],pca$x[,2],labels=meta$pdo_id,pos=3,cex=.55)
 if(j==1)legend('bottomright',legend=c('predicted S','predicted R'),col=c('#0072B2','#D55E00'),pch=c(16,17),cex=.7,bty='n')
 qc[[id]] <- data.frame(contrast_id=id,drug=c$drug,pdo_id=meta$pdo_id,group=as.character(meta$group),n_cells=meta$n_cells,raw_library=colSums(counts),detected_genes=colSums(counts>0),TMM_factor=y$samples$norm.factors,PC1=pca$x[,1],PC2=pca$x[,2])
}
dev.off()
out <- do.call(rbind,qc);write.csv(out,'qc/main_sample_QC.csv',row.names=FALSE)
png('qc/main_six_library_sizes.png',width=2400,height=1400,res=200)
par(mfrow=c(2,3),mar=c(7,4,3,1))
for (drug in unique(out$drug)) {a<-out[out$drug==drug,];barplot(a$raw_library/1e6,names.arg=paste(a$pdo_id,ifelse(a$group=='pred_S','S','R'),sep=':'),las=2,col=ifelse(a$group=='pred_S','#0072B2','#D55E00'),cex.names=.6,ylab='Pseudobulk library (million UMI)',main=drug)}
dev.off()
write_json(list(status='NUMERICAL_PREFLIGHT_PASS_VISUAL_REVIEW_PENDING',n_main_contrasts=nrow(main),all_integer_counts=TRUE,positive_libraries=TRUE,metadata_order_exact=TRUE,paired_design_full_rank=TRUE,failed_or_swapped_libraries_not_inferred_from_PCA_alone=TRUE), 'qc/preflight.json',auto_unbox=TRUE,pretty=TRUE)
