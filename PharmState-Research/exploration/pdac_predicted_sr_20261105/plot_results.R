suppressPackageStartupMessages(library(ggplot2));theme_set(theme_bw(base_size=11)+theme(panel.grid.minor=element_blank(),legend.position='bottom'))
savefig<-function(p,name,w=12,h=8){ggsave(paste0('figures/',name,'.png'),p,device=grDevices::png,width=w,height=h,dpi=180,bg='white');ggsave(paste0('figures/',name,'.pdf'),p,width=w,height=h,bg='white')}
c<-read.csv('summaries/DE_gene_counts.csv');m<-c[c$family=='primary_U25',];a<-rbind(data.frame(drug=m$drug,category='In any scoring signature',n=m$n_pooled_FDR05_absLFC05-m$n_candidates_outside_all11),data.frame(drug=m$drug,category='Outside all 11 scoring signatures',n=m$n_candidates_outside_all11))
p<-ggplot(a,aes(drug,n,fill=category))+geom_col()+scale_fill_manual(values=c('#AAAAAA','#0072B2'))+labs(x=NULL,y='Number of genes',fill=NULL,title='Exploratory gene associations and scoring-input overlap',subtitle='Main UCell 25%: pooled BH across six drugs <0.05 and absolute log2 fold-change >=0.5')
savefig(p,'08_gene_association_counts',11,5)
ex<-read.csv('summaries/illustrative_candidate_genes.csv');catalog<-read.csv('DE/analysis_catalog.csv');pts<-list()
for(d in unique(ex$drug)){
 id<-catalog$analysis_id[catalog$family=='primary_U25' & catalog$drug==d];z<-read.csv(gzfile(file.path('DE',paste0(id,'.paired_effects.csv.gz'))),check.names=FALSE);z<-z[z$gene %in% ex$gene[ex$drug==d],]
 for(pdo in setdiff(names(z),'gene'))pts[[paste(d,pdo)]]<-data.frame(drug=d,gene=z$gene,pdo_id=pdo,effect=z[[pdo]])
}
if(nrow(ex)){
 pts<-do.call(rbind,pts);p<-ggplot(pts,aes(effect,gene))+geom_vline(xintercept=0,color='grey65')+geom_point(position=position_jitter(width=0,height=.14,seed=20261105),alpha=.45,color='#0072B2',size=1.6)+geom_segment(data=ex,aes(x=paired_t_CI95_low,xend=paired_t_CI95_high,yend=gene),linewidth=.8)+geom_point(data=ex,aes(x=paired_mean_logCPM_difference),shape=18,size=3)+facet_wrap(~drug,scales='free_y',ncol=2)+labs(x='Paired TMM-logCPM difference (predicted S minus R)',y=NULL,title='Illustrative genes outside all 11 scoring signatures',subtitle='Up to 3 lowest-FDR candidates/drug with direction retained in BCS25/U20/U30; dots are PDOs; intervals are paired-t 95% CI')
 savefig(p,'09_candidate_patient_effects',14,10)
}
v<-read.csv('summaries/main_pathways.csv');allterms<-vapply(strsplit(readLines('assets/h.all.v2025.1.Hs.symbols.gmt'),'\t'),function(x)x[1],character(1));grid<-expand.grid(drug=unique(v$drug),pathway=allterms,mode=unique(v$mode));v<-merge(grid,v,by=c('drug','pathway','mode'),all.x=TRUE);v$pathway<-sub('HALLMARK_','',v$pathway);v$pathway<-factor(v$pathway,levels=rev(sort(unique(v$pathway))));lim<-max(abs(v$NES),na.rm=TRUE)
p<-ggplot(v,aes(drug,pathway,fill=NES))+geom_tile(color='white',linewidth=.1)+geom_point(data=v[!is.na(v$pooled_family_FDR)&v$pooled_family_FDR<.05,],size=.7)+facet_wrap(~mode)+scale_fill_gradient2(low='#2166AC',mid='white',high='#B2182B',limits=c(-lim,lim),na.value='grey80')+theme(axis.text.x=element_text(angle=50,hjust=1),axis.text.y=element_text(size=8))+labs(x=NULL,y=NULL,title='All Hallmark pathways: full versus removed scoring inputs',subtitle='Dots: pooled BH <0.05 across six main drugs, separately per universe; NES describes ranking enrichment, not causal pathway activity')
savefig(p,'10_all_Hallmark_pathways',14,14)
v<-read.csv('summaries/contrast_vs_main_concordance.csv');v$reference<-v$family;alt<-grepl('alternative_source',v$family);v$reference[alt]<-paste0(v$family[alt],'_',sub('.*__(sig-[0-9]+)__.*','\\1',v$analysis_id[alt]));v$reference<-sub('primary_source_','',v$reference);v$reference<-sub('within_state_','state_',v$reference);v$reference<-sub('technical_mean_','adjust_',v$reference)
p<-ggplot(v,aes(drug,reference,fill=logFC_Spearman))+geom_tile(color='white')+geom_text(aes(label=sprintf('%.2f',logFC_Spearman)),size=3)+scale_fill_gradient2(low='#2166AC',mid='white',high='#B2182B',limits=c(-1,1),na.value='grey80')+theme(axis.text.x=element_text(angle=45,hjust=1))+labs(x=NULL,y=NULL,title='Gene-effect agreement with main UCell25 contrasts',subtitle='Spearman across commonly tested genes; blanks are not available/applicable and are not zero',fill='rho')
savefig(p,'11_gene_effect_robustness',13,10)
cat('RESULT_FIGURES_COMPLETE\n')
