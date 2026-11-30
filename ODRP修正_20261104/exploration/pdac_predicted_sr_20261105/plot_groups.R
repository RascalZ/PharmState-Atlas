suppressPackageStartupMessages(library(ggplot2));dir.create('figures',showWarnings=FALSE)
theme_set(theme_bw(base_size=11)+theme(panel.grid.minor=element_blank(),strip.background=element_rect(fill='#EFEFEF'),legend.position='bottom'))
savefig<-function(p,name,w=12,h=8){ggsave(paste0('figures/',name,'.png'),p,device=grDevices::png,width=w,height=h,dpi=180,bg='white');ggsave(paste0('figures/',name,'.pdf'),p,width=w,height=h,bg='white')}
prim<-read.csv('contrast_catalog.csv');ids<-unique(prim$signature_id[prim$primary_signature %in% c('True','TRUE')])
g<-read.csv('grouping_stability.csv');g<-g[g$kind=='method' & g$signature_id %in% ids,]
a<-do.call(rbind,lapply(c('rho','S_jaccard','R_jaccard'),function(m)data.frame(g[c('pdo_id','drug')],metric=m,value=g[[m]])))
p<-ggplot(a,aes(drug,value))+geom_hline(yintercept=0,color='grey70')+geom_boxplot(outlier.shape=NA,width=.6,fill='#E6F0F5')+geom_point(position=position_jitter(width=.12,height=0,seed=20261105),size=1.7)+facet_wrap(~metric,ncol=1)+coord_cartesian(ylim=c(-.05,1))+labs(x=NULL,y='Within-PDO agreement',title='UCell / Beyondcell: primary signatures, 25% tails',subtitle='Each dot is one PDO; same signature input is not independent drug-response validation')
savefig(p,'01_method_agreement',11,9)
x<-read.csv('summaries/cross_drug_overlap_summary.csv');y<-x;y$drug_A<-x$drug_B;y$drug_B<-x$drug_A;y$group_A<-x$group_B;y$group_B<-x$group_A;x<-rbind(x,y);x$comparison<-paste(x$group_A,x$group_B,sep=' / ')
p<-ggplot(x,aes(drug_A,drug_B,fill=median))+geom_tile(color='white')+geom_text(aes(label=sprintf('%.2f',median)),size=2.7)+facet_grid(method~comparison)+scale_fill_gradient(low='white',high='#2166AC',limits=c(0,1),na.value='grey80')+coord_equal()+theme(axis.text.x=element_text(angle=60,hjust=1))+labs(x=NULL,y=NULL,title='Cross-drug predicted-group overlap',subtitle='Median Jaccard across 12 PDOs; pairwise common score-eligible cells; blank diagonal is not tested',fill='Median\nJaccard')
savefig(p,'02_cross_drug_overlap',16,8)
v<-read.csv('summaries/patient_paired_effects.csv');s<-read.csv('summaries/patient_effect_statistics.csv');cols<-c(ucell_signed='#0072B2',bcs='#D55E00')
for(kind in c('program','relative_state')){
 b<-v[v$kind==kind,];k<-s[s$kind==kind,]
 if(kind=='program'){b<-b[!b$feature %in% c('n_counts','n_genes'),];k<-k[!k$feature %in% c('n_counts','n_genes'),]}
 b$feature<-sub('relative_state:','',b$feature);k$feature<-sub('relative_state:','',k$feature)
 p<-ggplot(b,aes(method,S_minus_R,color=method))+geom_hline(yintercept=0,color='grey65')+geom_point(position=position_jitter(width=.15,height=0,seed=20261105),alpha=.55,size=1.2)+geom_errorbar(data=k,aes(y=mean_S_minus_R,ymin=bootstrap_CI95_low,ymax=bootstrap_CI95_high),width=.25,linewidth=.6)+geom_point(data=k,aes(y=mean_S_minus_R),size=2.1,shape=18)+facet_grid(feature~drug,scales='free_y')+scale_color_manual(values=cols)+theme(axis.text.x=element_text(angle=70,hjust=1),legend.position='none')+labs(x=NULL,y=if(kind=='program')'Mean expression score: S minus R' else 'Cell fraction: S minus R',title=if(kind=='program')'Patient-level expression-program differences' else 'Patient-level relative-state composition differences',subtitle='Dots: PDOs; diamond: mean paired effect; bars: 95% patient bootstrap CI; all comparisons exploratory')
 savefig(p,if(kind=='program')'03_patient_program_effects' else '04_patient_state_composition',17,10)
}
c<-read.csv('summaries/score_covariate_correlations.csv');c<-c[c$primary_signature %in% c('True','TRUE'),];m<-aggregate(rho~drug+method+feature,c,median)
p<-ggplot(m,aes(drug,feature,fill=rho))+geom_tile(color='white')+geom_text(aes(label=sprintf('%.2f',rho)),size=3.5)+facet_wrap(~method)+scale_fill_gradient2(low='#2166AC',mid='white',high='#B2182B',limits=c(-1,1))+theme(axis.text.x=element_text(angle=50,hjust=1))+labs(x=NULL,y=NULL,title='Score association with depth and expression programs',subtitle='Median within-PDO Spearman correlation; descriptive, not a test of causality',fill='rho')
savefig(p,'05_score_covariates',12,5)
a<-read.csv('summaries/annotation_counts.csv');a<-a[a$field=='lineage_evidence',]
p<-ggplot(a,aes(pdo_id,fraction,fill=category))+geom_col()+scale_y_continuous(labels=function(x)paste0(round(x*100),'%'))+labs(x='PDO',y='Cell fraction',fill='Marker support',title='Broad lineage evidence in PDO cultures',subtitle='All 46,693 cells retained; malignancy was not assessed')+theme(legend.position='right')
savefig(p,'06_lineage_evidence',13,5)
a<-read.csv('summaries/stability_summary.csv');a<-a[a$kind=='source',];a$label<-paste(a$drug,a$signature_id,a$comparison)
p<-ggplot(a,aes(rho_median,reorder(label,rho_median)))+geom_vline(xintercept=0,color='grey65')+geom_segment(aes(x=rho_min,xend=rho_max,yend=reorder(label,rho_median)),color='grey45')+geom_point(size=2.5,color='#0072B2')+scale_x_continuous(limits=c(-1,1))+labs(x='Within-PDO Spearman: median and full PDO range',y=NULL,title='Signature-source sensitivity: all alternative sources',subtitle='Primary source is unchanged; low or negative agreement is retained')
savefig(p,'07_signature_source_stability',13,7)
cat('GROUP_FIGURES_COMPLETE\n')
