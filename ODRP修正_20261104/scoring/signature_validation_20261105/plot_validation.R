dir.create('figures',showWarnings=FALSE)
d <- read.csv('correlations_primary_signatures.csv',check.names=FALSE)
d <- d[d$endpoint=='proliferation_inhibition_AUC',]
drugs <- c('5-fu','erlotinib','gemcitabine','irinotecan','oxaliplatin','paclitaxel')
labels <- c('5-FU','Erlotinib','Gemcitabine','Irinotecan','Oxaliplatin','Paclitaxel')
colors <- c(ucell_signed='#0072B2',bcs='#D55E00')
draw_forest <- function(){
 par(mar=c(4.5,8,4,2),mgp=c(2.7,.7,0),las=1)
 plot(NA,xlim=c(-1,1),ylim=c(.5,6.8),xlab='Spearman correlation with proliferation-inhibition AUC',ylab='',yaxt='n',main='Drug-response validation: 12 PDOs per drug',cex.main=1.1)
 axis(2,at=6:1,labels=labels,tick=FALSE);abline(v=0,lty=2,col='#777777')
 for (method in names(colors)) for(j in seq_along(drugs)){
  a <- d[d$method==method & d$drug==drugs[j],];y <- 7-j+ifelse(method=='ucell_signed',.13,-.13)
  segments(a$ci95_low,y,a$ci95_high,y,col=colors[method],lwd=2)
  points(a$spearman_rho,y,pch=ifelse(method=='ucell_signed',16,17),col=colors[method],cex=1.1)
 }
 legend('topright',legend=c('UCell signed contrast','Beyondcell formula'),col=colors,pch=c(16,17),bty='n',cex=.9)
 mtext('Intervals: paired PDO bootstrap, 95%; fixed signatures and scores. Six drugs share the same 12 PDOs.',side=1,line=3.5,cex=.74)
}
pdf('figures/drug_correlations.pdf',width=10,height=7);draw_forest();dev.off()
png('figures/drug_correlations.png',width=3000,height=2100,res=300);draw_forest();dev.off()

raw <- read.csv('figure_source_72_pairs.csv',check.names=FALSE)
draw_scatter <- function(){
 suppressPackageStartupMessages({library(ggplot2);library(ggrepel)})
 raw$drug <- factor(raw$drug,levels=drugs)
 facet_labels <- setNames(vapply(seq_along(drugs),function(j){
   stat <- d[d$method=='ucell_signed' & d$drug==drugs[j],]
   sprintf('%s | rho = %.2f',labels[j],stat$spearman_rho)
 },character(1)),drugs)
 chart <- ggplot(raw,aes(x=ucell_signed,y=proliferation_inhibition_AUC))+
  geom_hline(yintercept=0,linetype=3,color='#AAAAAA')+
  geom_point(color=colors[1],size=2)+
  geom_text_repel(aes(label=pdo_id),seed=20261105,max.overlaps=Inf,
    box.padding=.5,point.padding=.25,min.segment.length=0,size=3,
    segment.color='#777777',segment.size=.25)+
  facet_wrap(~drug,ncol=3,scales='free_x',labeller=as_labeller(facet_labels))+
  scale_x_continuous(expand=expansion(mult=c(.16,.16)))+
  scale_y_continuous(expand=expansion(mult=c(.12,.12)))+
  labs(title='All 72 PDO-drug observations; no outlier exclusions or sensitivity/resistance cutoffs',
    x='Median UCell signed contrast',y='Proliferation-inhibition AUC',
    caption='Score x-axis ranges differ by drug; higher measured AUC means stronger inhibition. Each panel has 12 PDOs.')+
  theme_bw(base_size=12)+theme(panel.grid.minor=element_blank(),
    panel.grid.major=element_blank(),strip.background=element_blank(),
    strip.text=element_text(face='bold'),plot.title=element_text(size=14),
    plot.caption=element_text(hjust=0,size=10),plot.margin=margin(12,12,12,12))
 print(chart)
}
pdf('figures/primary_scatter.pdf',width=14,height=9);draw_scatter();dev.off()
png('figures/primary_scatter.png',width=4200,height=2700,res=300);draw_scatter();dev.off()
writeLines(c('drug_correlations: two methods, six drugs, all 12 PDOs; Spearman point estimates and conditional paired-PDO bootstrap 95% intervals. No individual cell is treated as an independent sample.','primary_scatter: all 72 measured PDO-drug pairs, original AUC values including negative values; no smoothing or fitted prediction curve; all PDO labels retained. Labels repelled with fixed seed; point coordinates unchanged.','Destination: internal scientific review, not a journal-specific compliant final submission.','R base forest and ggplot2/ggrepel scatter; 300 DPI PNG and vector PDF; underlying data in correlations_primary_signatures.csv and figure_source_72_pairs.csv.'),'figures/figure_notes.txt')
