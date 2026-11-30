suppressPackageStartupMessages(library(ggplot2))
dir.create('figures',showWarnings=FALSE)
ds<-c('Krieger2021_PDAC','GSE173278','GSE141946','GSE202263','GSE185214','GSE297148')
short<-c('PDAC pilot\ncells','GBM173 PDE\ncells','GBM141 GBO\ncells','HGSC PDO\ncells','GBM185 GBO\nnew cells','PAAD297 PDO\nnew nuclei')
drugmap<-c('sig-21304'='Erlotinib (CTRP)','sig-20898'='Irinotecan (GDSC)','sig-21426'='Oxaliplatin (CTRP)')
methodmap<-c('ucell_signed'='UCell signed','bcs'='Beyondcell')
a<-read.csv('tables/plot_R3_donor_points.csv',stringsAsFactors=FALSE)
n<-read.csv('tables/plot_R3_denominators.csv',stringsAsFactors=FALSE)
stopifnot(nrow(a)==228,nrow(n)==36)
for (s in c('a','n')){
 d<-get(s);d$x<-match(d$dataset_id,ds);d$drug<-factor(unname(drugmap[d$signature_id]),levels=unname(drugmap));d$method_label<-factor(unname(methodmap[d$method]),levels=unname(methodmap));assign(s,d)
}
a$plot_x<-a$x+a$jitter;a$study_set<-ifelse(a$study_origin=='prior','Prior studies','New donor studies')
n$label<-paste0(n$n_estimable,'/',n$n_planned,ifelse(n$n_hold>0,paste0(' H',n$n_hold),''))
r3<-ggplot(a[!is.na(a$donor_effect),],aes(x=plot_x,y=donor_effect,color=study_set))+
 geom_hline(yintercept=0,color='#999999',linewidth=.35)+geom_point(size=1.65,alpha=.88)+
 geom_text(data=n,aes(x=x,y=.305,label=label),inherit.aes=FALSE,size=2.8,color='#222222')+
 facet_grid(drug~method_label)+scale_x_continuous(breaks=1:6,labels=short,limits=c(.55,6.45))+
 scale_y_continuous(limits=c(-.46,.33),breaks=c(-.4,-.2,0,.2))+
 scale_color_manual(values=c('Prior studies'='#356A92','New donor studies'='#B86630'))+
 labs(title='R3. Cycle association within individual donors',subtitle='Depth-conditioned M1; labels show estimable/planned donors and H = HOLD',x=NULL,y='Cycle expression S - R (donor effect)',color=NULL)+
 theme_bw(base_size=10)+theme(legend.position='bottom',axis.text.x=element_text(size=7.5),panel.grid.minor=element_blank(),strip.text=element_text(face='bold'))
ggsave('figures/Fig_R3_cycle_donors.pdf',r3,device=grDevices::cairo_pdf,width=11.5,height=8,limitsize=FALSE)

b<-read.csv('tables/plot_R4_full_donors.csv',stringsAsFactors=FALSE,check.names=FALSE)
stopifnot(nrow(b)==32)
b$study<-factor(ifelse(b$dataset_id=='Krieger2021_PDAC','Krieger PDAC pilot: cells','GSE297148 PAAD: nuclei'),levels=c('Krieger PDAC pilot: cells','GSE297148 PAAD: nuclei'))
b$method_label<-factor(unname(methodmap[b$method]),levels=unname(methodmap))
b$donor<-b$unit_id
b$donor<-sub('GSE297148_HCM_','',b$donor,fixed=TRUE);b$donor<-sub('_C25','',b$donor,fixed=TRUE)
donor_levels<-c(paste0('p',c('003','018','019','022','026','027','032','039','047','048','089','100')),'BROD_0110','CSHL_0073','CSHL_0078','CSHL_0089')
b$donor<-factor(b$donor,levels=rev(donor_levels))
b$hold<-ifelse(b$fit_status=='HOLD_PRIOR_SUPPORT','HS',ifelse(b$fit_status=='HOLD_PRIOR_ZERO_EVENT','H0',''))
observed<-rbind(transform(b,group='predicted S',fraction=fraction_S),transform(b,group='predicted R',fraction=fraction_R))
observed$group<-factor(observed$group,levels=c('predicted S','predicted R'))
r4a<-ggplot(b,aes(y=donor))+
 geom_segment(data=b[!is.na(b$fraction_S),],aes(x=100*fraction_S,xend=100*fraction_R,yend=donor),color='#aaa9a5',linewidth=.45)+
 geom_point(data=observed[!is.na(observed$fraction),],aes(x=100*fraction,color=group,shape=group),size=2.3)+
 geom_text(data=b[b$hold!='',],aes(x=28,y=donor,label=hold),color='#8B2E21',size=3.1)+
 facet_grid(study~method_label,scales='free_y',space='free_y')+
 scale_color_manual(values=c('predicted S'='#D37535','predicted R'='#347AA3'))+scale_shape_manual(values=c('predicted S'=16,'predicted R'=17))+
 scale_x_continuous(limits=c(0,30),breaks=c(0,10,20,30))+
 labs(title='R4A. Observed same-cell triple-low percentages',subtitle='Full fixed sets; each row is one donor; HS = insufficient common support; H0 = zero events in one group',x='Observed percentage within each predicted group',y=NULL,color=NULL,shape=NULL)+
 theme_bw(base_size=10)+theme(legend.position='bottom',panel.grid.minor=element_blank(),strip.text=element_text(face='bold'))
ggsave('figures/Fig_R4A_observed_donors.pdf',r4a,device=grDevices::cairo_pdf,width=10.5,height=9,limitsize=FALSE)

modeldata<-rbind(transform(b,kind='Observed difference',effect=100*raw_S_minus_R),transform(b,kind='Previous linear M2',effect=100*conditional_M2),transform(b,kind='New standardized logit',effect=100*standardized_difference))
modeldata$kind<-factor(modeldata$kind,levels=c('Observed difference','Previous linear M2','New standardized logit'))
r4b<-ggplot(modeldata[!is.na(modeldata$effect),],aes(x=effect,y=donor,color=kind,shape=kind))+
 geom_vline(xintercept=0,color='#999999',linewidth=.4)+geom_point(position=position_dodge(width=.6),size=2)+
 geom_text(data=b[b$hold!='',],aes(x=-4,y=donor,label=hold),inherit.aes=FALSE,color='#8B2E21',size=3.1)+
 facet_grid(study~method_label,scales='free_y',space='free_y')+
 scale_color_manual(values=c('Observed difference'='#555555','Previous linear M2'='#377DA5','New standardized logit'='#C16028'))+
 scale_shape_manual(values=c('Observed difference'=16,'Previous linear M2'=17,'New standardized logit'=15))+
 scale_x_continuous(limits=c(-5,30),breaks=c(0,10,20,30))+
 labs(title='R4B. Donor-matched observed and model contrasts',subtitle='Full fixed sets; the three marks use the same support when both models are estimable',x='S - R difference (percentage points)',y=NULL,color=NULL,shape=NULL)+
 theme_bw(base_size=10)+theme(legend.position='bottom',panel.grid.minor=element_blank(),strip.text=element_text(face='bold'))
ggsave('figures/Fig_R4B_model_comparison.pdf',r4b,device=grDevices::cairo_pdf,width=11.5,height=9,limitsize=FALSE)
cat('FIGURES_COMPLETED\n')

# Additional PNG previews of the exact same three ggplot objects; no new statistics.
ggsave('figures/Fig_R3_cycle_donors.png',r3,width=11.5,height=8,dpi=150,bg='white',device=grDevices::png,type='cairo',limitsize=FALSE)
ggsave('figures/Fig_R4A_observed_donors.png',r4a,width=10.5,height=9,dpi=150,bg='white',device=grDevices::png,type='cairo',limitsize=FALSE)
ggsave('figures/Fig_R4B_model_comparison.png',r4b,width=11.5,height=9,dpi=150,bg='white',device=grDevices::png,type='cairo',limitsize=FALSE)
cat('R_VERSION ',R.version.string,' GGPLOT2 ',as.character(packageVersion('ggplot2')),'\n')
