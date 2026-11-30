# Render existing estimates only. No new fitting or testing.
dir.create('figures',showWarnings=FALSE)
read<-function(p)read.csv(p,check.names=FALSE,stringsAsFactors=FALSE,na.strings=c('','NA'))
old<-read('tables/prior_overview.csv');E<-read('tables/evidence.csv');D<-read('tables/donor_effects.csv');A<-read('tables/paired_summaries.csv');AD<-read('tables/paired_donors.csv');S<-read('tables/support_preflight.csv')
studies<-c('Krieger2021_PDAC','GSE173278','GSE141946','GSE202263','GSE120065');sn<-c('PDAC','GBM173','GBM141','HGSC','CRC')
drugs<-c('erlotinib','irinotecan','oxaliplatin','5-fu','gemcitabine','paclitaxel')
stopifnot(setequal(unique(old$drug),drugs))
sids<-c('sig-21304','sig-20898','sig-21426');pr<-c('cycle_program','EMT_program','hypoxia_program','apoptosis_program');pn<-c('Cycle','EMT-like','Hypoxia','Apoptosis');ms<-c('ucell_signed','bcs');mn<-c('UCell signed','Beyondcell')
palette<-colorRampPalette(c('#2166ac','#f7f7f7','#b35806'))(201);linecols<-c('#0072B2','#E69F00','#009E73')
png_start<-function(f,w,h)png(f,width=w,height=h,units='in',res=300,type='cairo',family='Arial')
pdf_start<-function(f,w,h)cairo_pdf(f,width=w,height=h,family='Arial',onefile=TRUE)
figure1<-function(){
 par(mar=c(4,10.2,5,1.5),oma=c(2.5,0,0,0),family='Arial',cex=.82)
 plot.new();plot.window(xlim=c(.5,11.5),ylim=c(.2,25.6),xaxs='i',yaxs='i')
 lim<-ceiling(max(abs(old$mean_S_minus_R),na.rm=TRUE)/.05)*.05
 for(di in 1:6)for(pi in 1:4){yy<-25-((di-1)*4+pi);text(.3,yy,paste(drugs[di],pn[pi],sep=' / '),adj=1,cex=.82,xpd=NA)
  for(mi in 1:2)for(si in 1:5){xx<-si+(mi-1)*5.8;z<-old[old$drug==drugs[di]&old$program==pr[pi]&old$method==ms[mi]&old$dataset_id==studies[si],];stopifnot(nrow(z)==1)
   v<-z$mean_S_minus_R;col<-if(is.finite(v))palette[1+round((v+lim)/(2*lim)*200)]else'#e3e3e3';rect(xx-.48,yy-.46,xx+.48,yy+.46,col=col,border='white')
   lab<-if(is.finite(v))sprintf('%+.3f\nn=%d',v,z$n_eligible_donors)else'HOLD\nn=0';text(xx,yy,lab,cex=.70,col=if(is.finite(v)&&abs(v)>.7*lim)'white'else'#202020')
  };if(pi==4&&di<6)segments(.5,yy-.5,11.3,yy-.5,col='#999999',lwd=.6)
 }
 for(mi in 1:2){text((1:5)+(mi-1)*5.8,24.8,sn,cex=.84);text(3+(mi-1)*5.8,25.35,mn[mi],font=2,cex=1)}
 title(main='Existing six-drug / four-state overview',line=3.7,cex.main=1.3)
 mtext('Cell colours and values: donor-mean S minus R; n = independent donors. Grey = not estimable.',side=1,line=1.3,cex=.8)
 mtext('Original families and q values retained in the complete table. First-round qualification remains 0/24.',side=1,line=2.5,cex=.8)
 mtext(sprintf('Blue: lower in predicted S | orange: higher in predicted S | symmetric scale: +/- %.2f',lim),side=1,outer=TRUE,line=.5,cex=.8)
}
pdf_start('figures/Fig1_existing_state_overview.pdf',13,12);figure1();dev.off();png_start('figures/Fig1_existing_state_overview.png',13,12);figure1();dev.off()

figure2<-function(mi){
 par(mfrow=c(3,6),mar=c(3.0,4.4,3.3,.7),oma=c(5,1,4,0),family='Arial',cex=.9,mgp=c(2.7,.8,0))
 models<-c('M0_on_M2','M1_on_M2','M2');dat<-D[D$method==ms[mi]&D$cohort=='all'&D$version=='common_raw4'&D$dataset_id%in%studies[1:2]&D$model%in%models,]
 for(pi in 2:4){yy<-dat$effect[dat$program==pr[pi]];lim<-range(c(yy,0),na.rm=TRUE);pad<-max(diff(lim)*.12,.02);lim<-lim+c(-pad,pad)
 for(di in 1:3)for(si in 1:2){a<-dat[dat$program==pr[pi]&dat$signature_id==sids[di]&dat$dataset_id==studies[si]&is.finite(dat$effect),];z<-E[E$method==ms[mi]&E$cohort=='all'&E$version=='common_raw4'&E$signature_id==sids[di]&E$program==pr[pi]&E$dataset_id==studies[si]&E$model%in%models,]
  plot(1,1,type='n',xlim=c(.65,3.35),ylim=lim,xaxt='n',xlab='',ylab=if(di==1&&si==1)pn[pi]else'',main=paste(drugs[di],sn[si],sep=' | '),cex.main=.83,cex.axis=.8);abline(h=0,lty=3,col='#777777');axis(1,at=1:3,labels=c('M0\nsame cells','M1\n+ depth','M2\n+ cycle'),cex.axis=.73,tick=FALSE)
  ids<-sort(unique(a$donor_id));n<-length(ids)
  if(!n){text(2,mean(lim),'HOLD\nNo supported donors',cex=.95,col='#666666');mtext('n=0; no effect set to zero',side=3,line=.3,cex=.7)}else{
   offsets<-seq(-.09,.09,length.out=n)
   for(i in seq_along(ids)){v<-a$effect[match(paste(ids[i],models),paste(a$donor_id,a$model))];lines((1:3)+offsets[i],v,col=adjustcolor('#333333',alpha.f=.22),lwd=.65);points((1:3)+offsets[i],v,pch=16,col=adjustcolor(linecols,alpha.f=.65),cex=.55)}
   for(j in 1:3){q<-z[z$model==models[j],];if(is.finite(q$CI95_low))arrows(j,q$CI95_low,j,q$CI95_high,angle=90,code=3,length=.035,lwd=1.3);points(j,q$mean_effect,pch=18,cex=1.1)}
   q<-z[z$model=='M2',];mtext(sprintf('%dd / %du; S=%d R=%d',n,q$n_eligible_units,q$n_S,q$n_R),side=3,line=.3,cex=.7)
  }
 }}
 mtext(paste0('Same-cell conditional contrasts | ',mn[mi]),side=3,outer=TRUE,line=2,cex=1.25,font=2)
 mtext('Each small dot is one donor; linked values use identical cells, units and donors. Black diamonds = donor means.',side=1,outer=TRUE,line=1,cex=.82)
 mtext('Bars = 95% donor-bootstrap intervals only when n >= 6. Models describe expression associations, not causal components.',side=1,outer=TRUE,line=2.4,cex=.82)
 mtext('Complete M0, depth-support M1, small studies and every planned HOLD are retained in the evidence tables.',side=1,outer=TRUE,line=3.8,cex=.82)
}
pdf_start('figures/Fig2_same_cell_models.pdf',17,10);for(mi in 1:2)figure2(mi);dev.off()
for(mi in 1:2){png_start(paste0('figures/Fig2_',ms[mi],'.png'),17,10);figure2(mi);dev.off()}

figure3a<-function(){
 par(mfrow=c(2,3),mar=c(3.4,4,4.0,1),oma=c(3.5,0,3,0),family='Arial',cex=.85)
 for(mi in 1:2)for(di in 1:3){z<-A[A$comparison=='composition'&A$program=='cycle_program'&A$method==ms[mi]&A$signature_id==sids[di]&A$B_model=='M1',];stopifnot(nrow(z)==1);d<-AD[AD$pair_id==z$pair_id,];lim<-range(c(d$A_mean,d$B_mean,0),na.rm=TRUE);lim<-lim+c(-.025,.025)
  plot(1,1,type='n',xlim=c(.7,2.3),ylim=lim,xaxt='n',xlab='',ylab='Cycle score difference',main=paste(drugs[di],mn[mi],sep=' | '),cex.main=.94);axis(1,at=1:2,labels=c('All eligible cells','Author malignant'),tick=FALSE,cex.axis=.85);abline(h=0,lty=3,col='#777777')
  if(nrow(d)){off<-seq(-.06,.06,length.out=nrow(d));for(i in 1:nrow(d)){lines(c(1,2)+off[i],c(d$A_mean[i],d$B_mean[i]),col='#aaaaaa');points(c(1,2)+off[i],c(d$A_mean[i],d$B_mean[i]),pch=c(16,17),col=c('#0072B2','#D55E00'),cex=.7)}
   for(j in 1:2){tag<-c('A','B')[j];mu<-z[[paste0(tag,'_common_mean')]];lo<-z[[paste0(tag,'_CI95_low')]];hi<-z[[paste0(tag,'_CI95_high')]];if(is.finite(lo))arrows(j,lo,j,hi,angle=90,code=3,length=.05,lwd=1.4);points(j,mu,pch=18,cex=1.2)}
  }
  mtext(sprintf('Shared: %dd / %du; mean change %+.4f',z$n_common_donors,z$n_common_units,z$delta_B_minus_A),side=3,line=.6,cex=.8)
 }
 mtext('Composition check: cycle association after depth adjustment',side=3,outer=TRUE,line=1.3,font=2,cex=1.2)
 mtext('GSE173278 only. Matched units and donors; original S/R labels retained. Culture repetitions do not add donors.',side=1,outer=TRUE,line=.8,cex=.82)
 mtext('n < 6 panels are descriptive (no confidence interval or P/q). Author malignant annotation is not a new identity validation.',side=1,outer=TRUE,line=2.1,cex=.82)
}
figure3b<-function(){
 par(mfrow=c(2,3),mar=c(2.6,7.4,4,3.7),oma=c(5.5,0,3,0),family='Arial',cex=.8)
 cases<-list(c('composition','GSE173278'),c('input_removal','Krieger2021_PDAC'),c('input_removal','GSE173278'))
 for(mi in 1:2)for(ci in 1:3){z<-A[A$comparison==cases[[ci]][1]&A$dataset_id==cases[[ci]][2]&A$method==ms[mi]&A$B_model=='M2',];lim<-range(c(z$A_common_mean,z$B_common_mean,z$A_CI95_low,z$A_CI95_high,z$B_CI95_low,z$B_CI95_high,0),na.rm=TRUE);lim<-lim+c(-.008,.008)
  plot(1,1,type='n',xlim=lim,ylim=c(.3,9.7),yaxt='n',ylab='',xlab='',main=paste(c('GBM173 composition','PDAC input removal','GBM173 input removal')[ci],mn[mi],sep='\n'),cex.main=1,cex.axis=.85);abline(v=0,lty=3,col='#777777')
  for(di in 1:3)for(pi in 2:4){yy<-10-((di-1)*3+pi-1);r<-z[z$signature_id==sids[di]&z$program==pr[pi],];stopifnot(nrow(r)==1);axis(2,at=yy,labels=paste(substr(drugs[di],1,4),pn[pi],sep=' / '),las=1,tick=FALSE,cex.axis=.8)
   if(r$n_common_donors==0){text(mean(lim),yy,'HOLD',col='#777777',cex=.78)}else{
    segments(r$A_common_mean,yy+.10,r$B_common_mean,yy-.10,col='#aaaaaa')
    for(j in 1:2){tag<-c('A','B')[j];y<-yy+c(.10,-.10)[j];mu<-r[[paste0(tag,'_common_mean')]];lo<-r[[paste0(tag,'_CI95_low')]];hi<-r[[paste0(tag,'_CI95_high')]];if(is.finite(lo))segments(lo,y,hi,y,col=c('#0072B2','#D55E00')[j],lwd=1.2);points(mu,y,pch=c(16,17)[j],col=c('#0072B2','#D55E00')[j],cex=.8)}
   };mtext(sprintf('%dd/%du',r$n_common_donors,r$n_common_units),side=4,line=.2,at=yy,las=1,cex=.7)
  };mtext('d/u',side=4,line=.2,at=9.65,las=1,cex=.65)
 }
 mtext('Non-cycle sensitivity checks on shared units and donors',side=3,outer=TRUE,line=1.3,font=2,cex=1.2)
 mtext('Horizontal axis: conditional score difference (predicted S minus R). d/u: shared donors / units.',side=1,outer=TRUE,line=.2,cex=.82)
 mtext('Blue circle: all cells / common genes. Orange triangle: author malignant / fixed reduced genes.',side=1,outer=TRUE,line=1.4,cex=.82)
 mtext('Different program definitions and eligible cells can change estimates; input removal is not an independent validation.',side=1,outer=TRUE,line=2.6,cex=.82)
 mtext('Bars: 95% donor-bootstrap intervals when n >= 6; otherwise means only. Complete paired differences are in the table.',side=1,outer=TRUE,line=3.8,cex=.82)
}
pdf_start('figures/Fig3_composition_and_input_sensitivity.pdf',15,9);figure3a();figure3b();dev.off()
png_start('figures/Fig3a_cycle_composition.png',15,9);figure3a();dev.off();png_start('figures/Fig3b_noncycle_sensitivity.png',15,9);figure3b();dev.off()

# Diagnostic examples chosen by status and lexicographic unit ID, not by outcome effect.
pool<-S[S$cohort=='all'&S$version=='common_raw4'&S$base_model=='M2'&S$program=='EMT_program'&S$n_original_S>=100&S$n_original_R>=100,];pool<-pool[!is.na(pool$unit_id),];pool<-pool[order(pool$unit_id),]
sel<-rbind(head(pool[pool$dataset_id=='Krieger2021_PDAC'&pool$signature_id=='sig-21304'&pool$method=='ucell_signed'&grepl('C_empty',pool$reason),],1),head(pool[pool$dataset_id=='GSE173278'&pool$signature_id=='sig-21426'&pool$method=='ucell_signed'&pool$status=='eligible_support',],1),head(pool[pool$dataset_id=='GSE173278'&pool$signature_id=='sig-21426'&pool$method=='bcs'&!is.na(pool$reason)&pool$reason=='joint_bin_overlap_insufficient',],1))
stopifnot(nrow(sel)==3);write.csv(sel,'tables/support_plot_examples.csv',row.names=FALSE,na='')
figS<-function(){
 par(mfrow=c(1,3),mar=c(4,4,4.3,1),oma=c(3,0,2,0),family='Arial',cex=.88)
 for(i in 1:3){z<-sel[i,];aa<-readRDS(paste0('support/',z$unit_id,'.rds'));a<-aa[[which(vapply(aa,function(t)t$summary$plan_id==z$plan_id,logical(1)))]];d<-read(paste0('inputs/',z$unit_id,'/cells.csv.gz'));d<-d[a$complete,,drop=FALSE];G<-d[[paste0(z$signature_id,'__',z$method,'__label')]]=='pred_S';cv<-d$cycle_program__common_raw4
  plot(d$D,cv,pch=16,cex=.45,col=adjustcolor(ifelse(G,'#D55E00','#0072B2'),alpha.f=.35),xlab='log1p(UMI counts)',ylab='Cycle program score',main=paste(c('Empty cycle overlap','Supported overlap','Joint-bin HOLD')[i],z$unit_id,z$method,sep='\n'),cex.main=.84)
  if(z$D_low<z$D_high&&z$C_low<z$C_high)rect(z$D_low,z$C_low,z$D_high,z$C_high,border='#009E73',lwd=2)
  legend('topright',legend=c('Predicted S','Predicted R'),col=c('#D55E00','#0072B2'),pch=16,bty='n',cex=.7)
  mtext(sprintf('Retained S/R: %d/%d',z$n_support_S,z$n_support_R),side=3,line=.25,cex=.75)
 }
 mtext('Support diagnostics: pre-outcome rules, no extrapolation rescue',side=3,outer=TRUE,line=.5,cex=1.1,font=2)
 mtext('Green rectangle: intersection of group-specific 5%-95% ranges. Points are descriptive cells, not independent replicates.',side=1,outer=TRUE,line=.8,cex=.8)
 mtext('Examples chosen by diagnostic category then unit ID; full support counts and bin tables are supplied.',side=1,outer=TRUE,line=2,cex=.8)
}
pdf_start('figures/FigS1_support_diagnostics.pdf',14,5);figS();dev.off();png_start('figures/FigS1_support_diagnostics.png',14,5);figS();dev.off()
cat('FIGURES_COMPLETE\n')
