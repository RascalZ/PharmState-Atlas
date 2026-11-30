# Presentation of frozen tables only. No statistical analyses are performed here.
suppressPackageStartupMessages(library(jsonlite))
E<-read.csv('tables/evidence_all.csv',check.names=FALSE,stringsAsFactors=FALSE)
D<-read.csv('tables/donor_effects.csv',check.names=FALSE,stringsAsFactors=FALSE)
E$is_main<-tolower(as.character(E$is_main))=='true';E$primary_signature<-tolower(as.character(E$primary_signature))=='true';D$is_main<-tolower(as.character(D$is_main))=='true'
Q<-read.csv('tables/eligibility_plot.csv',stringsAsFactors=FALSE)
G<-fromJSON('checks/pre_association_coverage.json')$coverage
sig<-fromJSON('assets/drug_signatures.json');sig<-sig[order(!sig$primary_for_drug,match(sig$measured_drug,c('5-fu','erlotinib','gemcitabine','irinotecan','oxaliplatin','paclitaxel')),sig$signature_id),]
studies<-c('Krieger2021_PDAC','GSE173278','GSE141946','GSE202263')
studyNames<-c('PDAC: prior pilot','GBM: GSE173278 primary PDE','GBM: GSE141946 2-week GBO','HGSC: untreated source')
programs<-c('cycle_program','EMT_program','hypoxia_program','apoptosis_program');programNames<-c('Cell-cycle program','Mesenchymal-related program','Hypoxia-related program','Apoptosis-related program')
drugs<-c('5-fu','erlotinib','gemcitabine','irinotecan','oxaliplatin','paclitaxel');drugNames<-c('5-FU','Erlotinib','Gemcitabine','Irinotecan','Oxaliplatin','Paclitaxel')
main<-E[E$is_main&E$primary_signature&E$version=='common_raw4',]
blue<-'#0072B2';orange<-'#B84F00';grey<-'#707070'
export<-function(name,w,h,draw){
 png(paste0('figures/',name,'.png'),width=w,height=h,units='in',res=180,type='cairo',bg='white');draw();dev.off()
 pdf(paste0('figures/',name,'.pdf'),width=w,height=h,useDingbats=FALSE);draw();dev.off()
}
draw1<-function(){
 par(mfrow=c(1,2),mar=c(7,5,4,1),oma=c(2,0,1,0))
 xx<-barplot(rbind(Q$total_donors,Q$primary_count_eligible_donors),beside=TRUE,col=c('#C8C8C8',blue),border=c(grey,blue),ylim=c(0,14),names.arg=Q$short_name,las=2,ylab='Distinct registered donors',main='A. Donors: registry and pre-score eligibility')
 text(xx,rbind(Q$total_donors,Q$primary_count_eligible_donors)+.4,labels=rbind(Q$total_donors,Q$primary_count_eligible_donors),cex=.9)
 legend('topright',c('All registered conditions','Main condition with a unit >=400 cells'),fill=c('#C8C8C8',blue),bty='n',cex=.8)
 plot(seq_len(nrow(Q)),Q$final_main_donors_min,pch=16,col=blue,ylim=c(0,14),xlim=c(.5,nrow(Q)+.5),xaxt='n',xlab='',ylab='Donors eligible after scoring/grouping',main='B. Actual denominators across 6 drugs / 2 methods')
 segments(seq_len(nrow(Q)),Q$final_main_donors_min,seq_len(nrow(Q)),Q$final_main_donors_max,col=blue,lwd=3);points(seq_len(nrow(Q)),Q$final_main_donors_max,pch=1,col=blue,cex=1.1)
 axis(1,at=seq_len(nrow(Q)),labels=Q$short_name,las=2);abline(h=6,lty=2,col=grey);text(seq_len(nrow(Q)),Q$final_main_donors_max+.6,paste0(Q$final_main_donors_min,'-',Q$final_main_donors_max),cex=.9)
 text(5,1.2,'HOLD: TPM + 88 cells/unit',cex=.75,adj=1)
 mtext('Counts are donors, not regions, culture repeats, samples or cells. The dashed line is the project inference threshold.',outer=TRUE,side=1,line=.6,cex=.9)
}
export('Fig1_eligibility_donors',12,6,draw1)
draw2<-function(){
 par(mfrow=c(4,4),mar=c(3.3,7,2.8,.7),oma=c(5,0,3,0),mgp=c(1.8,.5,0))
 par(cex=.82)
 for(ds in studies)for(pr in programs){
  z<-D[D$dataset_id==ds&D$is_main&D$method=='ucell_signed'&D$program==pr&D$version=='common_raw4'&D$signature_id%in%sig$signature_id[sig$primary_for_drug],]
  e<-main[main$dataset_id==ds&main$method=='ucell_signed'&main$program==pr,]
  allp<-D[D$is_main&D$method=='ucell_signed'&D$program==pr&D$version=='common_raw4'&D$signature_id%in%sig$signature_id[sig$primary_for_drug],]$S_minus_R
  lim<-max(abs(allp),na.rm=TRUE)*1.1;if(!is.finite(lim)||lim==0)lim<-1
  plot(0,0,type='n',xlim=c(-lim,lim),ylim=c(.5,6.5),yaxt='n',xlab='Mean log1p(CP10k): predicted S - R',ylab='',main=paste(studyNames[match(ds,studies)],programNames[match(pr,programs)],sep='\n'),cex.main=.78,cex.axis=.8,cex.lab=.7)
  abline(v=0,col=grey,lty=2)
  for(j in seq_along(drugs)){
   ss<-sig$signature_id[sig$primary_for_drug&sig$measured_drug==drugs[j]];a<-z[z$signature_id==ss&is.finite(z$S_minus_R),];b<-e[e$drug==drugs[j],];n<-nrow(a);y<-7-j
   axis(2,at=y,labels=paste0(drugNames[j],' [n=',n,']'),las=1,tick=FALSE,cex.axis=.78)
   if(n){points(a$S_minus_R,y+seq(-.17,.17,length.out=n),pch=if(n>=6)16 else 1,col=blue,cex=.62);points(b$mean_S_minus_R,y,pch=18,col='black',cex=.9);if(is.finite(b$CI95_low))segments(b$CI95_low,y,b$CI95_high,y,lwd=2,col='black')}
   else text(0,y,'HOLD',col=grey,cex=.75)
  }
 }
 mtext('Fixed main UCell signatures; all four programs and all six drugs',outer=TRUE,side=3,line=1,cex=1.1)
 mtext('Each point is one donor. Black diamond: donor mean. Black interval: 95% donor-bootstrap CI only for n >= 6.\nOpen points: descriptive small-n studies. Compare directions; raw effect magnitude is not a cancer-strength ranking.',outer=TRUE,side=1,line=1.5,cex=.85)
}
export('Fig2_donor_effects',17,14,draw2)
palette<-colorRampPalette(c('#2166AC','#FFFFFF','#B35806'))(101)
draw3<-function(){
 par(mfrow=c(2,2),mar=c(6,9,3,1),oma=c(3,0,2,0))
 for(ds in studies){
  plot(0,0,type='n',xlim=c(.5,8.5),ylim=c(.5,11.5),xaxt='n',yaxt='n',xlab='',ylab='',main=studyNames[match(ds,studies)],bty='n')
  for(i in seq_len(11))for(j in seq_len(8)){
   pr<-programs[ceiling(j/2)];m<-c('ucell_signed','bcs')[(j-1)%%2+1];a<-E[E$dataset_id==ds&E$is_main&E$signature_id==sig$signature_id[i]&E$program==pr&E$method==m&E$version=='common_raw4',];y<-12-i;n<-a$n_eligible_donors
   if(n){val<-(a$n_positive-a$n_negative)/n;color<-palette[round((val+1)*50)+1];lab<-paste0(a$n_positive,'/',n)}else{color<-'#D0D0D0';lab<-'HOLD'}
   rgb<-as.numeric(col2rgb(color))/255;linear<-ifelse(rgb<=.04045,rgb/12.92,((rgb+.055)/1.055)^2.4);luminance<-sum(linear*c(.2126,.7152,.0722));textcol<-if(luminance>.179)'black' else 'white'
   rect(j-.49,y-.49,j+.49,y+.49,col=color,border='white');text(j,y,lab,cex=.78,col=textcol)
  }
  axis(1,at=1:8,labels=paste(rep(c('Cycle','Mesench.','Hypoxia','Apoptosis'),each=2),rep(c('U','B'),4)),las=2,tick=FALSE,cex.axis=.8)
  labs<-paste0(drugNames[match(sig$measured_drug,drugs)],' ',sig$study,ifelse(sig$primary_for_drug,' *',''))
  axis(2,at=11:1,labels=labs,las=1,tick=FALSE,cex.axis=.75)
 }
 mtext('Method and signature-source sensitivity: numbers are positive S-R donors / eligible donors',outer=TRUE,side=3,line=.5,cex=1.05)
 mtext('Orange: more positive donors; blue: more negative donors; white: balanced signs; grey: HOLD. U = UCell, B = Beyondcell.\n* Fixed main source. All five alternative signatures retained. Color describes direction support, not statistical significance.',outer=TRUE,side=1,line=.5,cex=.9)
}
export('Fig3_method_source_sensitivity',17,12,draw3)
draw4<-function(){
 par(mfrow=c(2,2),mar=c(5,5,4,1),oma=c(3,0,1,0))
 ng<-rbind(G$common_raw4_remove_all11,G$removed_input,G$original-G$common_raw4);colnames(ng)<-c('Cycle','Mesenchymal','Hypoxia','Apoptosis')
 bp<-barplot(ng,col=c(blue,orange,'#C8C8C8'),border='white',ylab='Number of genes',main='A. Fixed gene definitions and direct overlap',ylim=c(0,380));text(bp,colSums(ng)+12,colSums(ng));legend('topright',c('Retained after all-11 removal','Overlaps any scoring signature','Not shared uniquely across raw studies'),fill=c(blue,orange,'#C8C8C8'),cex=.7,bty='n')
 stable<-changed<-missing<-numeric(4)
 for(i in 1:4){a<-E[E$dataset_id==studies[i]&E$is_main&E$version=='common_raw4',];b<-E[E$dataset_id==studies[i]&E$is_main&E$version=='common_raw4_remove_all11',];key<-function(z)paste(z$signature_id,z$method,z$program);b<-b[match(key(a),key(b)),];ok<-is.finite(a$mean_S_minus_R)&is.finite(b$mean_S_minus_R);stable[i]<-sum(sign(a$mean_S_minus_R[ok])==sign(b$mean_S_minus_R[ok]));changed[i]<-sum(sign(a$mean_S_minus_R[ok])!=sign(b$mean_S_minus_R[ok]));missing[i]<-sum(!ok)}
 barplot(rbind(stable,changed,missing),col=c(blue,orange,'#C8C8C8'),border='white',names.arg=c('PDAC','GBM173','GBM141','HGSC'),ylab='Planned signature x method x program combinations',main='B. Direction after removing scoring inputs',ylim=c(0,108));legend('topright',c('Mean sign retained','Mean sign changed','Unavailable'),fill=c(blue,orange,'#C8C8C8'),bty='n',cex=.75)
 for(i in 1:4)text(c(.7,1.9,3.1,4.3)[i],92,paste0(stable[i],'+',changed[i],'+',missing[i]),cex=.8)
 plot.new();title('C. Comparability limits retained',adj=0)
 text(0,1,paste(c('PDAC: prior viewed pilot; malignancy unapproved; passage unknown.','GBM173: regional first-generation PDEs; 17-55 days; mixed cells.','GBM141: 3 donors; 2-week main layer; later times kept separate.','HGSC: cancer-annotated subset; tissue and passage differences.','CRC: TPM, 88 cells/unit; no qualifying grouping; HOLD.','Two GBM cohorts: different collection centers; no documented overlap.','Study/culture/platform differences remain inseparable from cancer.'),collapse='\n\n'),adj=c(0,1),cex=.86)
 plot.new();title('D. Reading the evidence correctly',adj=0)
 text(0,1,paste(c('The four programs are expression proxies, not measured physiology.','Input removal changes the gene set and is a limited sensitivity check.','Removing overlap cannot remove all selection on expression state.','Same-cancer cross-study agreement is not drug-specific validation.','A small-n directional check can disagree; it is not a failed clinical test.','No cell-level P values, cross-cancer pooling or causal cancer tests.','HOLD is untested / incomparable, never a zero association.'),collapse='\n\n'),adj=c(0,1),cex=.86)
 mtext('Panel B denominator: all 11 signatures x 2 methods x 4 programs = 88 combinations per main study.\nSign retention alone does not imply a stable magnitude, confidence interval or drug-specific biological effect.',outer=TRUE,side=1,line=.5,cex=.85)
}
export('Fig4_overlap_comparability',14,11,draw4)
write_json(list(R=as.character(getRversion()),figures=4,formats=c('png','pdf'),png_dpi=180,statistical_computation='none; display of frozen table values',missing='explicit HOLD, never filled with zero',journal_specification='not targeted; review figures, not journal compliance certified'),'checks/figure_export.json',pretty=TRUE,auto_unbox=TRUE)
