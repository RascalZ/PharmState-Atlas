events<-read.csv('results/event_data.csv',fileEncoding='UTF-8-BOM',stringsAsFactors=FALSE,check.names=FALSE,na.strings='')
units<-read.csv('inputs/units_ascii.csv',stringsAsFactors=FALSE,check.names=FALSE)
stopifnot(nrow(units)==16)
studies<-c('Krieger2021_PDAC','GSE297148')
methods<-c('ucell_signed','bcs')
pretty_method<-function(x)if(x=='ucell_signed')'UCell signed' else 'Beyondcell'
pretty_study<-function(x)if(x=='Krieger2021_PDAC')'Krieger PDO cells' else 'GSE297148 PDO nuclei'
pretty_id<-function(x)sub('^GSE297148_HCM_','',x)

figure1<-function(){
 par(mfrow=c(2,2),mar=c(4.0,7.4,3.3,1.1),oma=c(3.1,0,3.0,0),family='sans',cex=.92)
 for(study in studies)for(method in methods){
  ids<-units$unit_id[units$dataset_id==study];n<-length(ids);y<-rev(seq_len(n))
  rows<-events[events$dataset_id==study & events$method==method & events$variant=='fixed_full' & events$event=='joint_low',,drop=FALSE]
  rows<-rows[match(ids,rows$unit_id),,drop=FALSE]
  plot(NA,xlim=c(0,.46),ylim=c(.35,n+.85),xlab='Cells with all three scores below Q25 (%)',ylab='',xaxt='n',yaxt='n',bty='l')
  axis(1,at=seq(0,.30,.05),labels=seq(0,30,5));axis(2,at=y,labels=pretty_id(ids),las=2,cex.axis=.83,tick=FALSE)
  abline(v=seq(0,.30,.05),col='#E8E8E8',lty=1)
  for(j in seq_len(n)){
   r<-rows[j,]
   if(is.finite(r$fraction_S) && is.finite(r$fraction_R)){
    segments(r$fraction_R,y[j],r$fraction_S,y[j],col='#969696',lwd=1.5)
    points(r$fraction_R,y[j],pch=1,col='#D55E00',lwd=2,cex=1.0)
    points(r$fraction_S,y[j],pch=17,col='#0072B2',cex=1.0)
    mark<-if(is.finite(r$conditional_M2))sprintf('M2 %+5.1f pp',100*r$conditional_M2) else 'M2 HOLD: zero events'
    text(.325,y[j],mark,adj=0,cex=.78,col=if(is.finite(r$conditional_M2))'#333333' else '#777777')
   }else text(.075,y[j],'SUPPORT HOLD',adj=0,col='#777777',cex=.8)
  }
  title(main=paste(pretty_study(study),'|',pretty_method(method)),cex.main=1.05)
 }
 mtext('Triple-low cells by donor and prediction group',side=3,outer=TRUE,line=1.0,font=2,cex=1.25)
 mtext('Open circle: predicted R    Triangle: predicted S    M2: depth + cycle linear coefficient; no confidence intervals',side=1,outer=TRUE,line=1.0,cex=.9)
}

figure2<-function(){
 par(mfrow=c(2,2),mar=c(4.4,7.4,3.0,1.0),oma=c(3.2,0,3.1,0),family='sans',cex=.94)
 variants<-c('fixed_full','remove_all11','exclusive3','exclusive3_remove_all11')
 labels<-c('Full','No 11 inputs','No shared','Both removed')
 pal<-colorRampPalette(c('#B2182B','#F7F7F7','#2166AC'))(201)
 limit<-30
 x<-events$conditional_M2[events$event=='joint_low' & is.finite(events$conditional_M2)]*100
 stopifnot(all(abs(x)<=limit))
 for(study in studies)for(method in methods){
  ids<-units$unit_id[units$dataset_id==study];n<-length(ids);y<-rev(seq_len(n))
  plot(NA,xlim=c(.5,4.5),ylim=c(.5,n+.5),xaxt='n',yaxt='n',xlab='',ylab='',bty='n')
  axis(1,at=1:4,labels=labels,las=1,cex.axis=.75,tick=FALSE);axis(2,at=y,labels=pretty_id(ids),las=2,cex.axis=.82,tick=FALSE)
  for(j in seq_len(n))for(k in seq_len(4)){
   r<-events[events$unit_id==ids[j]&events$dataset_id==study&events$method==method&events$variant==variants[k]&events$event=='joint_low',,drop=FALSE]
   stopifnot(nrow(r)==1)
   value<-r$conditional_M2*100
   if(is.finite(value)){
    ci<-max(1,min(201,round((value+limit)/(2*limit)*200)+1));rect(k-.47,y[j]-.45,k+.47,y[j]+.45,col=pal[ci],border='white')
    text(k,y[j],sprintf('%+.1f',value),cex=.82,col=if(abs(value)>20)'white' else '#202020')
   } else {
    rect(k-.47,y[j]-.45,k+.47,y[j]+.45,col='#E0E0E0',border='white')
    text(k,y[j],if(r$status=='HOLD_conditional')'Z' else 'H',cex=.82,col='#555555',font=2)
   }
  }
  title(main=paste(pretty_study(study),'|',pretty_method(method)),cex.main=1.05)
 }
 mtext('Same-cell triple-low association across fixed diagnostic subsets',side=3,outer=TRUE,line=1.0,font=2,cex=1.2)
 mtext('Numbers: M2 S-R linear coefficient in percentage points; color scale -30 red to +30 blue. H: support HOLD; Z: zero event variance.',side=1,outer=TRUE,line=1.1,cex=.88)
}

pdf('figures/Fig1_donor_joint_low.pdf',width=14,height=10,onefile=FALSE);figure1();dev.off()
png('figures/Fig1_donor_joint_low.png',width=2800,height=2000,res=200,bg='white');figure1();dev.off()
pdf('figures/Fig2_subset_sensitivity.pdf',width=14,height=10,onefile=FALSE);figure2();dev.off()
png('figures/Fig2_subset_sensitivity.png',width=2800,height=2000,res=200,bg='white');figure2();dev.off()
cat('FIGURES_COMPLETE\n')
