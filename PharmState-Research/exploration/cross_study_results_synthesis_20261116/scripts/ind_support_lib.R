suppressPackageStartupMessages(library(jsonlite))
library(splines)
sids<-c('sig-21304','sig-20898','sig-21426');methods<-c('ucell_signed','bcs')
programs<-c('cycle_program','EMT_program','hypoxia_program','apoptosis_program')
versions<-c('common_raw4','common_raw4_remove_all11')
make_specs<-function(unit){
 rows<-list();i<-0
 for(cohort in if(unit$dataset_id=='GSE173278')c('all','author_malignant') else 'all')for(v in if(cohort=='all')versions else versions[1])for(s in sids)for(m in methods){
  mods<-if(v==versions[1])c('M0','M1','M2') else 'M2'
  for(mod in mods)for(pr in if(mod=='M2')programs[-1] else programs){
   i<-i+1;rows[[i]]<-list(plan_id=paste(unit$unit_id,cohort,v,s,m,pr,mod,sep='__'),unit_id=unit$unit_id,dataset_id=unit$dataset_id,donor_id=unit$donor_id,stratum=unit$stratum,cohort=cohort,version=v,signature_id=s,method=m,program=pr,base_model=mod)
  }
 };rows
}
joinreason<-function(a,b)if(nchar(a))paste(a,b,sep=';') else b
basis<-function(x,stored=NULL){if(is.null(stored))ns(x,df=3) else ns(x,knots=stored$knots,Boundary.knots=stored$boundary,intercept=FALSE)}
design<-function(df,spec,stored=NULL){
 G<-as.numeric(df[[paste0(spec$signature_id,'__',spec$method,'__label')]]=='pred_S')
 X<-cbind('(Intercept)'=1,G=G);bd<-bc<-NULL
 if(spec$base_model!='M0'){
  a<-basis(df$D,if(is.null(stored))NULL else stored$D);colnames(a)<-paste0('D',1:3);X<-cbind(X,a);bd<-list(knots=unname(attr(a,'knots')),boundary=unname(attr(a,'Boundary.knots')))
 }
 if(spec$base_model=='M2'){
  a<-basis(df[[paste0('cycle_program__',spec$version)]],if(is.null(stored))NULL else stored$C);colnames(a)<-paste0('C',1:3);X<-cbind(X,a);bc<-list(knots=unname(attr(a,'knots')),boundary=unname(attr(a,'Boundary.knots')))
 }
 list(X=X,bases=list(D=bd,C=bc))
}
preflight<-function(df,spec,oldreason=''){
 z<-spec;z$status<-'eligible_support';z$reason<-''
 fields<-c('n_original_finite','n_original_S','n_original_R','n_subset_S','n_subset_R','n_complete_S','n_complete_R','n_support_S','n_support_R','retained_S','retained_R','D_S05','D_S95','D_R05','D_R95','D_low','D_high','C_S05','C_S95','C_R05','C_R95','C_low','C_high','n_mixed_S','n_mixed_R','fraction_mixed_S','fraction_mixed_R','design_rank','design_columns','scaled_kappa','G_residual_fraction','unique_D','unique_C')
 for(f in fields)z[[f]]<-NA_real_
 complete<-support<-integer();bins<-NULL;bs<-NULL
 if(is.null(df)){z$status<-'HOLD';z$reason<-oldreason;return(list(summary=z,complete=complete,support=support,bases=bs,bins=bins))}
 lab<-df[[paste0(spec$signature_id,'__',spec$method,'__label')]];sc<-df[[paste0(spec$signature_id,'__',spec$method,'__score')]];S<-lab=='pred_S';Q<-lab=='pred_R'
 z$n_original_finite<-sum(is.finite(sc));z$n_original_S<-sum(S);z$n_original_R<-sum(Q)
 if(z$n_original_finite<400||length(unique(sc[is.finite(sc)]))<4||sum(S)<100||sum(Q)<100)z$reason<-'original_grouping_HOLD'
 take<-S|Q;if(spec$cohort=='author_malignant')take<-take&df$author_cell_type=='malignant'
 z$n_subset_S<-sum(take&S);z$n_subset_R<-sum(take&Q)
 y<-df[[paste0(spec$program,'__',spec$version)]];cval<-df[[paste0('cycle_program__',spec$version)]]
 cc<-take&is.finite(y)&is.finite(sc)
 if(spec$base_model!='M0')cc<-cc&is.finite(df$D)
 if(spec$base_model=='M2')cc<-cc&is.finite(cval)
 complete<-which(cc);z$n_complete_S<-sum(cc&S);z$n_complete_R<-sum(cc&Q)
 if(min(z$n_complete_S,z$n_complete_R)<100)z$reason<-joinreason(z$reason,'complete_case_tail_lt100')
 keep<-cc
 if(spec$base_model!='M0'&&min(z$n_complete_S,z$n_complete_R)>0){
  for(nm in if(spec$base_model=='M2')c('D','C')else'D'){
   v<-if(nm=='D')df$D else cval;a<-quantile(v[cc&S],c(.05,.95),type=7,names=FALSE);b<-quantile(v[cc&Q],c(.05,.95),type=7,names=FALSE);lo<-max(a[1],b[1]);hi<-min(a[2],b[2]);
   for(k in 1:6)z[[paste0(nm,c('_S05','_S95','_R05','_R95','_low','_high')[k])]]<-c(a,b,lo,hi)[k]
   if(lo>=hi){z$reason<-joinreason(z$reason,paste0(nm,'_empty_common_interval'));keep[]<-FALSE}else keep<-keep&v>=lo&v<=hi
  }
 }
 support<-which(keep);z$n_support_S<-sum(keep&S);z$n_support_R<-sum(keep&Q);z$retained_S<-if(sum(cc&S))sum(keep&S)/sum(cc&S) else NA;z$retained_R<-if(sum(cc&Q))sum(keep&Q)/sum(cc&Q) else NA
 if(min(z$n_support_S,z$n_support_R)<100)z$reason<-joinreason(z$reason,'supported_tail_lt100')
 if(length(support)&&spec$base_model!='M0'){
  g<-as.integer(S[support]);dv<-df$D[support];cv<-cval[support];z$unique_D<-length(unique(dv));z$unique_C<-if(spec$base_model=='M2')length(unique(cv))else NA
  if(z$unique_D<4||(spec$base_model=='M2'&&z$unique_C<4))z$reason<-joinreason(z$reason,'covariate_unique_values_lt4')
  cutq<-function(v){cut(v,breaks=unique(quantile(v,seq(0,1,.2),type=7)),include.lowest=TRUE,labels=FALSE)}
  if(z$unique_D>=4&&(spec$base_model!='M2'||z$unique_C>=4)){
   bx<-cutq(dv);by<-if(spec$base_model=='M2')cutq(cv) else rep(1,length(dv));id<-paste(bx,by,sep='_');tab<-table(factor(id),factor(g,levels=0:1));mixed<-rownames(tab)[tab[,1]>0&tab[,2]>0];ok<-id%in%mixed;z$n_mixed_S<-sum(ok&g==1);z$n_mixed_R<-sum(ok&g==0);z$fraction_mixed_S<-z$n_mixed_S/sum(g==1);z$fraction_mixed_R<-z$n_mixed_R/sum(g==0)
   bins<-data.frame(bin_id=rownames(tab),n_R=as.integer(tab[,1]),n_S=as.integer(tab[,2]))
   if(min(z$n_mixed_S,z$n_mixed_R)<100||min(z$fraction_mixed_S,z$fraction_mixed_R)<.5)z$reason<-joinreason(z$reason,'joint_bin_overlap_insufficient')
  }
 }
 if(length(support)>=2&&min(z$n_support_S,z$n_support_R)>1){
  if(var(y[keep&S])<=1e-12||var(y[keep&Q])<=1e-12)z$reason<-joinreason(z$reason,'outcome_degenerate')
 }
 if(!nchar(z$reason)){
  a<-tryCatch(design(df[support,,drop=FALSE],spec),error=function(e)e)
  if(inherits(a,'error'))z$reason<-joinreason(z$reason,paste0('spline_design_error:',conditionMessage(a))) else{
   bs<-a$bases;X<-a$X;z$design_rank<-qr(X)$rank;z$design_columns<-ncol(X)
   if(z$design_rank<ncol(X))z$reason<-joinreason(z$reason,'design_rank_deficient')
   scaled<-cbind(1,scale(X[,-1,drop=FALSE]));z$scaled_kappa<-kappa(scaled,exact=TRUE)
   if(!is.finite(z$scaled_kappa)||z$scaled_kappa>1e8)z$reason<-joinreason(z$reason,'scaled_design_ill_conditioned')
   G<-X[,'G'];fit<-lm.fit(X[,colnames(X)!='G',drop=FALSE],G);z$G_residual_fraction<-sum(fit$residuals^2)/sum((G-mean(G))^2)
   if(z$G_residual_fraction<.05)z$reason<-joinreason(z$reason,'near_group_separation')
  }
 }
 if(nchar(z$reason))z$status<-'HOLD'
 list(summary=z,complete=complete,support=support,bases=bs,bins=bins)
}

# New cohort selection/panel only; preflight, spline basis, fit and support unchanged.
make_specs<-function(unit){
 rows<-list();i<-0
 for(cohort in if(unit$dataset_id=='GSE185214')c('all','author_malignant') else 'all')for(v in if(cohort=='all')versions else versions[1])for(s in sids)for(m in methods){
  for(pr in if(s=='sig-21426')programs else programs[1])for(mod in if(pr=='cycle_program')c('M0','M1') else c('M0','M1','M2')){
   i<-i+1;rows[[i]]<-list(plan_id=paste(unit$unit_id,cohort,v,s,m,pr,mod,sep='__'),unit_id=unit$unit_id,dataset_id=unit$dataset_id,donor_id=unit$donor_id,stratum=unit$stratum,cohort=cohort,version=v,signature_id=s,method=m,program=pr,base_model=mod)
  }
 };rows
}
