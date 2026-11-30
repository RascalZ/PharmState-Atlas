suppressPackageStartupMessages(library(jsonlite))
suppressPackageStartupMessages(library(splines))

protocol <- read_json('protocol.json', simplifyVector=FALSE)
freeze <- read_json('checks/freeze_receipt.json', simplifyVector=TRUE)
units <- read.csv('inputs/units_ascii.csv',stringsAsFactors=FALSE,check.names=FALSE)
if(nrow(units)!=16L || anyDuplicated(units$unit_id) || sum(units$dataset_id=='Krieger2021_PDAC')!=12L || sum(units$dataset_id=='GSE297148')!=4L) stop('Frozen unit roster incomplete or malformed')
cat('VALIDATED_ROSTER',nrow(units),'Krieger',sum(units$dataset_id=='Krieger2021_PDAC'),'GSE297148',sum(units$dataset_id=='GSE297148'),'\n')
sets <- read_json('assets/derived_diagnostic_gene_sets.json',simplifyVector=FALSE)
genes <- readLines('assets/selected_gene_union.txt',encoding='UTF-8')
members <- read.csv('results/gene_membership.csv',fileEncoding='UTF-8-BOM',stringsAsFactors=FALSE,check.names=FALSE)
programs <- c('EMT_program','hypoxia_program','apoptosis_program')
variants <- c('fixed_full','remove_all11','exclusive3','exclusive3_remove_all11')
methods <- c('ucell_signed','bcs')
dir.create('results/per_unit_validated',showWarnings=FALSE,recursive=TRUE)
code_md5 <- unname(tools::md5sum('scripts/analyze_donors.R'))
base_start <- as.POSIXct(substr(protocol$frozen_utc,1,19),format='%Y-%m-%dT%H:%M:%S',tz='UTC')

old_env <- new.env(parent=globalenv())
new_env <- new.env(parent=globalenv())
sys.source('../cross_cancer_state_refinement_20261110/support_lib.R', envir=old_env)
sys.source('../cross_cancer_independent_validation_20261110/support_lib.R', envir=new_env)

deadline <- function(){
 if(as.numeric(difftime(Sys.time(),base_start,units='hours')) > protocol$budget$wall_hours)
   stop('Frozen wall-time budget exceeded; completed unit checkpoints preserved')
}
scalar <- function(x) if(length(x)==0 || is.null(x)) NA else x[1]
clean_reason <- function(x) if(is.null(x)||!length(x)||is.na(x)||!nzchar(x)) '' else as.character(x)
addrow <- function(old,row) { old[[length(old)+1L]] <- as.data.frame(row,stringsAsFactors=FALSE,check.names=FALSE); old }
bindrows <- function(x) if(length(x)) do.call(rbind,x) else data.frame()
gene_list <- function(p,v) unlist(sets[[p]][[v]],use.names=FALSE)
get_case <- function(cases,method,program){
 ix <- which(vapply(cases,function(x){s<-x$summary; identical(s$signature_id,'sig-21426') && identical(s$method,method) && identical(s$cohort,'all') && identical(s$version,'common_raw4') && identical(s$base_model,'M2') && identical(s$program,program)},logical(1)))
 if(length(ix)!=1) stop(paste('Prior support case count',method,program,length(ix)))
 cases[[ix]]
}
base_row <- function(u,method) list(dataset_id=u$dataset_id,unit_id=u$unit_id,donor_id=u$donor_id,method=method)

for(ui in seq_len(nrow(units))){
 deadline()
 u<-units[ui,,drop=FALSE];uid<-u$unit_id;prefix<-paste0('results/per_unit_validated/',uid)
 prep_file<-paste0('inputs/',uid,'/prepare_receipt.json')
 ok<-file.exists(prep_file)
 prep<-if(ok) read_json(prep_file,simplifyVector=TRUE) else list(status='HOLD',reason='input_preparation_missing')
 if(ok && (!identical(prep$status,'PASS') || !identical(prep$protocol_sha256,freeze$protocol_sha256))) stop(paste('Preparation receipt mismatch',uid))
 done<-paste0(prefix,'_receipt.json')
 if(file.exists(done)){
  prior<-read_json(done,simplifyVector=TRUE)
  files<-paste0(prefix,c('_support.csv','_events.csv','_patterns.csv','_rho.csv','_thresholds.csv','_gene_effects.csv','_decomposition.csv'))
  if(identical(prior$protocol_sha256,freeze$protocol_sha256) && identical(prior$analysis_code_md5,code_md5) && identical(prior$normalized_selected_sha256,prep$normalized_selected_sha256) && all(file.exists(files)) && identical(unname(tools::md5sum(files)),unname(unlist(prior$output_md5)))){cat('REUSE_UNIT',uid,'\n');next}
  stop(paste('Incompatible existing analysis checkpoint',uid))
 }
 input_base<-if(u$dataset_id=='Krieger2021_PDAC') '../cross_cancer_state_refinement_20261110' else '../cross_cancer_independent_validation_20261110'
 model_env<-if(u$dataset_id=='Krieger2021_PDAC') old_env else new_env
 input_csv<-paste0(input_base,'/inputs/',uid,'/cells.csv.gz')
 support_path<-paste0(input_base,'/support/',uid,'.rds')
 prev_path<-paste0(input_base,'/models/',uid,'.csv')
 df<-read.csv(gzfile(input_csv),stringsAsFactors=FALSE,check.names=FALSE,na.strings='')
 if(nrow(df)!=u$n_cells)stop(paste('Cell input count mismatch',uid,nrow(df),u$n_cells))
 cases<-readRDS(support_path)
 previous<-read.csv(prev_path,stringsAsFactors=FALSE,check.names=FALSE,na.strings='')
 if(ok){
  con<-file(paste0('inputs/',uid,'/normalized_selected.bin'),'rb')
  vec<-readBin(con,what='double',n=length(genes)*nrow(df),size=8,endian='little');close(con)
  if(length(vec)!=length(genes)*nrow(df)) stop(paste('Truncated normalized matrix',uid))
  Y<-matrix(vec,nrow=length(genes),ncol=nrow(df));rm(vec)
  local_cells<-readLines(paste0('inputs/',uid,'/cell_ids.txt'),encoding='UTF-8')
  if(!identical(as.character(df$cell_id),local_cells)) stop(paste('Prepared cell axis mismatch',uid))
 } else { Y<-NULL }
 support_rows<-event_rows<-pattern_rows<-rho_rows<-threshold_rows<-gene_rows<-decomp_rows<-list()

 for(method in methods){
  deadline()
  b<-base_row(u,method); cs<-lapply(programs,function(p)get_case(cases,method,p));names(cs)<-programs
  prior_status<-vapply(cs,function(a)as.character(a$summary$status),character(1))
  prior_reasons<-vapply(cs,function(a)clean_reason(a$summary$reason),character(1))
  support_same<-all(vapply(cs[-1],function(a)identical(sort(a$support),sort(cs[[1]]$support)),logical(1)))
  input_reason<-if(!ok) 'input_preparation_HOLD' else ''
  joint_reason<-paste(c(input_reason,if(any(prior_status!='eligible_support')) paste0(names(prior_status)[prior_status!='eligible_support'],':',prior_reasons[prior_status!='eligible_support']),if(!support_same)'original_M2_supports_not_identical'),collapse=';')
  joint_reason<-gsub('^;+|;+$','',joint_reason)
  labelcol<-paste0('sig-21426__',method,'__label')
  main_support<-cs[[1]]$support
  ns0<-if(length(main_support))sum(df[[labelcol]][main_support]=='pred_S',na.rm=TRUE) else 0L
  nr0<-if(length(main_support))sum(df[[labelcol]][main_support]=='pred_R',na.rm=TRUE) else 0L
  diagnostics<-list()

  for(p in programs){
   a<-cs[[p]];ss<-a$summary;gg<-gene_list(p,'fixed_full')
   m<-members[match(gg,members$gene),,drop=FALSE]
   if(any(is.na(m$gene)))stop('Gene membership missing')
   reason<-if(!ok) 'input_preparation_HOLD' else if(ss$status!='eligible_support') clean_reason(ss$reason) else ''
   bs<-br<-bprogram<-old_effect<-maxerr<-NA_real_;ns<-nr<-NA_integer_;coef_gene<-raw_gene<-detect_s<-detect_r<-rep(NA_real_,length(gg))
   if(!nzchar(reason)){
    ix<-sort(a$support);d<-df[ix,,drop=FALSE];G<-as.integer(d[[labelcol]]=='pred_S');ns<-sum(G==1L);nr<-sum(G==0L)
    if(any(!d[[labelcol]]%in%c('pred_S','pred_R')) || min(ns,nr)<100L) stop(paste('Unexpected original support',uid,method,p))
    X<-model_env$design(d,ss,a$bases)$X
    if(qr(X)$rank!=ncol(X) || !identical(colnames(X)[2],'G')) stop(paste('Design mismatch',uid,method,p))
    gr<-qr.resid(qr(X[,-2,drop=FALSE]),X[,2]);den<-sum(gr^2)
    if(!is.finite(den)||den/sum((G-mean(G))^2)<.05) stop(paste('Group residual fraction failed',uid,method,p))
    idx<-match(gg,genes);if(anyNA(idx))stop('Missing fixed gene')
    mat<-Y[idx,ix,drop=FALSE]
    coef_gene<-as.vector(mat%*%gr/den)
    raw_gene<-rowMeans(mat[,G==1,drop=FALSE])-rowMeans(mat[,G==0,drop=FALSE])
    detect_s<-rowMeans(mat[,G==1,drop=FALSE]>0);detect_r<-rowMeans(mat[,G==0,drop=FALSE]>0)
    y<-as.numeric(d[[paste0(p,'__common_raw4')]])
    bprogram<-sum(gr*y)/den;bs<-mean(coef_gene);br<-mean(raw_gene)
    old<-previous[previous$plan_id==ss$plan_id & previous$model=='M2',,drop=FALSE]
    if(nrow(old)!=1L || !is.finite(old$effect[1])) stop(paste('Old model unavailable',uid,method,p))
    old_effect<-old$effect[1];maxerr<-max(abs(bs-bprogram),abs(bs-old_effect),abs(colMeans(mat)-y))
    if(maxerr>1e-8){ reason<-paste0('fixed_gene_M2_reconstruction_error_',format(maxerr,digits=12));coef_gene[]<-NA_real_;raw_gene[]<-NA_real_;detect_s[]<-NA_real_;detect_r[]<-NA_real_ }
   }
   status<-if(nzchar(reason))'HOLD' else 'eligible'
   diagnostics[[p]]<-list(status=status,reason=reason,nS=ns,nR=nr,coef=bprogram,old=old_effect,reconstruction_error=maxerr)
   decomp_rows<-addrow(decomp_rows,c(b,list(program=p,status=status,reason=reason,n_S=ns,n_R=nr,n_genes=length(gg),old_M2=old_effect,reconstructed_program_M2=bprogram,sum_gene_contributions=bs,raw_program_difference=br,max_abs_error=maxerr)))
   gene_rows<-addrow(gene_rows,c(b,list(program=p,gene=gg,status=status,reason=reason,n_S=ns,n_R=nr,n_genes_in_program=length(gg),beta_M0=raw_gene,beta_M2=coef_gene,contribution_M0=raw_gene/length(gg),contribution_M2=coef_gene/length(gg),detected_fraction_S=detect_s,detected_fraction_R=detect_r,n_noncycle_programs=m$n_noncycle_programs,shared_across_programs=m$shared_across_programs,oxaliplatin_up=m$oxaliplatin_up,oxaliplatin_down=m$oxaliplatin_down,any11_input=m$any11_input)))
  }
  bad_decomp<-names(diagnostics)[vapply(diagnostics,function(z)z$status!='eligible',logical(1))]
  if(length(bad_decomp)) joint_reason<-paste(c(joint_reason,paste0('program_decomposition_HOLD:',paste(bad_decomp,collapse='|'))),collapse=';')
  joint_reason<-gsub('^;+|;+$','',joint_reason)
  joint_ok<-!nzchar(joint_reason)
  support_rows<-addrow(support_rows,c(b,list(input_status=if(ok)'PASS' else 'HOLD',EMT_status=prior_status['EMT_program'],hypoxia_status=prior_status['hypoxia_program'],apoptosis_status=prior_status['apoptosis_program'],EMT_reason=prior_reasons['EMT_program'],hypoxia_reason=prior_reasons['hypoxia_program'],apoptosis_reason=prior_reasons['apoptosis_program'],original_supports_identical=support_same,n_S=ns0,n_R=nr0,joint_status=if(joint_ok)'eligible' else 'HOLD',joint_reason=joint_reason)))
  if(joint_ok){
   ix<-sort(main_support);d<-df[ix,,drop=FALSE];G<-as.integer(d[[labelcol]]=='pred_S');nS<-sum(G==1);nR<-sum(G==0)
   X<-model_env$design(d,cs[[1]]$summary,cs[[1]]$bases)$X;qrX<-qr(X);gr<-qr.resid(qr(X[,-2,drop=FALSE]),X[,2]);den<-sum(gr^2)
  } else { nS<-ns0;nR<-nr0 }

  for(v in variants){
   v_reason<-joint_reason;scores<-NULL
   sizes<-vapply(programs,function(p)length(gene_list(p,v)),integer(1))
   if(joint_ok && any(sizes==0))v_reason<-'empty_diagnostic_subset'
   if(joint_ok && !nzchar(v_reason)){
    scores<-sapply(programs,function(p){gg<-gene_list(p,v);rowMeans(t(Y[match(gg,genes),ix,drop=FALSE]))})
    scores<-as.matrix(scores);colnames(scores)<-programs
    if(any(!is.finite(scores)))v_reason<-'program_nonfinite'
    if(!nzchar(v_reason) && any(vapply(seq_along(programs),function(j)var(scores[G==1,j])<=1e-12||var(scores[G==0,j])<=1e-12,logical(1))))v_reason<-'program_degenerate_in_at_least_one_group'
   }
   if(!nzchar(v_reason)){
    q25<-apply(scores,2,quantile,probs=.25,type=7,names=FALSE);q75<-apply(scores,2,quantile,probs=.75,type=7,names=FALSE)
    low<-sapply(seq_len(3),function(j)scores[,j]<q25[j]);high<-sapply(seq_len(3),function(j)scores[,j]>q75[j])
    for(j in seq_along(programs)) threshold_rows<-addrow(threshold_rows,c(b,list(variant=v,program=programs[j],status='eligible',reason='',n_genes=sizes[j],n_S=nS,n_R=nR,q25=q25[j],q75=q75[j],n_equal_q25=sum(scores[,j]==q25[j]),n_equal_q75=sum(scores[,j]==q75[j]),n_low_S=sum(low[G==1,j]),n_low_R=sum(low[G==0,j]),n_high_S=sum(high[G==1,j]),n_high_R=sum(high[G==0,j]))))
    for(event in c('joint_low','joint_high')){
     indicator<-if(event=='joint_low')low else high;y<-as.numeric(rowSums(indicator)==3L)
     fS<-mean(y[G==1]);fR<-mean(y[G==0]);ms<-colMeans(indicator[G==1,,drop=FALSE]);mr<-colMeans(indicator[G==0,,drop=FALSE]);eS<-prod(ms);eR<-prod(mr)
     event_reason<-if(var(y[G==1])<=1e-12||var(y[G==0])<=1e-12)'binary_event_zero_variance_in_group' else ''
     cond<-oob<-NA_real_
     if(!nzchar(event_reason)){cond<-sum(gr*y)/den;pred<-as.vector(X%*%qr.coef(qrX,y));oob<-mean(pred<0|pred>1)}
     event_rows<-addrow(event_rows,c(b,list(variant=v,event=event,status=if(nzchar(event_reason))'HOLD_conditional' else 'eligible',reason=event_reason,n_S=nS,n_R=nR,n_event_S=sum(y[G==1]),n_event_R=sum(y[G==0]),fraction_S=fS,fraction_R=fR,raw_S_minus_R=fS-fR,conditional_M2=cond,model_prediction_outside_0_1_fraction=oob,independent_product_S=eS,independent_product_R=eR,observed_minus_product_S=fS-eS,observed_minus_product_R=fR-eR)))
    }
    code<-as.integer(low[,1])*4L+as.integer(low[,2])*2L+as.integer(low[,3])
    for(g in c('pred_S','pred_R')) for(k in 0:7){mask<-if(g=='pred_S')G==1 else G==0; nn<-sum(mask);cnt<-sum(code[mask]==k);pattern_rows<-addrow(pattern_rows,c(b,list(variant=v,group=g,pattern_code=k,EMT_low=as.integer(k%/%4),hypoxia_low=as.integer((k%/%2)%%2),apoptosis_low=as.integer(k%%2),status='eligible',reason='',n_cells=nn,n_pattern=cnt,fraction=cnt/nn)))}
    pairs<-list(c(1L,2L),c(1L,3L),c(2L,3L))
    for(g in c('pred_S','pred_R')) for(pair in pairs){mask<-if(g=='pred_S')G==1 else G==0;x<-scores[mask,pair[1]];y<-scores[mask,pair[2]];reason<-if(length(unique(x))<2 || length(unique(y))<2)'constant_program_score' else '';rr<-if(nzchar(reason))NA_real_ else suppressWarnings(cor(x,y,method='spearman'));rho_rows<-addrow(rho_rows,c(b,list(variant=v,group=g,program_a=programs[pair[1]],program_b=programs[pair[2]],status=if(nzchar(reason))'HOLD' else 'eligible',reason=reason,n_cells=sum(mask),spearman_rho=rr)))}
   } else {
    for(p in programs) threshold_rows<-addrow(threshold_rows,c(b,list(variant=v,program=p,status='HOLD',reason=v_reason,n_genes=sizes[match(p,programs)],n_S=nS,n_R=nR,q25=NA_real_,q75=NA_real_,n_equal_q25=NA_integer_,n_equal_q75=NA_integer_,n_low_S=NA_integer_,n_low_R=NA_integer_,n_high_S=NA_integer_,n_high_R=NA_integer_)))
    for(event in c('joint_low','joint_high')) event_rows<-addrow(event_rows,c(b,list(variant=v,event=event,status='HOLD',reason=v_reason,n_S=nS,n_R=nR,n_event_S=NA_integer_,n_event_R=NA_integer_,fraction_S=NA_real_,fraction_R=NA_real_,raw_S_minus_R=NA_real_,conditional_M2=NA_real_,model_prediction_outside_0_1_fraction=NA_real_,independent_product_S=NA_real_,independent_product_R=NA_real_,observed_minus_product_S=NA_real_,observed_minus_product_R=NA_real_)))
    for(g in c('pred_S','pred_R')) for(k in 0:7) pattern_rows<-addrow(pattern_rows,c(b,list(variant=v,group=g,pattern_code=k,EMT_low=as.integer(k%/%4),hypoxia_low=as.integer((k%/%2)%%2),apoptosis_low=as.integer(k%%2),status='HOLD',reason=v_reason,n_cells=if(g=='pred_S')nS else nR,n_pattern=NA_integer_,fraction=NA_real_)))
    for(g in c('pred_S','pred_R')) for(pair in list(c(1L,2L),c(1L,3L),c(2L,3L))) rho_rows<-addrow(rho_rows,c(b,list(variant=v,group=g,program_a=programs[pair[1]],program_b=programs[pair[2]],status='HOLD',reason=v_reason,n_cells=if(g=='pred_S')nS else nR,spearman_rho=NA_real_)))
   }
  }
 }
 outputs<-list(support=support_rows,events=event_rows,patterns=pattern_rows,rho=rho_rows,thresholds=threshold_rows,gene_effects=gene_rows,decomposition=decomp_rows)
 expected<-c(support=2,events=16,patterns=128,rho=48,thresholds=24,gene_effects=1086,decomposition=6)
 for(nm in names(outputs)){
  result<-bindrows(outputs[[nm]])
  if(nrow(result)!=expected[[nm]])stop(paste('Unexpected output row count',uid,nm,nrow(result),expected[[nm]]))
  write.csv(result,paste0(prefix,'_',nm,'.csv'),row.names=FALSE,na='')
 }
 files<-paste0(prefix,c('_support.csv','_events.csv','_patterns.csv','_rho.csv','_thresholds.csv','_gene_effects.csv','_decomposition.csv'))
 write_json(list(unit_id=uid,dataset_id=u$dataset_id,protocol_sha256=freeze$protocol_sha256,analysis_code_md5=code_md5,normalized_selected_sha256=if(ok)prep$normalized_selected_sha256 else '',output_md5=unname(tools::md5sum(files)),created_utc=format(Sys.time(),tz='UTC',usetz=TRUE),no_P_q_or_CI=TRUE),done,auto_unbox=TRUE,pretty=TRUE)
 cat('ANALYZED',u$dataset_id,uid,'joint_eligible_methods',sum(bindrows(support_rows)$joint_status=='eligible'),'\n');flush.console()
 rm(Y,df);gc(verbose=FALSE)
}
cat('ALL_UNIT_ANALYSES_COMPLETE\n')
