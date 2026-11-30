from common import *
import shutil
for x in ['support_lib.R','prepare_support.R','fit_models.R']:shutil.copy2(PREV/x,R/x)
override='''
# New cohort selection/panel only; preflight, spline basis, fit and support unchanged.
make_specs<-function(unit){
 rows<-list();i<-0
 for(cohort in if(unit$dataset_id=='GSE185214')c('all','author_malignant') else 'all')for(v in if(cohort=='all')versions else versions[1])for(s in sids)for(m in methods){
  for(pr in if(s=='sig-21426')programs else programs[1])for(mod in if(pr=='cycle_program')c('M0','M1') else c('M0','M1','M2')){
   i<-i+1;rows[[i]]<-list(plan_id=paste(unit$unit_id,cohort,v,s,m,pr,mod,sep='__'),unit_id=unit$unit_id,dataset_id=unit$dataset_id,donor_id=unit$donor_id,stratum=unit$stratum,cohort=cohort,version=v,signature_id=s,method=m,program=pr,base_model=mod)
  }
 };rows
}
'''
with (R/'support_lib.R').open('a',encoding='utf-8') as f:f.write(override)
save(R/'checks/model_code_provenance.json',{'utc':now(),'reused_estimator':'unchanged preflight(), design(), basis(), fit_case() from prior task','changed':'make_specs() only selects two new studies and pre-frozen 6 endpoints; no old input execution','files':[{'source':str(PREV/x),'source_sha256':sha(PREV/x),'local':x,'local_sha256':sha(R/x)} for x in ['support_lib.R','prepare_support.R','fit_models.R']]})
print('MODEL_CODE_READY')
