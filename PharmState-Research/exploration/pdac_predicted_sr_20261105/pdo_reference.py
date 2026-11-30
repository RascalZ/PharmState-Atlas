from pathlib import Path
import sys,json,hashlib
R=Path(__file__).resolve().parent;P=R.parents[2];D=P/'PharmState-Research/expression/GSE217956';sys.path[:0]=[str(D/'.validation_deps'),str(D/'.scipy_compat')]
import numpy as np,pandas as pd
from scipy.stats import spearmanr
scorepath=P/'PharmState-Research/scoring/signature_validation_20261105/PDO_signature_scores.csv';refpath=P/'NEW/results/pilot_pdac_v2/analysis_v1/predictions_with_measured_response.csv'
s=pd.read_csv(scorepath);s=s[s.primary_signature];r=pd.read_csv(refpath)[['branch','pdo_id','drug','predicted_sensitivity']];assert not r.duplicated(['branch','pdo_id','drug']).any()
rows=[];values=[]
for (branch,drug),a in r.groupby(['branch','drug']):
 m=a.merge(s[s.drug.eq(drug)][['pdo_id','ucell_signed','bcs']],on='pdo_id',validate='one_to_one');assert len(m)==12;values.append(m)
 for method in ['ucell_signed','bcs']:rows.append(dict(branch=branch,drug=drug,signature_method=method,n_PDO=12,Spearman=float(spearmanr(m.predicted_sensitivity,m[method]).statistic)))
pd.DataFrame(rows).to_csv(R/'summaries/PDO_model_reference_correlations.csv',index=False);pd.concat(values).to_csv(R/'summaries/PDO_model_reference_values.csv',index=False)
for d in sorted(s.drug.unique()):
 a=s[s.drug.eq(d)];print('PDO score agreement',d,round(spearmanr(a.ucell_signed,a.bcs).statistic,3))
(R/'summaries/PDO_reference_provenance.json').write_text(json.dumps({'purpose':'Same-PDO expression-model reference only; no cell-level labels, no response validation rerun. All four previously fixed preprocessing branches retained; no winner selection.','input_hashes':{str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in [scorepath,refpath]},'n_correlation_rows':len(rows)},ensure_ascii=False,indent=2),encoding='utf-8')
st=pd.read_csv(R/'summaries/stability_summary.csv');print('\nPRIMARY METHOD AGREEMENT');print(st[st.kind.eq('method')&st.primary_signature][['drug','rho_median','S_jaccard_median','R_jaccard_median']].to_string(index=False));print('\nSOURCE SENSITIVITY');print(st[st.kind.eq('source')][['drug','comparison','rho_median']].to_string(index=False))
ann=pd.read_csv(R/'summaries/annotation_counts.csv');print('\nLINEAGES');print(ann[ann.field.eq('lineage_evidence')].groupby('category').n_cells.sum().to_string())
ef=pd.read_csv(R/'summaries/patient_effect_statistics.csv');print('\nPATIENT PROGRAMS UCell');print(ef[ef.method.eq('ucell_signed')&ef.kind.eq('program')][['drug','feature','mean_S_minus_R','BH_family_FDR','n_PDO_positive']].to_string(index=False))
