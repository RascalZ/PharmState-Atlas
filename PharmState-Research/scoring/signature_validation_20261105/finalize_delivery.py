from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from recorded_paths import recorded_path
import sys,json,hashlib,datetime
R=Path(__file__).resolve().parent;P=R.parents[2];DEP=P/'PharmState-Research/expression/GSE217956'
sys.path.insert(0,str(DEP/'.validation_deps'));sys.path.insert(0,str(DEP/'.scipy_compat'))
import numpy as np,pandas as pd
from scipy.stats import spearmanr
def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
    return h.hexdigest()
freeze=json.loads((R/'protocol_freeze.json').read_text(encoding='utf-8'))
assert sha(R/'protocol.json')==freeze['protocol_sha256']
assert sha(R/'signatures.json')==freeze['signatures_sha256']
for item in freeze['inputs']:assert sha(recorded_path(item['path']))==item['sha256']
raw=pd.read_csv(R/'figure_source_72_pairs.csv');results=pd.read_csv(R/'correlations_primary_signatures.csv');glob=pd.read_csv(R/'global_validation.csv')
assert len(raw)==72 and raw.pdo_id.nunique()==12 and raw.drug.nunique()==6
assert not raw.duplicated(['pdo_id','drug']).any()
for endpoint in ['proliferation_inhibition_AUC','death_AUC']:
    for method in ['ucell_signed','bcs']:
        rs=[]
        for drug,f in raw.groupby('drug'):
            rho=spearmanr(f[method],f[endpoint]).statistic
            reported=results[(results.drug==drug)&(results.method==method)&(results.endpoint==endpoint)].spearman_rho.iloc[0]
            assert np.isclose(rho,reported,atol=1e-12);rs.append(rho)
        report=glob[(glob.method==method)&(glob.endpoint==endpoint)].mean_spearman_rho.iloc[0]
        assert np.isclose(np.mean(rs),report,atol=1e-12)
assert all(glob.bootstrap_undefined==0)
cross=json.loads((R/'algorithm_crosscheck.json').read_text(encoding='utf-8'));assert cross['status']=='PASS'
scored=json.loads((R/'scoring_complete.json').read_text(encoding='utf-8'));assert scored['n_cells']==46693
out={'status':'PASS_DELIVERY_AND_NUMERICAL_CHECKS','n_PDO':12,'n_drugs':6,'n_measured_pairs':72,'n_cells':46693,'n_signature_sources':11,'protocol_unchanged':True,'frozen_small_inputs_unchanged':True,'joined_pairs_vs_scipy_correlations':'PASS','all_global_correlations_reconciled':True,'undefined_bootstraps':0,'algorithm_crosscheck':'PASS','scientific_decision':json.loads((R/'decision.json').read_text(encoding='utf-8'))['status'],'active_project_gate':json.loads((P/'PharmState-Research/current_repair_release.json').read_text(encoding='utf-8'))['scientific_method_gate']}
(R/'delivery_validation.json').write_text(json.dumps(out,indent=2),encoding='utf-8')
files=[]
for path in sorted(R.rglob('*')):
    if path.is_file() and path.name!='delivery_manifest.json':
        files.append({'path':str(path.relative_to(R)),'bytes':path.stat().st_size,'sha256':sha(path)})
(R/'delivery_manifest.json').write_text(json.dumps({'completed_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'n_files':len(files),'files':files},ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(out,indent=2));print('Delivery files',len(files))
