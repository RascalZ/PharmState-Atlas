from common import *
from collections import Counter
cfg=json.loads((R/'protocol.json').read_text(encoding='utf-8'))
assert sha(R/'protocol.json')==json.loads((R/'protocol_freeze.json').read_text())['sha256']
sigs=json.loads((R/'assets/control_signatures.json').read_text())
mapping=pd.read_csv(R/'assets/control_gene_mapping.csv.gz')
feat=pd.read_csv(R/'assets/gene_matching_features.csv').set_index('gene')
print('MAPPING_COLUMNS',mapping.columns.tolist(),flush=True)
print('FEATURE_COLUMNS',feat.columns.tolist(),flush=True)
real=sigs[:2]; others=set(json.loads((R/'assets/other9_input_genes.json').read_text())) & set(feat.index)
def pattern(ss):
    gg=set(g for s in ss for arm in ['up','down'] for g in s[arm])
    return Counter(tuple(g in s[arm] for s in ss for arm in ['up','down'])+(g in others,) for g in gg)
rp=pattern(real); native=set(g for s in real for arm in ['up','down'] for g in s[arm])
records=[]
maps={p:z for p,z in mapping.groupby('pair_id')}
def coverage_category(v):return np.select([v==0,v<=5,v<=11],[0,1,2],default=3)
for k in range(2,len(sigs),2):
    ss=sigs[k:k+2]; union=set(g for s in ss for arm in ['up','down'] for g in s[arm])
    assert ss[0]['pair_id']==ss[1]['pair_id']
    assert len(union)==len(native)==922 and not union.intersection(native)
    assert pattern(ss)==rp
    assert len(union|others)==4073
    z=maps[ss[0]['pair_id']]
    assert len(z)==922 and set(z.original_gene)==native and z.random_gene.is_unique and set(z.random_gene)==union
    orig=feat.loc[z.original_gene]; rand=feat.loc[z.random_gene]
    assert np.array_equal(coverage_category(orig.n_PDO_detected.to_numpy()),coverage_category(rand.n_PDO_detected.to_numpy()))
    assert np.array_equal(orig.other9_input.to_numpy(),rand.other9_input.to_numpy())
    for s,t in zip(ss,real):
        assert all(len(s[a])==len(t[a])==len(set(s[a])) for a in ['up','down'])
    records.append(dict(pair_id=ss[0]['pair_id'],family=ss[0]['family'],joint_source_arm_and_other9_pattern_exact=True,n_union=len(union),all_input_native_n=len(union|others)))
pd.DataFrame(records).to_csv(R/'tables/structural_control_checks.csv',index=False)
jsave(R/'control_structure_audit.json',dict(utc=now(),status='PASS',n_pairs=len(records),n_native_real=922,n_all_input_native=4073,protocol_sha256=sha(R/'protocol.json'),mapping_sha256=sha(R/'assets/control_gene_mapping.csv.gz'),signatures_sha256=sha(R/'assets/control_signatures.json')))
event('structural_control_audit','completed',['statistical-analysis'],['assets/control_signatures.json','assets/control_gene_mapping.csv.gz'],['control_structure_audit.json','tables/structural_control_checks.csv'],'All398 random pairs preserve exact joint source/sign-arm membership counts and other9 overlap; all real paclitaxel genes excluded from controls. Covariate balance separately frozen and checked before score outcomes.')
