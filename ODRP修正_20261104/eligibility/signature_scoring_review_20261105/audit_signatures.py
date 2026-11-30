from pathlib import Path
import csv, json, io, zipfile, collections, statistics, hashlib, datetime

ROOT=Path(__file__).resolve().parent
PROJECT=ROOT.parents[2]
INPUT=ROOT.parent/'r1_input_completion_20261105'

def read_csv(path):
    with path.open(encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))
def write_csv(name,rows):
    with (ROOT/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def save_json(name,obj): (ROOT/name).write_text(json.dumps(obj,ensure_ascii=False,indent=2),encoding='utf-8')

ssc=json.loads((ROOT/'beyondcell_SSc_export.json').read_text(encoding='utf-8'))
ids={x['IDs']:x for x in read_csv(ROOT/'beyondcell_drugInfo_IDs.csv')}
signatures=[]
for key,arms in ssc['genelist'].items():
    d=ids[key]
    signatures.append(dict(library='Beyondcell_SSc',signature_id=key,drug=d['preferred.drug.names'],study=d['studies'],cid=d['PubChem.CIDs'],original_id=d['original.IDs'],up=arms['up'],down=arms['down']))

zip_path=PROJECT/'NEW/methods/signatures/local_frozen_20261104/sens_resi_druginfo.zip'
with zipfile.ZipFile(zip_path) as z:
    drug_info=list(csv.DictReader(io.TextIOWrapper(z.open('sens_resi_druginfo/Sens_Resi druginfo.txt'),encoding='utf-8-sig'),delimiter='\t'))
    drug_lookup=collections.defaultdict(list)
    for row in drug_info: drug_lookup[row['Drug'].casefold()].append(row)
    arms={}
    for name,member in [('up','Sensitivity gene.csv'),('down','Resistance gene.csv')]:
        table=list(csv.reader(io.TextIOWrapper(z.open('sens_resi_druginfo/'+member),encoding='utf-8-sig')))
        headers=table[0]
        assert len(set(headers))==len(headers)
        assert all(len(row)==len(headers) for row in table[1:])
        arms[name]={h:[row[i].strip() for row in table[1:] if row[i].strip() not in ('','NA','NaN','nan')] for i,h in enumerate(headers)}
    assert set(arms['up'])==set(arms['down'])
    for i,name in enumerate(arms['up']):
        matches=drug_lookup[name.casefold()]
        cid=';'.join(sorted({x['cid'] for x in matches if x['cid']}))
        signatures.append(dict(library='RNAactDrug_local_frozen',signature_id=f'local_col_{i+1:04d}',drug=name,study='RNAactDrug_pooled_source_not_resolved_per_signature',cid=cid,original_id=name,up=arms['up'][name],down=arms['down'][name]))

# Pure feature-name audit. No cell expression, score or response outcome is used.
features={}
files={'GSE141946':'GSE141946','GSE173278':'GSE173278_raw','GSE120065':'GSE120065','Krieger2021_PDAC':'Krieger2021_PDAC','GSE202263':'GSE202263'}
for ds,file in files.items():
    rows=read_csv(INPUT/'feature_annotations'/f'{file}_features.csv')
    counts=collections.Counter(x['source_symbol'] for x in rows if x['source_symbol'])
    native={s for s,n in counts.items() if n==1}
    mapped={x['approved_symbol'] for x in rows if x['one_to_one_annotation_eligible']=='True' and x['approved_symbol']}
    features[ds]=(native,mapped)

coverage=[];catalog=[]
for sig in signatures:
    arms={a:set(sig[a]) for a in ('up','down')}
    catalog.append({k:v for k,v in sig.items() if k not in ('up','down')} | {'up_n':len(arms['up']),'down_n':len(arms['down']),'up_down_overlap':len(arms['up']&arms['down']),'up_duplicate_entries':len(sig['up'])-len(arms['up']),'down_duplicate_entries':len(sig['down'])-len(arms['down'])})
    for ds,(native,mapped) in features.items():
        row={'dataset':ds,'library':sig['library'],'signature_id':sig['signature_id'],'drug':sig['drug'],'study':sig['study']}
        for a,genes in arms.items():
            row[a+'_n']=len(genes)
            row[a+'_native_unique_n']=len(genes&native)
            row[a+'_native_unique_fraction']=len(genes&native)/len(genes) if genes else 0
            row[a+'_approved_axis_exact_n']=len(genes&mapped)
            row[a+'_missing_or_duplicate_native']=';'.join(sorted(genes-native))
        row['both_native_ge80pct']=all(row[a+'_native_unique_fraction']>=.8 for a in arms)
        row['both_native_ge90pct']=all(row[a+'_native_unique_fraction']>=.9 for a in arms)
        row['both_native_ge95pct']=all(row[a+'_native_unique_fraction']>=.95 for a in arms)
        coverage.append(row)

summary=[]
for ds in files:
    for lib in ('Beyondcell_SSc','RNAactDrug_local_frozen'):
        c=[x for x in coverage if x['dataset']==ds and x['library']==lib]
        fractions=[min(x['up_native_unique_fraction'],x['down_native_unique_fraction']) for x in c]
        summary.append(dict(dataset=ds,library=lib,n_signatures=len(c),min_weaker_arm_native_fraction=min(fractions),median_weaker_arm_native_fraction=statistics.median(fractions),both_ge80pct=sum(x['both_native_ge80pct'] for x in c),both_ge90pct=sum(x['both_native_ge90pct'] for x in c),both_ge95pct=sum(x['both_native_ge95pct'] for x in c)))

# Identity-only matching: exact preferred names or an explicit pre-existing generic-name synonym;
# no salt/parent conversion, no active metabolite substitution, no combination matching.
# The CID lookup below is transcribed from author metadata, NOT an independent PubChem query.
measured={'5-fu':('FLUOROURACIL','3385'),'erlotinib':('ERLOTINIB','176870'),'gemcitabine':('GEMCITABINE','60750'),'irinotecan':('IRINOTECAN','60838'),'oxaliplatin':('OXALIPLATIN','9887053'),'paclitaxel':('PACLITAXEL','36314')}
matched=[]
for drug,(name,cid) in measured.items():
    for sig in signatures:
        exact=sig['drug'].upper() in {name,drug.upper()}
        if exact:
            c=next(x for x in coverage if x['dataset']=='Krieger2021_PDAC' and x['library']==sig['library'] and x['signature_id']==sig['signature_id'])
            matched.append(dict(measured_drug=drug,library=sig['library'],signature_id=sig['signature_id'],signature_drug=sig['drug'],study=sig['study'],signature_cid=sig['cid'],expected_parent_cid=cid,cid_concordant=sig['cid']==cid,identity_status='name_and_author_supplied_CID_concordant' if sig['cid']==cid else 'name_candidate_only',up_n=c['up_n'],down_n=c['down_n'],up_native_unique_fraction=c['up_native_unique_fraction'],down_native_unique_fraction=c['down_native_unique_fraction']))

write_csv('signature_catalog.csv',catalog)
write_csv('signature_feature_coverage.csv',coverage)
write_csv('coverage_summary.csv',summary)
write_csv('pdac_measured_drug_matches.csv',matched)
save_json('signature_gene_sets.json',signatures)
audit={'date':datetime.datetime.now(datetime.timezone.utc).isoformat(),'beyondcell_commit':'30d986a3353bc8c9d7c57d25d820ef683f1656a9','beyondcell_inverse_score':ssc['inverse.score'],'beyondcell_signature_count':len(ssc['genelist']),'beyondcell_studies':dict(collections.Counter(x['study'] for x in signatures if x['library']=='Beyondcell_SSc')),'beyondcell_distinct_preferred_names':len({x['drug'] for x in signatures if x['library']=='Beyondcell_SSc'}),'beyondcell_distinct_nonempty_cid_strings':len({x['cid'] for x in signatures if x['library']=='Beyondcell_SSc' and x['cid']}),'RNAactDrug_local_signature_columns':sum(x['library']=='RNAactDrug_local_frozen' for x in signatures),'RNAactDrug_zip_sha256':hashlib.sha256(zip_path.read_bytes()).hexdigest(),'thresholds':'80/90/95% are descriptive diagnostic bins, not validated scientific acceptance criteria','coverage':'Case-sensitive exact native unique symbols. HGNC approved-axis exact counts separately reported, not silently combined. Feature-axis presence is NOT cell-level detection. Duplicate source symbols excluded. No matrices changed.','predictions_computed':False,'drug_identity':'Generic-name matches annotated with author-supplied CIDs. Expected CID lookup is transcribed from the author metadata, NOT an independent PubChem verification. Verify formulation/assay provenance before pooling endpoints. Combinations and active metabolites excluded.'}
save_json('audit_summary.json',audit)
print(json.dumps(audit,ensure_ascii=True,indent=2))
print(json.dumps(summary,ensure_ascii=True,indent=2))
print('PDAC drug matches',len(matched))
