from common import *
import gc,time,shutil
for name in ['assets','evidence','cache','logs','scores','pseudobulk','runs','tables','figures']:(R/name).mkdir(exist_ok=True)
event('existing_evidence_and_matching_features','started',['statistical-analysis','get-available-resources'],[str(SYN),str(SCO)],['evidence/','assets/gene_matching_features.csv'],'Existing results only; raw expression summaries used solely to specify matching, before randomized controls.')
manifest=[]
oldhashes={a['path'].replace('\\','/'):a['sha256'] for a in json.loads((SCO/'delivery_manifest.json').read_text(encoding='utf-8'))['files']}
def record(p,expected=None):
 h=sha(p)
 if expected:assert h==expected,(p,'hash mismatch')
 manifest.append(dict(path=str(p),sha256=h))
for rel in ['AGENTS.md','PharmState-Research/README.md','PharmState-Research/current_repair_release.json','PharmState-Research/cohort/eligibility_errata_20261104.json','PharmState-Research/progress/r4_second_association_handoff_20261106.md','PharmState-Research/eligibility/r1_input_completion_20261105/input_release.json','PharmState-Research/supervision/registry.json','PharmState-Research/supervision/POLICY.md']:record(P/rel)
for f in ['drug_signatures.json','state_programs.json','h.all.v2025.1.Hs.symbols.gmt']:
 record(OLD/'assets'/f);shutil.copyfile(OLD/'assets'/f,R/'assets'/f)
for f in ['protocol.json','protocol_freeze.json','acceptance.json','run_de.R','run_pathways.R','prepare_groups.py']:record(OLD/f)
for f in ['protocol.json','run_scoring.py','score_ucell.R','decision.json','delivery_manifest.json']:record(SCO/f)
for a in json.loads((SYN/'delivery_manifest.json').read_text(encoding='utf-8'))['files']:record(SYN/a['path'],a['sha256'])
meta=pd.read_csv(META);record(META);assert len(meta)==12 and meta.donor_id.nunique()==12
meta.to_csv(R/'assets/PDO_metadata.csv',index=False)
allsig=json.loads((R/'assets/drug_signatures.json').read_text(encoding='utf-8'));sigs=[s for s in allsig if s['measured_drug']=='paclitaxel'];assert [s['signature_id'] for s in sigs]==['sig-20980','sig-21250']
genes=(SCO/'inputs'/meta.source_id.iloc[0]/'genes.txt').read_text(encoding='utf-8').splitlines();native=set(genes)
other=set(g for s in allsig if s['measured_drug']!='paclitaxel' for g in s['up']+s['down'])
rows=[]
for g in genes:
 a=[]
 for s in sigs:a.append(1 if g in s['up'] else (-1 if g in s['down'] else 0))
 rows.append(dict(gene=g,CTRP_arm=a[0],PRISM_arm=a[1],other9_input=g in other,template_paclitaxel=any(a)))
features=pd.DataFrame(rows)
start=time.monotonic()
for m in meta.itertuples():
 sid=m.source_id
 for name in ['x.bin','i.bin','p.bin','genes.txt','cells.txt','cell_metadata.csv','cell_scores.csv.gz']:
  p=SCO/'inputs'/sid/name;record(p,oldhashes[f'inputs/{sid}/{name}'])
 X,gg,cells=readX(sid);assert gg==genes
 annfile=OLD/'by_PDO'/sid/'cell_annotations.csv.gz';record(annfile);ann=pd.read_csv(annfile);assert ann.cell.tolist()==cells
 totals=np.asarray(X.sum(axis=0)).ravel();assert np.array_equal(totals,ann.n_counts)
 Y=X.copy();Y.data=np.log1p(Y.data*np.repeat(10000/totals,np.diff(Y.indptr)))
 mu=np.asarray(Y.mean(axis=1)).ravel();var=np.asarray(Y.multiply(Y).mean(axis=1)).ravel()-mu**2
 det=np.asarray((X>0).mean(axis=1)).ravel();cy=ann.cycle_program.to_numpy();center=cy-cy.mean()
 cov=np.asarray(Y@center).ravel()/len(cy);den=np.sqrt(np.maximum(var,0))*np.std(cy)
 corr=np.divide(cov,den,out=np.zeros_like(cov),where=den>1e-12)
 for key,value in [('mean_logCP10k',mu),('detection_fraction',det),('cycle_correlation',corr)]:features[f'{key}__{m.pdo_id}']=value
 print('INPUT_FEATURES',sid,len(cells),round(time.monotonic()-start,1),flush=True)
 del X,Y,ann;gc.collect()
for k in ['mean_logCP10k','detection_fraction','cycle_correlation']:features[k]=features[[k+'__'+p for p in meta.pdo_id]].mean(axis=1)
features['n_PDO_detected']=(features[['detection_fraction__'+p for p in meta.pdo_id]]>0).sum(axis=1)
features.to_csv(R/'assets/gene_matching_features.csv',index=False)
jsave(R/'assets/real_signature_coverage.json',[dict(signature_id=s['signature_id'],study=s['study'],original_up=len(s['up']),original_down=len(s['down']),native_up=len(native&set(s['up'])),native_down=len(native&set(s['down'])),missing_up=sorted(set(s['up'])-native),missing_down=sorted(set(s['down'])-native)) for s in sigs])
# Existing evidence only: selected genes are not independently inferred within each PDO.
paths=pd.read_csv(OLD/'summaries/all_pathways.csv.gz');pa=paths[paths.drug.eq('paclitaxel')&paths.pathway.isin(['HALLMARK_E2F_TARGETS','HALLMARK_G2M_CHECKPOINT'])&paths.family.isin(['primary_U25','primary_source_bcs_q25','alternative_source_ucell_signed','alternative_source_bcs'])].copy();assert len(pa)==16
pa.to_csv(R/'evidence/existing_16_pathway_results.csv',index=False)
gene_rows=[];pdo_rows=[]
for a in pa.itertuples():
 f=OLD/'DE_FDR'/(a.analysis_id+'.csv.gz');record(f);de=pd.read_csv(f).set_index('gene');names=str(a.leadingEdge).split(';')
 for g in names:
  row=de.loc[g].to_dict();row.update(gene=g,analysis_id=a.analysis_id,mode=a.mode,pathway=a.pathway,NES=a.NES,pathway_pooled_FDR=a.pooled_family_FDR,source=str(f));gene_rows.append(row)
 if a.family=='primary_U25':
  f=OLD/'DE'/(a.analysis_id+'.paired_effects.csv.gz');record(f);pp=pd.read_csv(f).set_index('gene').loc[names]
  for pdo in pp.columns:pdo_rows.append(dict(analysis_id=a.analysis_id,mode=a.mode,pathway=a.pathway,pdo_id=pdo,leading_edge_genes=len(names),mean_paired_logCPM_of_selected_leading_edge=float(pp[pdo].mean()),n_genes_positive=int((pp[pdo]>0).sum()),n_genes_negative=int((pp[pdo]<0).sum()),interpretation='Post-selected leading-edge descriptive contribution, not per-PDO enrichment or replication'))
pd.DataFrame(gene_rows).to_csv(R/'evidence/existing_leading_edge_gene_support.csv',index=False)
pd.DataFrame(pdo_rows).to_csv(R/'evidence/existing_primary_PDO_contributions.csv',index=False)
for f,filtercol in [('grouping_stability.csv','drug'),('summaries/contrast_vs_main_concordance.csv','drug')]:
 z=pd.read_csv(OLD/f);z[z.drug.eq('paclitaxel')].to_csv(R/'evidence'/Path(f).name,index=False);record(OLD/f)
pd.DataFrame([dict(layer='cell_order_and_group',existing='12 PDO source rho and S/R Jaccard in grouping_stability.csv',gap='Same PDOs and cells; no independent study replication'),dict(layer='gene_effects',existing='All four views: pooled effect, 12-PDO sign count, detected count support, old LOO mean bounds; primary has per-PDO gene differences',gap='Per-PDO values for other three views and pathway LOO refits not previously available'),dict(layer='pathway_enrichment',existing='16 pooled pathway results and exact leading edges; primary selected-gene PDO contributions',gap='Pooled NES is not 12 individual PDO replications; actual LOO DE+enrichment requires newly recorded analysis')]).to_csv(R/'evidence/layered_evidence_and_gaps.csv',index=False)
jsave(R/'input_manifest.json',{'created_utc':now(),'files':list({x['path']:x for x in manifest}.values()),'raw_data_modified':False})
event('existing_evidence_and_matching_features','completed',['statistical-analysis','get-available-resources'],['input_manifest.json'],['evidence/','assets/gene_matching_features.csv'],'12 PDO input hashes verified; 16 pooled pathway records retained; gaps distinguished from positive evidence. Features are equal-PDO averages, not cell-weighted; no randomized scores yet.')
print('PREPARED',features.shape,features.template_paclitaxel.sum(),flush=True)
