from __future__ import annotations

import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

TASK=Path(__file__).resolve().parents[1]
OUT=TASK/'results'
UNIT_DIR=OUT/'per_unit_validated'


def sha(path: Path,kind='sha256') -> str:
    h=hashlib.new(kind)
    with path.open('rb') as f:
        for block in iter(lambda:f.read(4*1024*1024),b''):h.update(block)
    return h.hexdigest()


def tocsv(df: pd.DataFrame,name: str) -> None:
    df.to_csv(OUT/name,index=False,encoding='utf-8-sig')


def main() -> None:
    protocol=json.loads((TASK/'protocol.json').read_text(encoding='utf-8'))
    freeze=json.loads((TASK/'checks/freeze_receipt.json').read_text(encoding='utf-8'))
    assert sha(TASK/'protocol.json')==freeze['protocol_sha256']
    assert sha(TASK/'inputs/frozen_units.csv')==protocol['unit_manifest_sha256']
    ascii_receipt=json.loads((TASK/'checks/units_ascii_receipt.json').read_text(encoding='utf-8'))
    assert ascii_receipt['source_frozen_units_sha256']==protocol['unit_manifest_sha256']
    assert sha(TASK/'inputs/units_ascii.csv')==ascii_receipt['ascii_units_sha256']
    frozen=pd.read_csv(TASK/'inputs/frozen_units.csv',keep_default_na=False)
    units=pd.read_csv(TASK/'inputs/units_ascii.csv',keep_default_na=False)
    assert units[['dataset_id','unit_id','donor_id','n_cells']].equals(frozen[['dataset_id','unit_id','donor_id','n_cells']])
    assert len(units)==16 and units.donor_id.nunique()==16
    script_md5=sha(TASK/'scripts/analyze_donors.R','md5')
    parts={name:[] for name in ['support','events','patterns','rho','thresholds','gene_effects','decomposition']}
    expected={'support':2,'events':16,'patterns':128,'rho':48,'thresholds':24,'gene_effects':1086,'decomposition':6}
    for u in units.itertuples():
        prefix=UNIT_DIR/u.unit_id
        receipt=json.loads(Path(str(prefix)+'_receipt.json').read_text(encoding='utf-8'))
        prep=json.loads((TASK/'inputs'/u.unit_id/'prepare_receipt.json').read_text(encoding='utf-8'))
        assert receipt['unit_id']==u.unit_id and receipt['protocol_sha256']==freeze['protocol_sha256']
        assert receipt['analysis_code_md5']==script_md5 and receipt['normalized_selected_sha256']==prep['normalized_selected_sha256']
        files=[Path(str(prefix)+'_'+name+'.csv') for name in parts]
        assert [sha(p,'md5') for p in files]==receipt['output_md5']
        for name,p in zip(parts,files):
            x=pd.read_csv(p);assert len(x)==expected[name] and x.unit_id.eq(u.unit_id).all();parts[name].append(x)
    allframes={k:pd.concat(v,ignore_index=True) for k,v in parts.items()}
    support=allframes['support'];events=allframes['events'];patterns=allframes['patterns'];rhos=allframes['rho'];threshold=allframes['thresholds'];gene=allframes['gene_effects'];decomp=allframes['decomposition']
    assert len(support)==32 and len(events)==256 and len(patterns)==2048 and len(rhos)==768 and len(threshold)==384 and len(gene)==17376 and len(decomp)==96
    assert not support.duplicated(['unit_id','method']).any()
    eligible=decomp[decomp.status.eq('eligible')]
    assert len(eligible)>0 and (eligible.max_abs_error<=1e-8).all()
    assert np.max(np.abs(eligible.old_M2-eligible.sum_gene_contributions))<=1e-8
    group_keys=['dataset_id','unit_id','donor_id','method','program']
    gsum=gene[gene.status.eq('eligible')].groupby(group_keys,dropna=False)['contribution_M2'].sum().rename('gene_sum').reset_index()
    check=eligible.merge(gsum,on=group_keys,validate='one_to_one')
    assert len(check)==len(eligible) and np.max(np.abs(check.old_M2-check.gene_sum))<=1e-8
    ok=events[events.status.isin(['eligible','HOLD_conditional'])]
    assert np.allclose(ok.fraction_S,ok.n_event_S/ok.n_S) and np.allclose(ok.fraction_R,ok.n_event_R/ok.n_R)
    assert np.allclose(ok.raw_S_minus_R,ok.fraction_S-ok.fraction_R)
    validpatterns=patterns[patterns.status.eq('eligible')]
    grouped=validpatterns.groupby(['unit_id','method','variant','group'],as_index=False).agg(n_pattern_sum=('n_pattern','sum'),n_cells=('n_cells','first'))
    assert (grouped.n_pattern_sum==grouped.n_cells).all()
    low=ok[ok.event.eq('joint_low')]
    for group,col in [('pred_S','n_event_S'),('pred_R','n_event_R')]:
        seven=validpatterns[(validpatterns.group==group)&(validpatterns.pattern_code==7)]
        chk=low.merge(seven,on=['unit_id','method','variant'],suffixes=('','_pattern'),validate='one_to_one')
        assert len(chk)==len(low) and (chk[col]==chk.n_pattern).all()
    assert events.loc[events.status.eq('HOLD'),'n_event_S'].isna().all()

    names={'support':'供者共同支持与不可比较表.csv','events':'逐供者共现完整表.csv','patterns':'三程序低位八种组合完整表.csv','rho':'程序两两相关完整表.csv','thresholds':'逐供者分位线与边界表.csv','gene_effects':'逐供者逐基因贡献完整表.csv','decomposition':'程序效应逐基因分解核对.csv'}
    for k,name in names.items():tocsv(allframes[k],name)
    tocsv(events,'event_data.csv')
    tocsv(support,'support_data.csv')
    summary=[]
    for (study,method,variant,event),x in events.groupby(['dataset_id','method','variant','event'],sort=True):
        raw=x[pd.to_numeric(x.raw_S_minus_R,errors='coerce').notna()]
        cond=x[pd.to_numeric(x.conditional_M2,errors='coerce').notna()]
        val=cond.conditional_M2.astype(float)
        rv=raw.raw_S_minus_R.astype(float)
        row={'dataset_id':study,'method':method,'variant':variant,'event':event,'planned_donors':12 if study=='Krieger2021_PDAC' else 4,'raw_estimable_donors':len(raw),'conditional_estimable_donors':len(cond),'HOLD_full_donors':int(x.status.eq('HOLD').sum()),'HOLD_conditional_only_donors':int(x.status.eq('HOLD_conditional').sum()),'mean_S_fraction':raw.fraction_S.mean() if len(raw) else np.nan,'mean_R_fraction':raw.fraction_R.mean() if len(raw) else np.nan,'mean_raw_S_minus_R':rv.mean() if len(raw) else np.nan,'raw_min':rv.min() if len(raw) else np.nan,'raw_max':rv.max() if len(raw) else np.nan,'mean_conditional_M2':val.mean() if len(cond) else np.nan,'conditional_min':val.min() if len(cond) else np.nan,'conditional_max':val.max() if len(cond) else np.nan,'positive_conditional_donors':int((val>0).sum()),'negative_conditional_donors':int((val<0).sum()),'zero_conditional_donors':int((val==0).sum()),'mean_outside_0_1_fraction':cond.model_prediction_outside_0_1_fraction.mean() if len(cond) else np.nan,'mean_observed_minus_product_S':raw.observed_minus_product_S.mean() if len(raw) else np.nan,'mean_observed_minus_product_R':raw.observed_minus_product_R.mean() if len(raw) else np.nan}
        summary.append(row)
    study_summary=pd.DataFrame(summary);tocsv(study_summary,'研究内供者等权共现汇总.csv')
    product_rows=[]
    for (study,method,variant,event),x in events.groupby(['dataset_id','method','variant','event'],sort=True):
        for group in ['S','R']:
            y=x[pd.to_numeric(x['fraction_'+group],errors='coerce').notna()].copy()
            delta=y['observed_minus_product_'+group].astype(float)
            product_rows.append({'dataset_id':study,'method':method,'variant':variant,'event':event,'prediction_group':group,'planned_donors':12 if study=='Krieger2021_PDAC' else 4,'raw_estimable_donors':len(y),'mean_observed':y['fraction_'+group].mean() if len(y) else np.nan,'mean_product_of_marginals':y['independent_product_'+group].mean() if len(y) else np.nan,'mean_observed_minus_product':delta.mean() if len(y) else np.nan,'difference_min':delta.min() if len(y) else np.nan,'difference_max':delta.max() if len(y) else np.nan,'above_product_donors':int((delta>0).sum()),'below_product_donors':int((delta<0).sum()),'equal_product_donors':int((delta==0).sum()),'interpretation':'descriptive arithmetic reference only; no conditional independence or statistical test'})
    tocsv(pd.DataFrame(product_rows),'同组共现与边际乘积描述.csv')

    rho_summary=[]
    for key,x in rhos.groupby(['dataset_id','method','variant','group','program_a','program_b'],sort=True):
        y=pd.to_numeric(x.spearman_rho,errors='coerce').dropna()
        row=dict(zip(['dataset_id','method','variant','group','program_a','program_b'],key))
        row.update(planned_donors=12 if key[0]=='Krieger2021_PDAC' else 4,estimable_donors=len(y),mean_rho=y.mean() if len(y) else np.nan,min_rho=y.min() if len(y) else np.nan,max_rho=y.max() if len(y) else np.nan,positive_donors=int((y>0).sum()),negative_donors=int((y<0).sum()),zero_donors=int((y==0).sum()))
        rho_summary.append(row)
    tocsv(pd.DataFrame(rho_summary),'研究内两程序相关描述.csv')

    wide=units[['dataset_id','unit_id','donor_id']].merge(pd.DataFrame({'method':['ucell_signed','bcs']}),how='cross')
    for variant in ['fixed_full','remove_all11','exclusive3','exclusive3_remove_all11']:
        x=events[(events.variant==variant)&(events.event=='joint_low')].copy()
        cols=['dataset_id','unit_id','donor_id','method','status','reason','n_S','n_R','n_event_S','n_event_R','fraction_S','fraction_R','raw_S_minus_R','conditional_M2','model_prediction_outside_0_1_fraction']
        x=x[cols].rename(columns={c:variant+'__'+c for c in cols if c not in ['dataset_id','unit_id','donor_id','method']})
        wide=wide.merge(x,on=['dataset_id','unit_id','donor_id','method'],how='left',validate='one_to_one')
    assert len(wide)==32
    tocsv(wide,'同供者四个基因版本共低并排表.csv')
    paired=[]
    for (study,method),x in wide.groupby(['dataset_id','method'],sort=True):
        for variant in ['remove_all11','exclusive3','exclusive3_remove_all11']:
            a=pd.to_numeric(x['fixed_full__conditional_M2'],errors='coerce')
            b=pd.to_numeric(x[variant+'__conditional_M2'],errors='coerce')
            keep=a.notna()&b.notna();aa=a[keep];bb=b[keep];delta=bb-aa
            paired.append({'dataset_id':study,'method':method,'variant':variant,'planned_donors':len(x),'paired_estimable_donors':int(keep.sum()),'paired_donor_ids':'|'.join(x.loc[keep,'donor_id'].astype(str)),'mean_full_on_paired':aa.mean() if len(aa) else np.nan,'mean_variant_on_paired':bb.mean() if len(bb) else np.nan,'mean_paired_variant_minus_full':delta.mean() if len(delta) else np.nan,'paired_delta_min':delta.min() if len(delta) else np.nan,'paired_delta_max':delta.max() if len(delta) else np.nan,'variant_positive':int((bb>0).sum()),'variant_negative':int((bb<0).sum()),'variant_zero':int((bb==0).sum()),'interpretation':'same donors/cells/covariates; program subsets and their percentile cutoffs differ'})
    tocsv(pd.DataFrame(paired),'同供者版本变化汇总.csv')

    gene_summary=[]
    for key,x in gene.groupby(group_keys,sort=True):
        row=dict(zip(group_keys,key));row['status']=x.status.iloc[0];row['reason']=x.reason.iloc[0];row['n_genes']=len(x)
        if row['status']=='eligible':
            c=x.contribution_M2.astype(float);ab=c.abs();den=ab.sum()
            row.update(total_M2=c.sum(),positive_genes=int((c>0).sum()),negative_genes=int((c<0).sum()),zero_genes=int((c==0).sum()),abs_contribution_sum=den,top10_abs_fraction=ab.nlargest(10).sum()/den if den else np.nan)
            for name,col in [('shared','shared_across_programs'),('ox_up','oxaliplatin_up'),('ox_down','oxaliplatin_down'),('any11','any11_input')]:
                m=x[col].astype(int).eq(1)
                row[name+'_genes']=int(m.sum());row[name+'_signed_contribution']=c[m].sum();row[name+'_abs_fraction']=ab[m].sum()/den if den else np.nan
        gene_summary.append(row)
    gene_category=pd.DataFrame(gene_summary)
    tocsv(gene_category,'逐供者固定基因贡献分类.csv')
    categories=[]
    for (study,method,program),x in gene_category.groupby(['dataset_id','method','program'],sort=True):
        y=x[x.status.eq('eligible')]
        row={'dataset_id':study,'method':method,'program':program,'planned_donors':12 if study=='Krieger2021_PDAC' else 4,'eligible_donors':len(y),'held_donors':len(x)-len(y),'n_genes_per_program':int(x.n_genes.iloc[0])}
        for name in ['total_M2','top10_abs_fraction','shared_signed_contribution','shared_abs_fraction','ox_up_signed_contribution','ox_up_abs_fraction','ox_down_signed_contribution','ox_down_abs_fraction','any11_signed_contribution','any11_abs_fraction']:
            z=pd.to_numeric(y[name],errors='coerce').dropna() if name in y else pd.Series(dtype=float)
            row['mean_'+name]=float(z.mean()) if len(z) else np.nan
            row['min_'+name]=float(z.min()) if len(z) else np.nan
            row['max_'+name]=float(z.max()) if len(z) else np.nan
        categories.append(row)
    tocsv(pd.DataFrame(categories),'研究内固定基因贡献分类汇总.csv')

    g=gene[gene.status.eq('eligible')].groupby(['dataset_id','method','program','gene'],sort=True,dropna=False)
    ranks=g.agg(n_donors=('donor_id','nunique'),mean_contribution_M2=('contribution_M2','mean'),min_contribution_M2=('contribution_M2','min'),max_contribution_M2=('contribution_M2','max'),positive_donors=('contribution_M2',lambda x:int((x>0).sum())),negative_donors=('contribution_M2',lambda x:int((x<0).sum())),mean_detected_S=('detected_fraction_S','mean'),mean_detected_R=('detected_fraction_R','mean'),n_noncycle_programs=('n_noncycle_programs','first'),any11_input=('any11_input','first'),oxaliplatin_up=('oxaliplatin_up','first'),oxaliplatin_down=('oxaliplatin_down','first')).reset_index()
    ranks['rank_by_absolute_mean']=ranks.groupby(['dataset_id','method','program'])['mean_contribution_M2'].transform(lambda x:x.abs().rank(method='min',ascending=False))
    tocsv(ranks,'研究内固定基因贡献排序_全量.csv')

    audit={'utc':datetime.now(timezone.utc).isoformat(),'status':'PASS_NUMERIC_AND_COMPLETENESS_ONLY','protocol_sha256':freeze['protocol_sha256'],'source_hashes_pass':True,'units':len(units),'planned_by_study':{'Krieger2021_PDAC':12,'GSE297148':4},'rows':{k:len(v) for k,v in allframes.items()},'eligible_joint_unit_methods':int(support.joint_status.eq('eligible').sum()),'held_joint_unit_methods':int(support.joint_status.eq('HOLD').sum()),'eligible_gene_decompositions':len(eligible),'max_gene_decomposition_error':float(eligible.max_abs_error.max()),'pattern_count_conservation':True,'joint_low_equals_pattern7':True,'unit_checkpoint_md5_verified':True,'no_new_P_q_CI':True,'scientific_confirmation_claimed':False,'initial_bad_roster_run_retained_excluded':'checks/partial_roster_read_issue.json'}
    (TASK/'checks/assembly_audit.json').write_text(json.dumps(audit,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(audit,ensure_ascii=False,indent=2),flush=True)


if __name__=='__main__':main()
