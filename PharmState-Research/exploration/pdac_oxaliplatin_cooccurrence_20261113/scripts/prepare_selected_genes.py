from __future__ import annotations

import csv
import hashlib
import json
import os
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

TASK = Path(__file__).resolve().parents[1]
os.environ.setdefault('OMP_NUM_THREADS','1')
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
os.environ.setdefault('MKL_NUM_THREADS','1')


def sha(path: Path) -> str:
    h=hashlib.sha256()
    with path.open('rb') as f:
        for part in iter(lambda:f.read(4*1024*1024),b''): h.update(part)
    return h.hexdigest()


def save(path: Path, obj) -> None:
    tmp=path.with_suffix(path.suffix+'.tmp')
    tmp.write_text(json.dumps(obj,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    tmp.replace(path)


def write_csv(path: Path, values: list[dict]) -> None:
    pd.DataFrame(values).to_csv(path,index=False,encoding='utf-8-sig')


def check_budget(protocol: dict) -> None:
    start=datetime.fromisoformat(protocol['frozen_utc'])
    if (datetime.now(timezone.utc)-start).total_seconds()>protocol['budget']['wall_hours']*3600:
        raise TimeoutError('Frozen wall-time budget exceeded; preserve completed checkpoints')


def main() -> None:
    protocol=json.loads((TASK/'protocol.json').read_text(encoding='utf-8'))
    frozen=json.loads((TASK/'checks/freeze_receipt.json').read_text(encoding='utf-8'))
    assert sha(TASK/'protocol.json')==frozen['protocol_sha256']
    assert sha(TASK/'inputs/frozen_input_manifest.csv')==protocol['input_manifest_sha256']
    assert sha(TASK/'inputs/frozen_units.csv')==protocol['unit_manifest_sha256']
    for name,h in protocol['assets_sha256'].items(): assert sha(TASK/'assets'/name)==h
    entries=pd.read_csv(TASK/'inputs/frozen_input_manifest.csv',keep_default_na=False)
    for z in entries.itertuples(index=False):
        check_budget(protocol)
        p=Path(z.path)
        if not p.exists() or p.stat().st_size!=int(z.bytes) or sha(p)!=z.sha256:
            raise ValueError('frozen source changed: '+str(p))
    save(TASK/'checks/source_hash_verification.json',{'utc':datetime.now(timezone.utc).isoformat(),'status':'PASS','checked_files':len(entries),'protocol_sha256':frozen['protocol_sha256']})
    print('SOURCE_HASHES_PASS',len(entries),flush=True)

    fixed=json.loads((TASK/'assets/proposed_program_gene_sets.json').read_text(encoding='utf-8'))
    signatures=json.loads((TASK/'assets/all11_drug_signatures.json').read_text(encoding='utf-8'))
    selected=json.loads((TASK/'assets/drug_signatures.json').read_text(encoding='utf-8'))
    assert len(signatures)==11
    all11=set().union(*(set(s['up'])|set(s['down']) for s in signatures))
    ox=next(s for s in signatures if s['signature_id']=='sig-21426')
    ox2=next(s for s in selected if s['signature_id']=='sig-21426')
    assert set(ox['up'])==set(ox2['up']) and set(ox['down'])==set(ox2['down'])
    programs=['EMT_program','hypoxia_program','apoptosis_program']
    all_programs=['cycle_program']+programs
    versions={}
    for p in programs:
        full=fixed[p]['common_raw4']
        removed=fixed[p]['common_raw4_remove_all11']
        assert len(full)==len(set(full)) and len(removed)==len(set(removed))
        assert set(removed)==set(full)-all11, ('fixed no-input mismatch',p)
        others=set().union(*(set(fixed[q]['common_raw4']) for q in programs if q!=p))
        exclusive=[g for g in full if g not in others]
        versions[p]={'fixed_full':full,'remove_all11':removed,'exclusive3':exclusive,'exclusive3_remove_all11':[g for g in exclusive if g in set(removed)]}
    union=sorted(set().union(*(set(fixed[p]['common_raw4']) for p in all_programs)))
    save(TASK/'assets/derived_diagnostic_gene_sets.json',versions)
    (TASK/'assets/selected_gene_union.txt').write_text('\n'.join(union)+'\n',encoding='utf-8')
    membership=[]
    for g in sorted(set().union(*(set(fixed[p]['common_raw4']) for p in programs))):
        memberships=[p for p in programs if g in set(fixed[p]['common_raw4'])]
        membership.append({'gene':g,'EMT':int('EMT_program' in memberships),'hypoxia':int('hypoxia_program' in memberships),'apoptosis':int('apoptosis_program' in memberships),'n_noncycle_programs':len(memberships),'shared_across_programs':int(len(memberships)>=2),'oxaliplatin_up':int(g in set(ox['up'])),'oxaliplatin_down':int(g in set(ox['down'])),'any11_input':int(g in all11),'program_memberships':'|'.join(memberships)})
    write_csv(TASK/'results/固定基因集逐基因重叠表.csv',membership)
    write_csv(TASK/'results/gene_membership.csv',membership)
    sets={p:set(fixed[p]['common_raw4']) for p in programs}
    overlaps=[]
    for i,p in enumerate(programs):
        for q in programs[i+1:]:
            shared=sets[p]&sets[q];unionpq=sets[p]|sets[q]
            overlaps.append({'set_a':p,'set_b':q,'n_a':len(sets[p]),'n_b':len(sets[q]),'n_intersection':len(shared),'n_union':len(unionpq),'jaccard':len(shared)/len(unionpq),'genes':'|'.join(sorted(shared))})
    shared3=set.intersection(*(sets[p] for p in programs))
    overlaps.append({'set_a':'all_three','set_b':'intersection','n_a':None,'n_b':None,'n_intersection':len(shared3),'n_union':len(set.union(*(sets[p] for p in programs))),'jaccard':None,'genes':'|'.join(sorted(shared3))})
    for p in programs:
        for nm,ss in [('oxaliplatin_up',set(ox['up'])),('oxaliplatin_down',set(ox['down'])),('any11_input',all11)]:
            shared=sets[p]&ss
            overlaps.append({'set_a':p,'set_b':nm,'n_a':len(sets[p]),'n_b':len(ss),'n_intersection':len(shared),'n_union':len(sets[p]|ss),'jaccard':len(shared)/len(sets[p]|ss),'genes':'|'.join(sorted(shared))})
    write_csv(TASK/'results/固定集合重叠汇总.csv',overlaps)
    write_csv(TASK/'results/诊断子集规模.csv',[{'program':p,'variant':v,'n_genes':len(g),'gene_list':'|'.join(g),'interpretation':'fixed program' if v=='fixed_full' else 'diagnostic subset; not full program'} for p,d in versions.items() for v,g in d.items()])
    print('GENE_SETS_FIXED',len(union),flush=True)

    units=pd.read_csv(TASK/'inputs/frozen_units.csv',keep_default_na=False)
    units[['dataset_id','unit_id','donor_id','n_cells']].to_csv(TASK/'inputs/units_ascii.csv',index=False,encoding='ascii')
    save(TASK/'checks/units_ascii_receipt.json',{'source_frozen_units_sha256':protocol['unit_manifest_sha256'],'ascii_units_sha256':sha(TASK/'inputs/units_ascii.csv'),'n_units':len(units),'note':'ASCII identifier columns copied exactly; no scientific eligibility or outcome changes'})
    results=[]
    for u in units.to_dict('records'):
        check_budget(protocol)
        uid=u['unit_id']; out=TASK/'inputs'/uid;out.mkdir(exist_ok=True)
        receipt=out/'prepare_receipt.json'
        if receipt.exists():
            z=json.loads(receipt.read_text(encoding='utf-8'))
            if z.get('status')=='PASS' and z.get('protocol_sha256')==frozen['protocol_sha256'] and z.get('diagnostic_gene_sets_sha256')==sha(TASK/'assets/derived_diagnostic_gene_sets.json') and sha(out/'normalized_selected.bin')==z['normalized_selected_sha256']:
                results.append(z);print('REUSE_PREP',uid,flush=True);continue
            raise ValueError('Existing incompatible checkpoint: '+uid)
        try:
            df=pd.read_csv(u['input_file'],dtype={'cell_id':str})
            d=Path(u['matrix_dir']);genes=(d/'genes.txt').read_text(encoding='utf-8').splitlines();cells=(d/'cells.txt').read_text(encoding='utf-8').splitlines()
            meta=json.loads((d/'matrix.json').read_text(encoding='utf-8'))
            n_genes,n_cells=meta['shape'] if 'shape' in meta else [meta['n_genes'],meta['n_cells']]
            assert len(genes)==n_genes and len(cells)==n_cells and len(df)==n_cells and len(set(genes))==len(genes) and len(set(cells))==len(cells)
            assert n_cells==int(u['n_cells']) and not df.cell_id.duplicated().any()
            if u['cell_annotation_file']:
                ann=pd.read_csv(u['cell_annotation_file'],dtype={'cell_id':str,'cell':str})
                assert ann.cell.astype(str).tolist()==cells
                assert ann.cell_id.astype(str).tolist()==df.cell_id.astype(str).tolist()
            else:
                assert df.cell_id.astype(str).tolist()==cells
            assert df.unit_id.eq(uid).all() and df.donor_id.eq(u['donor_id']).all()
            xx=np.fromfile(d/'x.bin',dtype='<f8'); ii=np.fromfile(d/'i.bin',dtype='<i4'); pp=np.fromfile(d/'p.bin',dtype='<i4')
            assert len(xx)==len(ii)==int(meta['nnz']) and len(pp)==n_cells+1 and pp[0]==0 and pp[-1]==len(xx) and np.all(np.diff(pp)>=0)
            assert np.isfinite(xx).all() and np.all(xx>=0) and np.all(xx==np.floor(xx)) and np.all(ii>=0) and np.all(ii<n_genes)
            X=sparse.csc_matrix((xx,ii,pp),shape=(n_genes,n_cells))
            totals=np.asarray(X.sum(axis=0)).ravel()
            assert np.array_equal(totals,df.n_counts.to_numpy(dtype=float)) and np.all(totals>0)
            gi={g:i for i,g in enumerate(genes)}
            missing=[g for g in union if g not in gi]
            assert not missing, ('missing_fixed_program_genes',missing)
            Y=X[[gi[g] for g in union],:].toarray()
            Y=np.log1p(Y*(10000.0/totals)[None,:])
            yi={g:i for i,g in enumerate(union)}
            errors={}
            for p in all_programs:
                for v in ['common_raw4','common_raw4_remove_all11']:
                    genes_v=fixed[p][v]
                    assert set(genes_v).issubset(yi)
                    new=Y[[yi[g] for g in genes_v],:].mean(axis=0)
                    old=df[p+'__'+v].to_numpy(dtype=float)
                    assert np.isfinite(old).all()
                    errors[p+'__'+v]=float(np.max(np.abs(new-old)))
            max_err=max(errors.values())
            assert max_err<=1e-8,('program_reconstruction_mismatch',max_err,errors)
            d_error=float(np.max(np.abs(np.log1p(totals)-df.D.to_numpy(dtype=float))))
            assert d_error<=1e-10,('depth_mismatch',d_error)
            temp=out/'normalized_selected.bin.tmp'
            np.ascontiguousarray(Y.T,dtype='<f8').tofile(temp)
            temp.replace(out/'normalized_selected.bin')
            (out/'selected_genes.txt').write_text('\n'.join(union)+'\n',encoding='utf-8')
            (out/'cell_ids.txt').write_text('\n'.join(df.cell_id.astype(str))+'\n',encoding='utf-8')
            result={'unit_id':uid,'dataset_id':u['dataset_id'],'donor_id':u['donor_id'],'status':'PASS','n_cells':n_cells,'n_selected_genes':len(union),'n_source_genes':n_genes,'source_nnz':len(xx),'total_UMI':int(np.sum(xx,dtype=np.int64)),'cell_axis_match':True,'per_cell_total_mismatch':0,'program_max_abs_errors':errors,'max_abs_program_error':max_err,'max_abs_depth_error':d_error,'normalized_selected_sha256':sha(out/'normalized_selected.bin'),'diagnostic_gene_sets_sha256':sha(TASK/'assets/derived_diagnostic_gene_sets.json'),'protocol_sha256':frozen['protocol_sha256']}
            save(receipt,result);results.append(result)
            del X,Y,xx,ii,pp
            print('PREPARED',uid,n_cells,'max_error',max_err,flush=True)
        except Exception as e:
            failure={'unit_id':uid,'dataset_id':u['dataset_id'],'donor_id':u['donor_id'],'status':'HOLD','reason':repr(e),'protocol_sha256':frozen['protocol_sha256']}
            save(out/'prepare_failure.json',failure);results.append(failure)
            print('HOLD_PREP',uid,repr(e),flush=True)
    save(TASK/'checks/selected_gene_preparation.json',{'utc':datetime.now(timezone.utc).isoformat(),'protocol_sha256':frozen['protocol_sha256'],'units':results,'n_pass':sum(x['status']=='PASS' for x in results),'n_hold':sum(x['status']!='PASS' for x in results)})
    print('PREP_FINISHED',sum(x['status']=='PASS' for x in results),'/',len(units),flush=True)


if __name__=='__main__':
    main()
