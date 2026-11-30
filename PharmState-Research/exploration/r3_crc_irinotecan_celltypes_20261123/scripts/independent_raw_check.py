"""Recalculate one donor from native GEX UMIs and rebuild depth support independently."""
from types import SimpleNamespace
import sys
from scipy import sparse
from common import *

sys.path.append(str(REPAIR/"expression/GSE217956/.validation_deps"))
import h5py

def raw_y(h5, programs):
    with h5py.File(h5,"r") as f:
        m=f["matrix"]
        sym=m["features/name"].asstr()[...]
        gex=np.flatnonzero(m["features/feature_type"].asstr()[...]=="Gene Expression")
        panel_i={}
        for v,genes in programs.items():
            panel_i[v]=np.array([gex[sym[gex]==g].item() for g in genes],dtype=int)
        ptr=m["indptr"][...].astype(np.int64)
        tag=m["barcodes"].asstr()[...]
        widths=len(tag)
        out={v:np.empty(widths) for v in programs}
        totals=np.empty(widths,dtype=np.int64)
        for i in range(0,widths,256):
            j=min(i+256,widths)
            lo,hi=ptr[i],ptr[j]
            CSC=sparse.csc_matrix((m["data"][lo:hi].astype(np.int64),m["indices"][lo:hi],
                                  ptr[i:j+1]-lo),shape=(len(sym),j-i))
            depth=np.asarray(CSC[gex].sum(axis=0)).ravel()
            assert np.all(depth>0)
            totals[i:j]=depth
            for v,k in panel_i.items():
                out[v][i:j]=np.log1p(CSC[k].toarray()*10000.0/depth).mean(axis=0)
        return tag,totals,out

def main():
    t=read(TAB/"type_effects.csv")
    x=t[t.status_within.eq("estimated")].sort_values(["donor","tissue","lineage","method"])
    if x.empty:
        save(CHECK/"independent_donor_raw_receipt.json",{
            "status":"NO_TYPE_ESTIMATE","checked_alternative":"native_axes.csv, baseline_replay.csv and denominator seal",
            "raw_matrices":18,"registered_positions":36,
            "source_receipts":[attest(TAB/"native_axes.csv"),attest(TAB/"baseline_replay.csv"),
                 attest(CHECK/"type_support_freeze.json")]})
        return
    # Prefer the lowest donor with multiple types for a weight check, otherwise the lowest supported donor.
    c=read(TAB/"donor_positions.csv")
    option=c[c.n_types.gt(0)].sort_values(["n_types","donor","tissue"],ascending=[False,True,True]).iloc[0]
    u=SimpleNamespace(**read(IN/"units.csv").set_index("unit_id").loc[option.unit_id].to_dict())
    path=TASK/u.raw_path
    assert sha(path)==u.raw_sha256
    sets=load(IND/"assets/proposed_program_gene_sets.json")["cycle_program"]
    targets={"Y164":sets[VERSIONS[0]],"Y312":sets[VERSIONS[1]]}
    barcode,umi,out=raw_y(path,targets)
    z=pd.DataFrame({"cell_id":[u.namespace+"::"+k for k in barcode],"D":np.log1p(umi),"RNA_UMI":umi,**out})
    labels=read(SUPPORT/"nucleus_labels.csv.gz",usecols=["unit_id","cell_id","lineage"])
    q=labels[labels.unit_id.eq(option.unit_id)].set_index("cell_id",verify_integrity=True)
    assert len(z)==len(q) and not z.cell_id.duplicated().any()
    z["lineage"]=q.loc[z.cell_id,"lineage"].tolist()
    original=read(SUPPORT/"original_B"/(option.unit_id+".csv.gz"))
    fit=read(SUPPORT/"final_models"/(option.unit_id+".csv.gz"))
    z=z.set_index("cell_id",verify_integrity=True)
    cse=read(TASK/u.case_path,usecols=["cell_id","n_counts","D"]+["cycle_program__"+v for v in VERSIONS]).set_index("cell_id")
    assert np.array_equal(z.RNA_UMI,cse.loc[z.index,"n_counts"])
    for j,v in zip(targets,VERSIONS):
        assert np.max(np.abs(z[j]-cse.loc[z.index,"cycle_program__"+v]))<1e-12
    np.testing.assert_allclose(z.D,cse.loc[z.index,"D"],rtol=0,atol=1e-12)
    records=[]
    for r in x[x.unit_id.eq(option.unit_id)].itertuples(index=False):
        b=original[original.method.eq(r.method)&original.version.eq(VERSIONS[0])].set_index("cell_id",verify_integrity=True)
        p=z.loc[b.index]
        p=p.loc[p.lineage.eq(r.lineage)].assign(G=b.G)
        qS=np.quantile(p.loc[p.G.eq(1),"D"],[.05,.95],method="linear")
        qR=np.quantile(p.loc[p.G.eq(0),"D"],[.05,.95],method="linear")
        lo,hi=max(qS[0],qR[0]),min(qS[1],qR[1])
        keep=p.loc[p.D.between(lo,hi)]
        j=fit[fit.method.eq(r.method)&fit.lineage.eq(r.lineage)]
        assert keep.index.tolist()==j.cell_id.tolist()
        assert keep.G.sum()==r.final_S and keep.G.eq(0).sum()==r.final_R
        np.testing.assert_allclose(keep.Y164,j.cycle164.to_numpy(),rtol=0,atol=1e-12)
        assert abs(lo-r.depth_low)<1e-12 and abs(hi-r.depth_high)<1e-12
        records.append(keep.reset_index().assign(unit_id=option.unit_id,donor=u.donor,
                         tissue=u.tissue,method=r.method,D_low=lo,D_high=hi))
    source=CHECK/"independent_donor_raw_counts.csv.gz"
    together=pd.concat(records,ignore_index=True)
    write(source,together,True)
    save(CHECK/"independent_donor_raw_receipt.json",{
        "status":"PASS", "unit_id":option.unit_id,"donor":u.donor,"tissue":u.tissue,
        "native_nuclei":len(z),"actual_methods":sorted(together.method.unique()),
        "independent_formula":"all native GEX UMI denominator; 164 and 312 gene mean log1p(count*10000/UMI)",
        "all_cycle164_score_max_abs_error":float(np.max(np.abs(z.Y164-cse.loc[z.index,"cycle_program__"+VERSIONS[0]]))),
        "all_cycle312_score_max_abs_error":float(np.max(np.abs(z.Y312-cse.loc[z.index,"cycle_program__"+VERSIONS[1]]))),
        "model_rows_rebuilt":len(together),"raw_and_export": [attest(path),attest(source)],
        "separate_R_entry":"scripts/independent_lm.R"})
    print("INDEPENDENT_RAW",option.unit_id,len(z),len(together))

if __name__=="__main__":
    main()
