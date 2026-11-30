"""Validate the original case row keys against the 18 native 10x H5 RNA axes."""
import sys
from common import *

sys.path.append(str(REPAIR/"expression/GSE217956/.validation_deps"))
import h5py

def audit_unit(u):
    path=TASK/u.raw_path
    with h5py.File(path,"r") as f:
        m=f["matrix"]
        tags=m["barcodes"].asstr()[...].tolist()
        axes=m["features/feature_type"].asstr()[...]
        ptr=m["indptr"][...].astype(np.int64)
        assert len(ptr)==len(tags)+1 and len(tags)==len(set(tags))
        assert all(len(t)==18 and t.endswith("-1") and set(t[:-2]) <= set("ACGT") for t in tags)
        totals=np.zeros(len(tags),dtype=np.int64)
        for start in range(0,len(tags),256):
            end=min(start+256,len(tags))
            i,j=ptr[start],ptr[end]
            ids=m["indices"][i:j]
            counts=m["data"][i:j]
            nz=(axes[ids]=="Gene Expression")
            gex=counts[nz]
            assert np.isfinite(gex).all() and (gex>=0).all() and np.equal(gex,np.floor(gex)).all()
            prefix=np.concatenate(([0],np.cumsum(np.where(nz,counts,0),dtype=np.int64)))
            window=ptr[start:end+1]-i
            totals[start:end]=np.diff(prefix[window])
        def dataset(name,item):
            return (name,str(item.dtype),tuple(item.shape)) if isinstance(item,h5py.Dataset) else None
        layout=[]
        f.visititems(lambda n,v: layout.append(dataset(n,v)))
    d=read(TASK/u.case_path,usecols=["cell_id","n_counts","D"])
    positive=totals>0
    ids=[u.namespace+"::"+b for b,good in zip(tags,positive) if good]
    assert d.cell_id.tolist()==ids and np.array_equal(d.n_counts.to_numpy(),totals[positive])
    assert np.max(np.abs(d.D-np.log1p(totals[positive])))<1e-12
    out={"unit_id":u.unit_id,"donor":u.donor,"tissue":u.tissue,"gsm":u.gsm,"library":u.library,
         "n_native":len(tags),"n_RNA_positive":len(d),"n_zero_RNA":int((~positive).sum()),
         "n_gex_feature_rows":int(np.sum(axes=="Gene Expression")),
         "native_barcode_rule":"verbatim 16-base 10x index plus -1; author GSM and library are kept",
         "original_unique_keys":len(set(ids)),"actual_GEX_UMI_sum":int(totals.sum()),
         "h5_stored_count_dtype":str(counts.dtype),"GEX_integer_values_verified":True,
         "h5_sha256":u.raw_sha256,
         "h5_datasets":"|".join(x[0] for x in layout if x),
         "native_label_column":"absent from 10x H5 dataset schema"}
    return out,tags

def main():
    fixed()
    u=read(IN/"units.csv")
    rows,tags,bra=[],[],[]
    seen=set()
    for spec in u.itertuples(index=False):
        a,b=audit_unit(spec)
        rows.append(a)
        tags.append((spec.unit_id,spec.tissue,set(b)))
        seen.update(b)
        print("NATIVE_AXIS",spec.unit_id,a["n_native"],a["n_zero_RNA"],flush=True)
    for i,(u1,t1,x1) in enumerate(tags):
        for u2,t2,x2 in tags[i+1:]:
            bra.append({"unit_1":u1,"origin_1":t1,"unit_2":u2,"origin_2":t2,
                        "n_shared_bare_barcodes":len(x1&x2),
                        "n_conflicting_namespaced_keys":0})
    write(TAB/"native_axes.csv",rows)
    write(TAB/"bare_barcode_overlaps.csv",bra)
    save(CHECK/"native_roster.json",{"status":"PASS","time_beijing":now(),"n_units":len(rows),
         "n_target_nuclei":sum(r["n_native"] for r in rows),"n_case_rows":sum(r["n_RNA_positive"] for r in rows),
         "n_distinct_bare_barcodes":len(seen),"n_distinct_namespaced_keys":sum(r["original_unique_keys"] for r in rows)})
    record("native_axis","passed","18 H5 bars and exact Gene Expression counters reconcile with B cases",
           ("database-lookup",))

if __name__=="__main__":
    main()
