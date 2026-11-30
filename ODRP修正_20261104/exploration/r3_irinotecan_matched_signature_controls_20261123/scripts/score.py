"""Score the same input cells by official UCell ranks and the inherited Beyondcell formula."""
from study import *
import argparse
import io
import time
import warnings
CODE={"not_scored":0,"middle":1,"boundary_tie":2,"pred_R":3,"pred_S":4,"unclassifiable":5}
classify=old_func("classify")
def r_readback(x,parser):
    """Match the original R write.csv -> pandas arm-score handoff before strict quartiles."""
    out=np.empty_like(x)
    for a in range(0,len(x),12):
        p=x[a:a+12]
        buf=io.StringIO()
        np.savetxt(buf,p.T,fmt="%.15g",delimiter=",")
        buf.seek(0);out[a:a+12]=pd.read_csv(buf,header=None,float_precision=parser).to_numpy().T
    return out
def pd_readback(x):
    # Krieger's original group preparation read the signed values back from cell_scores.csv.
    out=np.empty_like(x)
    for a in range(0,len(x),12):
        buf=io.StringIO()
        pd.DataFrame(x[a:a+12].T).to_csv(buf,index=False,header=False,na_rep="NA",lineterminator="\n")
        buf.seek(0);out[a:a+12]=pd.read_csv(buf,header=None).to_numpy().T
    return out
def original_arm(mat,idx,total):
    v=mat[idx,:].toarray()*((10000/total)[None,:]);v=np.log1p(v)
    sm=v.sum(axis=0);avg=v.mean(axis=0);sd=v.std(axis=0,ddof=1)
    with np.errstate(invalid="ignore",divide="ignore"):return avg*(sm-sd)/(avg+sd)
def group_code(lab):
    s=np.empty(len(lab),dtype=np.uint8)
    for name,k in CODE.items():s[lab==name]=k
    return s
def score_unit(u,mode):
    sets=getsets(u.dataset_id,mode)
    dest=ROOT/"scores"/mode/u.unit_id;dest.mkdir(exist_ok=True,parents=True)
    ck=dest/"score.json";rc=CACHE/u.unit_id;fileset=(CHK/(u.dataset_id+"_bank.json")) if mode!="real" else SIGN
    if ck.exists():
        w=load(ck)
        if w["set_source_hash"]!=sha(fileset):raise ValueError("gene bank changed for cached scores")
        verify(w["files"]);return
    if not (rc/"rank.json").exists():raise ValueError("official ranks missing for "+u.unit_id)
    genes,cs,ptr,meta=rawinfo(u);n=len(cs);ns=len(sets)
    d=case(u);check_axis(u,d,cs)
    lookup={g:i for i,g in enumerate(genes)}
    ar=[np.array([lookup[g] for g in s[arm] if g in lookup],dtype=int) for s in sets for arm in ("up","down")]
    sz=np.array([len(k) for k in ar]);assert min(sz)>=200 and max(sz)<=250
    weights=sparse.csr_matrix((np.ones(sum(sz)),(np.repeat(np.arange(ns*2),sz),np.concatenate(ar))),shape=(ns*2,len(genes)))
    rank_ptr=np.fromfile(rc/"rank_p.bin","<i4");rank_i=np.memmap(rc/"rank_i.bin",mode="r",dtype="<i4");rank_v=np.memmap(rc/"rank_deficit2.bin",mode="r",dtype="<i2")
    assert len(rank_ptr)==n+1 and rank_ptr[-1]==len(rank_i)==len(rank_v)
    arms=np.empty((ns*2,n));bs=np.empty((ns,n));elig=np.empty((ns,n),dtype=bool)
    near_round=0;max_dense_err=0.
    for a,b,mat in read_counts(u,block=240):
        total=d.n_counts.to_numpy()[a:b]
        k,l=int(rank_ptr[a]),int(rank_ptr[b])
        deficiency=sparse.csc_matrix((rank_v[k:l].astype(float)*.5,rank_i[k:l],rank_ptr[a:b+1]-k),shape=mat.shape)
        deficit=(weights@deficiency.tocsr()).toarray()
        mini=sz*(sz+1)/2
        arms[:,a:b]=1-((sz*1500)[:,None]-deficit-mini[:,None])/(sz*1500-mini)[:,None]
        raw=mat.copy()
        raw.data=np.log1p(raw.data*np.repeat(10000/total,np.diff(mat.indptr)))
        y=raw.tocsr();sm=(weights@y).toarray();y.data **=2;sq=(weights@y).toarray()
        y.data[:]=1.;det=(weights@y).toarray()
        avg=sm/sz[:,None];sd=np.sqrt(np.maximum(sq-sm*avg,0)/(sz[:,None]-1))
        with np.errstate(divide="ignore",invalid="ignore"):barm=avg*(sm-sd)/(avg+sd)
        ok=(det[::2]+det[1::2])>=50;none=np.isnan(barm[::2])&np.isnan(barm[1::2])
        bv=np.nan_to_num(barm[::2],nan=0)-np.nan_to_num(barm[1::2],nan=0)
        # Re-evaluate any two-decimal rounding boundary using the archived direct dense arm moments.
        ties=ok&(np.abs(np.remainder(bv*100,1)-.5)<1e-7)
        for j in np.flatnonzero(ties.any(axis=1)):
            pos=np.flatnonzero(ties[j]);tc=mat[:,pos];t=total[pos]
            aa=original_arm(tc,ar[2*j],t);bb=original_arm(tc,ar[2*j+1],t)
            bv[j,pos]=np.nan_to_num(aa,nan=0)-np.nan_to_num(bb,nan=0);near_round+=len(pos)
        bv=np.round(bv,2);bv[~ok|none]=np.nan
        # Ordinary implementational fixtures on all cells for the true and first two accepted lists.
        for j in range(min(ns,2)):
            aa=original_arm(mat,ar[2*j],total);bb=original_arm(mat,ar[2*j+1],total)
            val=np.round(np.nan_to_num(aa,nan=0)-np.nan_to_num(bb,nan=0),2)
            val[(np.isnan(aa)&np.isnan(bb))|~ok[j]]=np.nan
            assert np.allclose(val,bv[j],rtol=0,atol=1e-12,equal_nan=True),(u.unit_id,sets[j]["id"],"Beyondcell")
            if np.isfinite(val).any():max_dense_err=max(max_dense_err,float(np.nanmax(abs(bv[j]-val))))
        bs[:,a:b]=bv;elig[:,a:b]=ok
    # Only the GSE294559 adapter explicitly used the round-trip pandas parser.
    legacy=u.dataset_id!="GSE294559"
    arm_processed=r_readback(arms,None if legacy else "round_trip")
    us=arm_processed[::2]-arm_processed[1::2];us[~elig]=np.nan
    if u.dataset_id=="Krieger2021_PDAC":us=pd_readback(us)
    original_compare={}
    if mode=="real":
        original=read(folder(u)/"ucell.csv",usecols=["cell",SIG+"__up",SIG+"__down"])
        assert original.cell.astype(str).tolist()==cs
        arm_err=max(np.max(abs(arms[i]-original[SIG+"__"+a])) for i,a in enumerate(("up","down")))
        assert arm_err<1e-12
        original_compare["max_official_UCell_arm_error"]=float(arm_err)
    # Save a small native-cell arm score fixture for independently invoking official ScoreSignatures_UCell.
    pick=np.unique(np.linspace(0,n-1,min(24,n),dtype=int));v=[]
    for j in range(min(ns,2)):
        for i,name in enumerate(("up","down")):
            for h in pick:v.append(dict(set_id=sets[j]["id"],arm=name,raw_col=int(h+1),native_cell_id=cs[h],ucell_arm=arms[2*j+i,h]))
    write(dest/"official_fixture.csv",v)
    audit=[];u_codes=np.empty((ns,n),dtype=np.uint8);b_codes=np.empty_like(u_codes)
    for j,s in enumerate(sets):
        for met,raw,code in [("ucell_signed",us,u_codes),("bcs",bs,b_codes)]:
            lab,info=classify(raw[j]);code[j]=group_code(lab)
            if mode=="real":
                old=d[SIG+"__"+met+"__score"].to_numpy();oldlab=d[SIG+"__"+met+"__label"].to_numpy()
                er=float(np.nanmax(abs(old-raw[j]))) if np.isfinite(old).any() else 0.
                nbad=int((lab!=oldlab).sum())
                original_compare[met+"_max_score_error"]=er;original_compare[met+"_unequal_labels"]=nbad
                if nbad or er>=1e-10 or not np.array_equal(np.isfinite(old),np.isfinite(raw[j])):
                    bad=np.flatnonzero(lab!=oldlab)
                    write(dest/("mismatch_"+met+".csv"),pd.DataFrame(dict(cell=d.cell_id.to_numpy()[bad],old=old[bad],computed=raw[j,bad],old_label=oldlab[bad],new_label=lab[bad])))
                    raise AssertionError((u.unit_id,met,er,nbad))
            audit.append(dict(dataset_id=u.dataset_id,donor_id=u.donor_id,unit_id=u.unit_id,set_id=s["id"],method=met,
                       measured_up=sz[2*j],measured_down=sz[2*j+1],n_registered=n,**info,n_not_scored=int((code[j]==0).sum()),
                       n_middle=int((code[j]==1).sum()),n_unclassifiable=int((code[j]==5).sum())))
    joint=np.zeros_like(u_codes);joint[(u_codes==3)&(b_codes==3)]=1;joint[(u_codes==4)&(b_codes==4)]=2
    for name,arr in [("ucell",us.astype("<f8")),("bcs",bs.astype("<f8")),("ucell_labels",u_codes),("bcs_labels",b_codes),("joint",joint)]:
        path=dest/(name+".bin");temp=path.with_suffix(".tmp");arr.tofile(temp);temp.replace(path)
    write(dest/"group_audit.csv",audit)
    (dest/"set_ids.txt").write_text("\n".join(s["id"] for s in sets)+"\n",encoding="utf-8")
    save(ck,{"time":now(),"set_source_hash":sha(fileset),"unit":u.unit_id,"n_sets":ns,"n_input":n,"gene_axis":ack(folder(u)/"genes.txt"),"cell_axis":ack(folder(u)/"cells.txt"),
             "raw_reference":rel(rc/"profile.json"),"rank_source":load(rc/"rank.json"),"codes":CODE,"joint_codes":{"outside":0,"R":1,"S":2},
             "storage":"row-major [signature,native cell] in set_ids.txt and cells.txt order; float64 LE scores, uint8 labels",
             "original_comparison":original_compare,"dense_BCS_error":max_dense_err,"rounded_ties_rechecked":near_round,
             "files":[ack(p) for p in sorted(dest.glob("*")) if p.is_file() and p.suffix in (".csv",".bin",".txt")]})
    print("SCORED",mode,u.unit_id,ns,n,original_compare,flush=True)
if __name__=="__main__":
    a=argparse.ArgumentParser();a.add_argument("phase",choices=["primary","extension"]);a.add_argument("mode",choices=["real","controls"]);a.add_argument("--unit");v=a.parse_args()
    if v.phase=="extension":assert load(CHK/"expansion_decision.json")["expand"]
    if v.mode=="controls":assert load(CHK/(v.phase+"_real_replay.json"))["status"]=="PASS"
    for z in roster(v.phase).itertuples(index=False):
        if z.input_present and (not v.unit or z.unit_id==v.unit):score_unit(z,v.mode)
