"""Create and seal expression/detection-matched signed gene banks without reading any control outcome."""
from study import *
import argparse
import gzip
import re
from scipy.spatial import cKDTree
from scipy.stats import rankdata,ks_2samp
from collections import Counter

def genes_off_axis():
    path=IN/"gencode_v44_gene_names.txt"
    if not path.exists():
        names=set()
        pat=re.compile(rb'\bgene_name "([^"]+)"')
        with gzip.open(GTF,"rb") as f:
            for line in f:
                if b"\tgene\t" in line:
                    m=pat.search(line)
                    if m:names.add(m[1].decode("utf-8"))
        assert len(names)>40000
        path.write_text("\n".join(sorted(names))+"\n",encoding="utf-8")
    return set(path.read_text(encoding="utf-8").splitlines())

def profiles(ro):
    t=real();symbols=genes_off_axis()|set(t["up"]+t["down"]);groups={}
    for u in ro.itertuples():
        z=read(CACHE/u.unit_id/"feature_profiles.csv.gz").set_index("gene",verify_integrity=True)
        groups[u.unit_id]=z;symbols.update(z.index)
    axis=sorted(symbols);gindex={g:i for i,g in enumerate(axis)}
    cube=np.full((len(axis),len(ro),2),np.nan)
    for i,u in enumerate(ro.itertuples()):
        z=groups.pop(u.unit_id);idx=np.array([gindex[a] for a in z.index])
        cube[idx,i,:]=z[["mean_logCP10k","detection"]].to_numpy()
    return axis,gindex,cube

def pmean(a,axis):
    count=np.isfinite(a).sum(axis=axis)
    return np.divide(np.nansum(a,axis=axis),count,out=np.full(count.shape,np.nan),where=count>0)
def study_features(ro,cube):
    features={};select={}
    for s in ro.dataset_id.unique():
        indices=np.where(ro.dataset_id.to_numpy()==s)[0]
        select[s]=indices
        donor=ro.iloc[indices].donor_id.to_numpy()
        averages=np.stack([pmean(cube[:,indices[donor==p],:],1) for p in sorted(set(donor))],axis=1)
        features[s]=pmean(averages,1)
    return features,select
def reason(a):
    return ";".join(k for k,passed in a if not passed)
def bank(ro,name,seed):
    root=ROOT/"controls"/name;root.mkdir(exist_ok=True,parents=True)
    ck=root/"bank_receipt.json"
    if ck.exists():
        verify(load(ck)["files"]);return load(root/"all_sets.json"),read(root/"attempts.csv")
    ro=ro.reset_index(drop=True);axis,gi,cube=profiles(ro)
    features,select=study_features(ro,cube)
    fn={s:i for i,s in enumerate(features)}
    avail=np.isfinite(cube[:,:,0])
    masks=np.zeros(len(axis),dtype=np.uint64)
    for j in range(len(ro)):masks|=avail[:,j].astype(np.uint64)<<np.uint64(j)
    tmpl=real();target=np.array([gi[g] for g in tmpl["up"]+tmpl["down"]])
    excluded=set(tmpl["up"]+tmpl["down"])|set(outcomes())
    keep=np.array([g not in excluded and not g.startswith("__") and re.sub(r"\.\d+$","",g) not in excluded and
                   not (re.search(r"\.\d+$",g) and re.sub(r"\.\d+$","",g) in gi and g not in genes_off)
                   for g in axis],dtype=bool)
    # Off-axis slots use genuine named, unmeasured human genes only.
    keep&=(masks!=0)|np.array([g in genes_off for g in axis])
    coords=[]
    for s,val in features.items():
        for k in range(2):
            v=val[:,k];valid=np.isfinite(v);z=np.zeros(len(v));p=np.zeros(len(v))
            z[valid]=(v[valid]-np.mean(v[valid]))/max(np.std(v[valid]),1e-12)
            p[valid]=(rankdata(v[valid],method="average")/valid.sum()-.5)*.5
            coords.extend([z,p])
    coords=np.array(coords).T
    # Precompute neighbor ordering on the matched measurement-mask stratum.
    neighbor={};sizes={};maskrows=[];mask_holes=[]
    for m,n in Counter(masks[target]).items():
        src=target[masks[target]==m];pool=np.flatnonzero((masks==m)&keep)
        maskrows.append(dict(bank=name,measured_mask=int(m),template_slots=n,available_candidates=len(pool)))
        if len(pool)<n:mask_holes.append(int(m));continue
        if m==0:
            for slot in src:neighbor[slot]=pool;sizes[slot]=len(pool)
            continue
        tree=cKDTree(coords[pool]);k=min(len(pool),n+32)
        distance,indices=tree.query(coords[src],k=k)
        distance=np.asarray(distance).reshape(len(src),k);indices=np.asarray(indices).reshape(len(src),k)
        for slot,di,ix in zip(src,distance,indices):
            arr=pool[ix];order=np.lexsort((arr,di))
            neighbor[slot]=arr[order];sizes[slot]=len(pool)
    write(root/"mask_supply.csv",maskrows)
    rank_order=sorted(target,key=lambda i:(sizes.get(i,0),-np.linalg.norm(coords[i]),axis[i]))
    outputs=[];qa=[];attempts=[];seen=set();rng=np.random.default_rng(seed)
    for rep in range(1,200):
        key=f"C{rep:03d}";ixmap={};used=set()
        if not mask_holes:
            for slot in rank_order:
                if masks[slot]==0:
                    cand=neighbor[slot]
                    while True:
                        hit=int(rng.choice(cand))
                        if hit not in used:break
                else:
                    top=[]
                    for i in neighbor[slot]:
                        if int(i) not in used:
                            top.append(int(i))
                            if len(top)==24:break
                    hit=int(rng.choice(top))
                used.add(hit);ixmap[int(slot)]=hit
            sel=np.array([ixmap[int(i)] for i in target])
            assert len(set(sel))==500 and keep[sel].all() and np.array_equal(masks[target],masks[sel])
            sig={"id":key,"up":[axis[i] for i in sel[:250]],"down":[axis[i] for i in sel[250:]]}
            signature=(tuple(sorted(sig["up"])),tuple(sorted(sig["down"])))
            assert signature not in seen;seen.add(signature)
            outputs.append(sig)
        for s,feat in features.items():
            reasons=[]
            if mask_holes:reasons.append("insufficient_exact_coverage_pool")
            else:
                for arm,start in [("up",0),("down",250)]:
                    orig=target[start:start+250];new=sel[start:start+250]
                    for j,f in enumerate(["mean_logCP10k","detection"]):
                        t=feat[orig,j];c=feat[new,j];finite=np.isfinite(t)
                        assert np.array_equal(np.isfinite(c),finite)
                        t=t[finite];c=c[finite]
                        denom=np.sqrt((np.var(t,ddof=1)+np.var(c,ddof=1))/2)
                        diff=np.mean(c)-np.mean(t);smd=diff/denom if denom else 0 if not diff else np.inf
                        ks=ks_2samp(t,c,method="asymp").statistic
                        oo=cube[orig][:,select[s],j];nn=cube[new][:,select[s],j]
                        assert np.array_equal(np.isfinite(oo),np.isfinite(nn))
                        gaps=pmean(nn,0)-pmean(oo,0)
                        p95=np.quantile(abs(gaps),.95);limit=.03 if j==1 else .05
                        cond=[("abs_SMD_gt_0.10",abs(smd)<=.10),("KS_gt_0.12",ks<=.12),("per_unit_p95_gap_above_limit",p95<=limit)]
                        fail=reason(cond)
                        if fail:reasons.append(arm+"_"+f+"_"+fail)
                        qa.append(dict(bank=name,set_id=key,dataset_id=s,arm=arm,feature=f,matched_mapped_genes=len(t),planned_slots=250,
                             mean_real=np.mean(t),mean_control=np.mean(c),SMD=smd,KS=ks,unit_p95_abs_gap=p95,
                             unit_max_abs_gap=max(abs(gaps)),max_same_unit_mapped_count_difference=0,qualified=not fail,reason=fail))
            attempts.append(dict(bank=name,set_id=key,dataset_id=s,generated=not mask_holes,match_pass=not reasons,reason=";".join(reasons)))
    save(root/"all_sets.json",outputs);write(root/"attempts.csv",attempts);write(root/"arm_quality.csv",qa)
    mapping=[]
    for row in outputs:
        for arm in ("up","down"):
            for slot,(src,g) in enumerate(zip(tmpl[arm],row[arm]),start=1):
                mapping.append((name,row["id"],arm,slot,src,g,str(int(masks[gi[g]]))))
    write(root/"slot_mapping.csv.gz",pd.DataFrame(mapping,columns=["bank","set_id","arm","slot","template_gene","control_gene","coverage_mask"]),gz=True)
    write(root/"mask_unit_order.csv",ro[["dataset_id","donor_id","unit_id"]].assign(bit_position=np.arange(len(ro))))
    state={"time":now(),"seed":int(seed),"planned":199,"generated":len(outputs),"mask_holes":mask_holes,"studies":list(features),
           "method":"exact per-culture assay mask, equal-donor expression/detection kNN; no outcome used",
           "files":[ack(p) for p in sorted(root.glob("*")) if p.is_file()]}
    save(ck,state)
    print("MATCH_BANK",name,pd.DataFrame(attempts).groupby("dataset_id").match_pass.sum().to_dict(),flush=True)
    return outputs,pd.DataFrame(attempts)
def install(s,name,sets,qa):
    good=set(qa.loc[qa.dataset_id.eq(s)&qa.match_pass,"set_id"])
    accepted=[a for a in sets if a["id"] in good]
    p=IN/(s+"_accepted_sets.json");save(p,accepted)
    save(CHK/(s+"_bank.json"),{"time":now(),"dataset_id":s,"selected_bank":name,"planned":199,"n_qualified":len(accepted),
             "accepted_ids":[q["id"] for q in accepted],"accepted_file":ack(p),"attempts_file":ack(ROOT/"controls"/name/"attempts.csv")})
def main(phase):
    assert load(CHK/(phase+"_real_replay.json"))["status"]=="PASS"
    if phase=="extension":assert load(CHK/"expansion_decision.json")["expand"]
    global genes_off
    genes_off=genes_off_axis()
    m=roster(phase);m=m[m.input_present]
    scope=PRIMARY if phase=="primary" else EXTRA
    if all((CHK/(s+"_bank.json")).exists() for s in scope):
        for s in scope:verify([load(CHK/(s+"_bank.json"))["accepted_file"]])
        return
    common=False
    if phase=="primary":
        name="shared_primary";sets,qa=bank(m,name,SEED)
        common_n=int(qa.groupby("set_id").match_pass.all().sum());common=common_n>=190
        save(CHK/"shared_bank_choice.json",{"time":now(),"jointly_passing":common_n,"threshold":190,"use_shared":common,"reason":"predeclared joint balance quota","source":ack(ROOT/"controls"/name/"attempts.csv")})
    if common:
        for s in PRIMARY:install(s,name,sets,qa)
    else:
        for s in scope:
            name="study_"+s;sets,qa=bank(m[m.dataset_id.eq(s)],name,SEED+1009*(1+STUDIES.index(s)))
            install(s,name,sets,qa)
    event(phase+"_matched_banks_sealed","Fixed all generator attempts, actual symbol mappings, per-arm quality, accepted IDs and fallback decision before scoring controls")
if __name__=="__main__":
    a=argparse.ArgumentParser();a.add_argument("phase");main(a.parse_args().phase)
