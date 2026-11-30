from scoring import *
from collections import defaultdict
from itertools import combinations
import gc

DIR=TASK/"inputs"/"matched_reference"
DIR.mkdir(exist_ok=True)
CFG=jread(TASK/"ox_matched_reference_freeze.json")
units_path=COLOW/"inputs/frozen_units.csv"
units=read(units_path)
src=Sources()
for p,role in [(units_path,"original co-low unit roster"),(TASK/"ox_matched_reference_freeze.json","control pre-outcome freeze"),
               (SCORE_ASSETS,"locked oxaliplatin signature"),(STATE_ASSETS,"locked programs"),
               (HIST/"prepare_inputs.py","archived per-PDO profile formula"),(HIST/"amend_matching_before_scores.py","archive matching method")]:
    src.add(p,role)
assert len(units)==16 and units.unit_id.is_unique
real=SIGNATURES[OX]
arm_target={arm:list(real[arm]) for arm in ("up","down")}
template_set=set(arm_target["up"]+arm_target["down"])
assert not(set(arm_target["up"])&set(arm_target["down"]))
prog_union=set(g for p in PROGRAMS[1:] for g in DEFS[p][VERSION])
source_labels={}
profile=[]
for u in units.itertuples():
    d=Path(u.matrix_dir)
    f=Path(u.input_file)
    for k in ["matrix.json","cells.txt","genes.txt","i.bin","p.bin","x.bin"]:
        src.add(d/k,"validated native CSC array and ordered axes")
    src.add(f,"validated cells, baseline scores and fixed program values")
    X,genes,cells=read_bin(d)
    z=read(f,dtype={"cell_id":str},float_precision="round_trip")
    ordered=[u.source_specimen+":"+s for s in cells] if u.dataset_id==PDAC else cells
    assert z.cell_id.tolist()==ordered and len(z)==u.n_cells
    total=np.asarray(X.sum(axis=0,dtype=np.int64)).ravel()
    assert (total>0).all() and np.array_equal(total,z.n_counts)
    Y=X.copy()
    Y.data=np.log1p(Y.data*np.repeat(10000/total,np.diff(X.indptr)))
    mean=np.asarray(Y.mean(axis=1)).ravel()
    det=np.bincount(X.indices,minlength=len(genes))/X.shape[1]
    var=np.bincount(Y.indices,weights=Y.data**2,minlength=len(genes))/X.shape[1]-mean**2
    cy=z["cycle_program__"+VERSION].to_numpy()
    cov=np.asarray(Y@(cy-cy.mean())).ravel()/len(cy)
    denom=np.sqrt(np.maximum(var,0))*np.std(cy)
    corr=np.divide(cov,denom,out=np.zeros_like(cov),where=denom>1e-12)
    profile.append(pd.DataFrame({"gene":genes,"mean":mean,"detect":det,"cycle":corr}).set_index("gene")
                   .rename(columns={p:p+"__"+u.unit_id for p in ("mean","detect","cycle")}))
    source_labels[u.unit_id]={
     "dataset_id":u.dataset_id,"matrix_dir":os.path.relpath(d,TASK).replace("\\","/"),
     "input_file":os.path.relpath(f,TASK).replace("\\","/"),"n_cells":len(cells),"donor_id":u.donor_id,
     "source_specimen":u.source_specimen,"use_cached_ranks":u.dataset_id==PDAC,
    }
    print("MATCHING_PROFILE",u.unit_id,len(cells),len(genes),flush=True)
    del X,Y,z
    gc.collect()
pf=pd.concat(profile,axis=1).sort_index()
pf=pf.loc[~pf.index.str.startswith("__AMBIGUOUS_")].copy()
pf=pf.reindex(pf.index.union(pd.Index(sorted(template_set)))).sort_index()
unit_ids=units.unit_id.tolist()
fn=["mean","detect","cycle"]
pc=pf.loc[:,["detect__"+u for u in unit_ids]]
presence=pc.notna().to_numpy()
detect=pc.fillna(0).to_numpy()
study_ids=[PDAC,HCMI]
study_cols=[[u for u in unit_ids if source_labels[u]["dataset_id"]==ds] for ds in study_ids]
for ds,us in zip(study_ids,study_cols):
    for feature in fn:
        pf[feature+"__"+ds]=pf.loc[:,[feature+"__"+u for u in us]].mean(axis=1)
study_columns=[f+"__"+s for s in study_ids for f in fn]
norm=pf[study_columns].std().to_numpy()
assert (norm>0).all() and np.isfinite(norm).all()
M=pf[study_columns].to_numpy()
values=np.concatenate([np.nan_to_num(M/norm),detect/.08/np.sqrt(len(unit_ids))],axis=1)
names=pf.index.tolist()
gi={g:i for i,g in enumerate(names)}
is_template=np.array([g in template_set for g in names])
keys=[]
for i,g in enumerate(names):
    p=int(np.sum(presence[i].astype(np.int64)*(2**np.arange(len(unit_ids)))))
    any_detect=tuple(np.any(detect[i,[unit_ids.index(u) for u in us]]>0) for us in study_cols)
    keys.append((p,any_detect,g in prog_union))
slots=[(arm,g,gi[g]) for arm in ("up","down") for g in arm_target[arm]]
n_slots=len(slots)
pools=defaultdict(list)
for i,k in enumerate(keys):
    if k[0] and not is_template[i]:
        pools[k].append(i)
orders={}
for _,g,i in slots:
    k=keys[i]
    if not k[0]:
        continue
    pool=np.array(pools[k],dtype=int)
    if len(pool)==0:
        jwrite(CHECK/"matched_generation.json",{"status":"HOLD_empty_candidate_stratum","template_gene":g,"key":str(k)})
        raise RuntimeError(f"No candidates for frozen structure: {g}")
    distance=np.sum((values[pool]-values[i])**2,axis=1)
    take=min(n_slots+20,len(pool))
    closest=np.argpartition(distance,take-1)[:take]
    orders[i]=pool[closest[np.lexsort((pool[closest],distance[closest]))]]

rng=np.random.default_rng(CFG["seed"])
control=[{"control_id":"real","role":"true","signature_id":OX,"up":arm_target["up"],"down":arm_target["down"]}]
trace=[]; quality=[]; replace=[]; seen=set(); outcomes=[]
templates={a:np.array([gi[g] for g in arm_target[a]],dtype=int) for a in arm_target}
for attempt in range(1,CFG["max_generation_attempts"]+1):
    assigned={};used=set()
    for j in rng.permutation(n_slots):
        arm,g,i=slots[j]
        if not keys[i][0]:
            assigned[i]=i
            continue
        ordered=orders[i]
        choices=[]
        for p in ordered:
            if int(p) not in used:
                choices.append(int(p))
                if len(choices)==20:
                    break
        if not choices:
            break
        selected=int(rng.choice(choices))
        used.add(selected)
        assigned[i]=selected
    if len(assigned)!=n_slots:
        trace.append({"attempt":attempt,"status":"REJECT_assignment_capacity"})
        continue
    indices={a:np.array([assigned[int(i)] for i in ix],dtype=int) for a,ix in templates.items()}
    sigkey=tuple(tuple(sorted(indices[x])) for x in ("up","down"))
    if sigkey in seen:
        trace.append({"attempt":attempt,"status":"REJECT_duplicate_signature"})
        continue
    values_w=[]
    for a,ix in templates.items():
        az=indices[a]
        mdiff=np.nanmean(M[az],axis=0)-np.nanmean(M[ix],axis=0)
        for feat,val,st in zip(study_columns,mdiff,norm):
            values_w.append((a,"study_feature",feat,float(val),float(val/st)))
        dd=np.nanmean(pc.to_numpy()[az],axis=0)-np.nanmean(pc.to_numpy()[ix],axis=0)
        for c,delta in zip(unit_ids,dd):
            values_w.append((a,"donor_detection",c,float(delta),np.nan))
    upper_std=max(abs(v[4]) for v in values_w if v[1]=="study_feature")
    upper_det=max(abs(v[3]) for v in values_w if v[1]=="donor_detection")
    if upper_std>.25 or upper_det>.08:
        trace.append({"attempt":attempt,"status":"REJECT_profile_balance","max_abs_SMD":upper_std,"max_abs_detection":upper_det})
        continue
    seen.add(sigkey)
    ref_id=f"ref_{len(control):03d}"
    sig_sets={a:[names[k] if keys[k][0] else f"__NATIVE_ABSENT_{a}_{j}__" for j,k in enumerate(indices[a])]
              for a in ("up","down")}
    assert len(set(sig_sets["up"]+sig_sets["down"]))==n_slots and not ((set(sig_sets["up"]+sig_sets["down"]))&template_set)
    control.append({"control_id":ref_id,"role":"matched_reference","signature_id":OX,**sig_sets})
    trace.append({"attempt":attempt,"status":"PASS","control_id":ref_id,"max_abs_SMD":upper_std,"max_abs_detection":upper_det})
    for arm,scope,feature,diff,smd in values_w:
        quality.append({"control_id":ref_id,"attempt":attempt,"arm":arm,"scope":scope,"feature":feature,"difference":diff,"smd":smd,
                        "match_method":"nearest20 expression, detection, cycle and exact structure"})
    for arm,ix in templates.items():
        for j,k in enumerate(indices[arm]):
            replace.append({"control_id":ref_id,"arm":arm,"template_gene":names[ix[j]],
                            "reference_gene":sig_sets[arm][j],"native_pattern":keys[k][0],
                            "detect_study_pattern":str(keys[k][1]),"readout_union_membership":keys[k][2]})
    if len(control)==1+CFG["B"]:
        break
q=pd.DataFrame(quality)
overview=[]
if len(q):
    for (arm,scope,feat),x in q.groupby(["arm","scope","feature"]):
        a=x.smd.abs() if scope=="study_feature" else x.difference.abs()
        m=float(a.median())
        q95=float(a.quantile(.95))
        tmed,thigh=(.10,.25) if scope=="study_feature" else (.03,.08)
        overview.append({"arm":arm,"scope":scope,"feature":feat,"n":len(a),"median_abs":m,"p95_abs":q95,
                         "max_abs":a.max(),"passes":bool(m<=tmed and q95<=thigh)})
pass_all=len(control)==1+CFG["B"] and len(overview)>0 and all(x["passes"] for x in overview)
write("match_generation_attempts.csv",trace)
write("match_balance_each_arm.csv",q)
write("match_balance_summary.csv",overview)
write("match_mapping.csv",replace,DIR)
write("reference_unit_axes.csv",[{"unit_id":u,**x} for u,x in source_labels.items()],DIR)
p=DIR/"reference_signatures.json"
jwrite(p,control)
pf[study_columns+["detect__"+u for u in unit_ids]].to_csv(DIR/"matching_profiles.csv.gz",index_label="gene",compression="gzip")
src.save("matched_profile_input_hashes.csv")
jwrite(CHECK/"matched_generation.json",{
 "utc":now(),"status":"PASS_BALANCE" if pass_all else "HOLD_BALANCE_OR_99_GENERATION",
 "controls_accepted":len(control)-1,"attempts":len(trace),"arm_sizes":{a:len(x) for a,x in arm_target.items()},
 "empty_nominal_slots":sum(not bool(keys[i][0]) for _,g,i in slots),
 "freeze_sha256":sha(TASK/"ox_matched_reference_freeze.json"),"signatures_sha256":sha(p),
 "author_feature_axis_only":True,
})
print("MATCHING",len(control)-1,"balanced after",len(trace),"attempts",pass_all,flush=True)
if not pass_all:
    raise SystemExit(2)
