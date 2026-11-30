from scoring import *
import argparse
import gc
import sys

pa=argparse.ArgumentParser()
pa.add_argument("mode",choices=["real","controls"])
args=pa.parse_args()
mode=args.mode
DIR=TASK/"inputs"/"matched_reference"
plan=jread(CHECK/"matched_generation.json")
sigfile=DIR/"reference_signatures.json"
assert plan["status"]=="PASS_BALANCE" and sha(sigfile)==plan["signatures_sha256"]
if mode=="controls":
    assert jread(CHECK/"matched_real_replay.json")["status"]=="PASS_REAL_REPLAY"
sigs=jread(sigfile)
sigs=sigs[:1] if mode=="real" else sigs[1:]
units=read(DIR/"reference_unit_axes.csv")
CFG=jread(TASK/"ox_matched_reference_freeze.json")
assert sha(TASK/"ox_matched_reference_freeze.json")==plan["freeze_sha256"]

for u in units.itertuples():
    box=DIR/u.unit_id
    box.mkdir(exist_ok=True)
    rc=box/(mode+"_score_receipt.json")
    if rc.exists():
        z=jread(rc)
        if z.get("status")=="PASS" and z.get("signatures_sha256")==sha(sigfile) and z.get("score_script_sha256")==sha(Path(__file__)):
            names=[mode+"_scores.bin",mode+"_labels.bin",mode+"_groups.csv",mode+"_ucell_check.json"]
            if all((box/n).is_file() and sha(box/n)==z["outputs"][n] for n in names):
                print("SCORE_RESUME",u.unit_id,mode,flush=True)
                continue
    with (TASK/"logs"/("reference_"+mode+"_"+u.unit_id+".log")).open("wb") as log:
        cp=subprocess.run([RSC,"--vanilla","scripts/reference_ucell.R",u.unit_id,mode],cwd=TASK,
                          stdout=log,stderr=subprocess.STDOUT)
    if cp.returncode!=0:
        raise RuntimeError(f"UCell reference failed: {u.unit_id}; exit {cp.returncode}")
    check=box/(mode+"_ucell_check.json")
    ucheck=jread(check)
    X,genes,cells=read_bin(TASK/u.matrix_dir)
    gi={g:i for i,g in enumerate(genes)}
    aligned_cells=[u.source_specimen+":"+c for c in cells] if u.dataset_id==PDAC else cells
    data=read(TASK/u.input_file,dtype={"cell_id":str},float_precision="round_trip")
    assert aligned_cells==data.cell_id.tolist() and len(cells)==u.n_cells
    totals=np.asarray(X.sum(axis=0,dtype=np.int64)).ravel()
    assert np.array_equal(totals,data.n_counts)
    assert ucheck["source_total_UMI"]==int(totals.sum(dtype=np.int64))
    nu=len(sigs)*2
    r=np.fromfile(box/(mode+"_ucell_arms.bin"),"<f8").reshape(nu,len(cells),order="F")
    U=r[::2,:]-r[1::2,:]
    # Identical arm-wise sparse sum / sum-of-squares formula as the archived
    # score_and_group.py. Native zeros contribute to the sample SD denominator.
    Y=X.copy()
    Y.data=np.log1p(Y.data*np.repeat(10000/totals,np.diff(X.indptr)))
    Y2=Y.multiply(Y)
    D=X.copy()
    D.data=np.ones_like(D.data)
    ix=[np.array([gi[g] for g in s[arm] if g in gi],dtype=int) for s in sigs for arm in ("up","down")]
    sizes=np.array([len(z) for z in ix])
    assert sizes.min()>=200 and sizes.tolist()==ucheck["native_n_arms"]
    W=sparse.csr_matrix((np.ones(sizes.sum()),(np.repeat(np.arange(nu),sizes),np.concatenate(ix))),
                        shape=(nu,len(genes)))
    sm=(W@Y).toarray()
    sq=(W@Y2).toarray()
    av=sm/sizes[:,None]
    sd=np.sqrt(np.maximum((sq-sm**2/sizes[:,None])/(sizes[:,None]-1),0))
    with np.errstate(divide="ignore",invalid="ignore"):
        arm=av*(sm-sd)/(av+sd)
    n_detect=(W@D).toarray()
    nonempty=(n_detect[::2]+n_detect[1::2])>=50
    B=np.round(np.nan_to_num(arm[::2],nan=0)-np.nan_to_num(arm[1::2],nan=0),2)
    B[(np.isnan(arm[::2])&np.isnan(arm[1::2]))|~nonempty]=np.nan
    U[~nonempty]=np.nan
    out_s=np.empty((len(cells),nu),dtype="<f8",order="F")
    out_l=np.empty((len(cells),nu),dtype=np.int8,order="F")
    cmap={"not_scored":0,"pred_S":1,"pred_R":-1,"boundary_tie":2,"middle":3,"unclassifiable":4}
    all_group=[]
    replay=[]
    for j,s in enumerate(sigs):
        for k,(method,v) in enumerate(zip(METHODS,[U[j],B[j]])):
            label,info=classify(v)
            if mode=="real":
                old=data[OX+"__"+method+"__score"].to_numpy()
                expected=data[OX+"__"+method+"__label"].to_numpy()
                same_nan=np.array_equal(np.isfinite(old),np.isfinite(v))
                delta=float(np.max(np.abs(old[np.isfinite(old)]-v[np.isfinite(v)]))) if same_nan else np.inf
                same_label=np.array_equal(label,expected)
                replay.append({"method":method,"max_score_abs":delta,"same_finite_axis":same_nan,
                               "same_labels":same_label,"n_label_mismatches":int((label!=expected).sum())})
                if delta>=1e-10 or not same_nan or not same_label:
                    jwrite(box/"real_mismatch.json",{"unit_id":u.unit_id,"method":method,
                                                        "max_score_abs":None if not np.isfinite(delta) else delta,
                                                        "same_finite":same_nan,"n_mismatch":int((label!=expected).sum())})
                    raise ValueError(f"Real score or label replay failed: {u.unit_id} {method}")
            out_s[:,j*2+k]=v
            out_l[:,j*2+k]=[cmap[t] for t in label]
            all_group.append({"batch":mode,"control_id":s["control_id"],"unit_id":u.unit_id,"dataset_id":u.dataset_id,
                              "donor_id":u.donor_id,"method":method,"signature_id":OX,"signature_source":"CTRP",
                              "n_input":len(cells),"n_eligible_up":sizes[2*j],"n_eligible_down":sizes[2*j+1],**info})
    out_s.ravel(order="F").tofile(box/(mode+"_scores.bin"))
    out_l.ravel(order="F").tofile(box/(mode+"_labels.bin"))
    write(mode+"_groups.csv",all_group,box)
    names=[mode+"_scores.bin",mode+"_labels.bin",mode+"_groups.csv",mode+"_ucell_check.json"]
    jwrite(rc,{"status":"PASS","utc":now(),"unit_id":u.unit_id,"mode":mode,"n_cells":len(cells),
               "n_signatures":len(sigs),"signatures_sha256":sha(sigfile),"score_script_sha256":sha(Path(__file__)),
               "outputs":{n:sha(box/n) for n in names},"real_score_replay":replay})
    print("REFERENCE_SCORES",u.unit_id,mode,len(sigs),flush=True)
    del X,Y,Y2,D,r,n_detect,arm,B,U
    gc.collect()
