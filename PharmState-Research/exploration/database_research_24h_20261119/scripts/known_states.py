from common import *
from scipy.optimize import linprog
import subprocess

FIG5 = "https://github.com/califano-lab/HCMI-single-nuclei/blob/d0806d8e48d63535d33c3c752636bd2e0cf060bd/tumor-model-analysis/Figure-5e-5f-5g-Extended-Data-Figure-7b-7e.ipynb"
FS = "https://doi.org/10.6084/m9.figshare.28410485.v3"
CODE = {"ALS":"PLS", "PLS":"PLS", "GLS":"GLS", "MOS":"MOS", "Unknown":"Unknown"}
KNOWN = ["GLS","MOS","PLS"]
PROG = ["D","cycle_program__common_raw4"]
XCOLS = ["(Intercept)","G","D1","D2","D3","C1","C2","C3"]
AUG = ["state_MOS","state_PLS"]
RSC = Path("D:/Env/R-4.4.0/bin/Rscript.exe")
sources=Sources()
run_cases=TASK/"inputs/state_cases"
run_cases.mkdir(exist_ok=True)
for p in [TASK/"方案_冻结.json", COLOW/"protocol.json", COLOW/"checks/final_acceptance.json", BINARY/"protocol.json",
          TASK/"checks/hcmi_download.json", TASK/"inputs/HCMI_Fig5_d0806d8.ipynb"]:
    sources.add(p,"frozen protocol, final acceptance or label provenance")

nb = jread(TASK/"inputs/HCMI_Fig5_d0806d8.ipynb")
code = ["".join(c["source"]) for c in nb["cells"]]
assert any('ALS state has recently been renamed PLS' in t for t in code)
assert any('.replace({"ALS": "PLS"})' in t for t in code)
assert any('subset of only putative malignant cells' in t for t in code)
version_receipt=jread(TASK/"checks/hcmi_download.json")
assert version_receipt["version_index_verified"] and version_receipt["version"]==3
assert version_receipt["license"]["name"]=="CC BY 4.0"
source_path=BINARY/"tables/共现二元模型_64项逐供者结果及诊断.csv"
sources.add(source_path,"already accepted fixed-full joint-low case and sha256")
archive=read(source_path)
archive=archive[archive.variant.eq("fixed_full")].copy()
assert len(archive)==32 and not archive.duplicated(["unit_id","method"]).any()
score_receipt=read(IVER/"unit_scoring_receipts.csv").set_index("unit_id")

def count(g):
    return {k:int(v) for k,v in g.value_counts(dropna=False).items()}

def model_ok(x):
    cols=x.columns.tolist()
    s=x.iloc[:,1:].std(ddof=1)
    if (s==0).any() or not np.isfinite(s).all():
        return {"rank":np.linalg.matrix_rank(x), "condition":np.nan, "g_residual_fraction":np.nan, "decision":"constant_design_column"}
    sc=np.column_stack([np.ones(len(x)),(x.iloc[:,1:]-x.iloc[:,1:].mean())/s])
    rank=int(np.linalg.matrix_rank(sc, tol=np.linalg.svd(sc,compute_uv=False)[0]*1e-7))
    condition=float(np.linalg.cond(sc))
    zz=x.G.to_numpy()
    control=x.drop(columns="G").to_numpy()
    r=zz-control@np.linalg.lstsq(control,zz,rcond=None)[0]
    resid=float((r@r)/np.sum((zz-zz.mean())**2))
    decision=""
    if rank!=len(cols) or not np.isfinite(condition) or condition>1e8:
        decision="rank_or_condition"
    elif not np.isfinite(resid) or resid<.05:
        decision="near_group_separation"
    return {"rank":rank,"condition":condition,"g_residual_fraction":resid,"decision":decision}

def separate(x,y):
    a=x.to_numpy(float)
    y=y.to_numpy(int)
    v=np.abs(a).max(axis=0)
    m=(2*y-1)[:,None]*a/v
    options={"time_limit":30,"primal_feasibility_tolerance":1e-9,"dual_feasibility_tolerance":1e-9}
    fit=linprog(np.zeros(a.shape[1]),A_ub=-m,b_ub=-np.ones(len(y)),
                bounds=[(None,None)]*a.shape[1],method="highs",options=options)
    if fit.status==0:
        return "COMPLETE_SEPARATION" if np.min(m@fit.x)>=1-1e-7 else "HOLD_INVALID_COMPLETE_RESIDUAL"
    if fit.status!=2:
        return "HOLD_COMPLETE_SOLVER_"+str(fit.status)
    fit=linprog(-np.mean(m,axis=0),A_ub=-m,b_ub=np.zeros(len(y)),
                bounds=[(-1,1)]*a.shape[1],method="highs",options=options)
    if fit.status!=0:
        return "HOLD_WEAK_SOLVER_"+str(fit.status)
    lo=np.min(m@fit.x)
    mean=np.mean(m@fit.x)
    if lo < -1e-8 or mean < -1e-9:
        return "HOLD_INVALID_WEAK_RESIDUAL"
    return "QUASI_SEPARATION" if mean>1e-7 else "NO_SEPARATION_WITHIN_TOLERANCE" if mean<=1e-9 else "HOLD_NUMERICAL_AMBIGUITY"

def n_and_events(d):
    return {f"{p}_{s}":int((d.G.eq(g) if p=="n" else (d.G.eq(g)&d.y.eq(1))).sum())
            for p in ("n","events") for g,s in [(1,"S"),(0,"R")]}

def rate(num,den):
    return num/den if den else np.nan

def state_layer(d, name):
    d=d[d.author_state.eq(name)].copy()
    info=n_and_events(d)
    q={"state":name,**info,"within_state_raw_pp":100*(rate(info["events_S"],info["n_S"])-rate(info["events_R"],info["n_R"])),
       "same_state_observed_both_arms":min(info["n_S"],info["n_R"])>0}
    if name not in KNOWN:
        return q|{"support_status":"HOLD","reason":"unclassified_or_unmatched"},d.iloc[:0]
    if min(info["n_S"],info["n_R"])<100:
        return q|{"support_status":"HOLD","reason":"fewer_than100_original_annotated_per_arm"},d.iloc[:0]
    shared=pd.Series(True,index=d.index)
    reason=[]
    for cov,abbr in zip(PROG,["depth","cycle"]):
        lim=np.quantile(d.loc[d.G.eq(1),cov], [.05,.95], method="linear")
        other=np.quantile(d.loc[d.G.eq(0),cov], [.05,.95], method="linear")
        lo,hi=max(lim[0],other[0]),min(lim[1],other[1])
        q[abbr+"_lo"],q[abbr+"_hi"]=lo,hi
        if lo>=hi:
            reason.append(abbr+"_support_empty")
            shared[:]=False
        else:
            shared&=d[cov].between(lo,hi)
    d=d.loc[shared].copy()
    t=n_and_events(d)
    q.update({"overlap_"+k:v for k,v in t.items()})
    q["within_matched_depth_cycle_pp"]=100*(rate(t["events_S"],t["n_S"])-rate(t["events_R"],t["n_R"]))
    if min(t["n_S"],t["n_R"])<100:
        reason.append("fewer_than100_supported_per_arm")
    if any(d[c].nunique()<4 for c in PROG):
        reason.append("covariate_unique_values_lt4")
    if not reason:
        bins=[]
        for c in PROG:
            qs=np.unique(np.quantile(d[c],[0,.2,.4,.6,.8,1],method="linear"))
            bins.append(np.searchsorted(qs[1:-1],d[c],side="left"))
        tags=pd.DataFrame({"D":bins[0],"C":bins[1],"G":d.G},index=d.index)
        mixed=tags.groupby(["D","C"])["G"].transform("nunique").eq(2)
        tq=n_and_events(d.loc[mixed])
        q["mixed_n_S"],q["mixed_n_R"]=tq["n_S"],tq["n_R"]
        q["mixed_fraction_S"],q["mixed_fraction_R"]=rate(tq["n_S"],t["n_S"]),rate(tq["n_R"],t["n_R"])
        if min(q["mixed_n_S"],q["mixed_n_R"])<100 or min(q["mixed_fraction_S"],q["mixed_fraction_R"])<.5:
            reason.append("mixed_depth_cycle_bins_insufficient")
    if min(t["events_S"],t["events_R"],t["n_S"]-t["events_S"],t["n_R"]-t["events_R"])<2:
        reason.append("zero_or_one_event_or_nonevent_per_arm")
    q["support_status"]="HOLD" if reason else "COMPARABLE"
    q["reason"]=";".join(reason)
    return q,d if not reason else d.iloc[:0]

members=[]; match_units=[]; census=[]; cross=[]; layers=[]; status=[]; queued=[]; locs=set()
sourced_missing="Krieger author final barcode→cluster table not located in verified public article/supplements/counts; see Krieger_states_source_audit.md"
for row in version_receipt["files"]:
    code_lib,case=row["library_model"].split("_",1)
    uid=HCMI+"_"+case.replace("-","_")
    nu=IND/"units"/uid
    gsm=row["GSM"]
    assert uid not in locs
    locs.add(uid)
    axes_path=PROJECT/row["accepted_local_axes"]
    sources.add(axes_path,"original per-library model axes")
    axes=jread(axes_path)
    check_path=nu/"author_obs.csv.gz"
    ax=read(check_path,dtype=str).barcode
    sources.add(check_path,"raw-nucleus axis extracted before new label join")
    assert len(ax)==axes["shape"][0] and ax.is_unique and not ax.isna().any()
    assert Path(axes["path"]).name==f"{gsm}_{row['library_model']}_gt.h5ad"
    m={"dataset_id":HCMI,"gsm":gsm,"unit_id":uid,"donor_id":HCMI+"::"+case,
       "author_sample_id":row["library_model"],"n_input_axis":len(ax),"figshare_id":row["file_id"],
       "figshare_doi":FS,"label_source":row["download_url"],"author_state_source":FIG5}
    path=TASK/"inputs/hcmi_figshare_v3"/row["figshare_filename"]
    if row["status"]!="PASS":
        match_units.append(m|{"status":"HOLD","reason":"label_file_not_verified"})
        continue
    sources.add(path,"author public putative malignant annotation",row["sha256"])
    d=read(path,sep="\t",dtype=str,keep_default_na=False)
    criterion=d["Case ID"].eq(case)&d["Sample ID snRNAseq"].eq(row["library_model"])&d["Tumor or Model"].eq("M")&d["Sample Type"].eq("Frozen-Primary")&d["Original Tissue Site"].eq("Pancreas")
    t=d.loc[criterion,["barcode","PA_subtype_assignment"]].copy()
    t=t.rename(columns={"PA_subtype_assignment":"author_raw_state"})
    t["author_state"]=t.author_raw_state.map(CODE).fillna("Unexpected_author_code")
    wrong_key=set(d.loc[~criterion,"barcode"])&set(ax)
    repeats=t[t.barcode.duplicated(False)]
    duplicate_bcs=set(repeats.barcode)
    conflicts=set(repeats.groupby("barcode").author_raw_state.nunique().loc[lambda x:x>1].index)
    assert t.barcode.str.fullmatch("[ACGT]{16}-1").all() and ax.str.fullmatch("[ACGT]{16}-1").all()
    author=t[~t.barcode.isin(duplicate_bcs)].set_index("barcode")
    good=author.index.intersection(ax)
    missing_author=author.index.difference(ax)
    match_units.append(m|{
        "status":"PASS_VERIFIED_AUTHOR_SUBSET" if len(good)>0 else "HOLD_NO_MATCH",
        "n_file":len(d),"n_qualified_source_key":len(t),"n_wrong_source_key":len(d)-len(t),
        "n_wrong_key_barcode_on_axis":len(wrong_key),"n_duplicate_barcodes":len(duplicate_bcs),
        "n_conflict_barcodes":len(conflicts),"n_author_missing_from_axis":len(missing_author),
        "n_axis_one_to_one":len(good),"axis_coverage":rate(len(good),len(ax)),
        "n_axis_unclassified":int(author.loc[good,"author_state"].eq("Unknown").sum()),
        "n_axis_unmatched":len(ax)-len(good),"palias":"ALS→PLS documented Fig5 cells 30,35",
        "reason":"author putative malignant subset; exact barcodes -1; no rewriting; unmatched status undetermined"})
    pdac_file=IND/"inputs"/uid/"cells.csv.gz"
    sources.add(pdac_file,"original M2 covariates and label audit",score_receipt.loc[uid,"input_sha256"])
    cells=read(pdac_file,dtype={"cell_id":str}).set_index("cell_id",verify_integrity=True)
    assert cells.index.tolist()==ax.tolist()
    for me in METHODS:
        prior=archive[archive.unit_id.eq(uid)&archive.method.eq(me)].iloc[0]
        coord={k:m[k] for k in ("dataset_id","unit_id","donor_id","gsm","figshare_id","label_source")}
        coord.update(method=me,signature_id=OX,drug="oxaliplatin",signature_source="CTRP",program_version="fixed_full")
        vbase=COLOW/"results/per_unit_validated"
        E=vbase/(uid+"_events.csv")
        U=vbase/(uid+"_support.csv")
        sources.add(E,"validated original event counts"); sources.add(U,"validated M2 joint support")
        sl=read(U)
        old=read(E)
        a=old[old.method.eq(me)&old.variant.eq("fixed_full")&old.event.eq("joint_low")].iloc[0]
        s=sl[sl.method.eq(me)].iloc[0]
        for key in ["n_S","n_R","n_event_S","n_event_R"]:
            assert a[key]==prior[key]
        assert a.n_S==s.n_S and a.n_R==s.n_R and bool(s.original_supports_identical)
        if prior.reconstruction_status!="READY":
            status.append(coord|{"status":"HOLD","reason":prior.reconstruction_status,
                                  "original_raw_S_minus_R_pp":100*a.raw_S_minus_R})
            continue
        p=BINARY/prior.case_file
        case_loc=sources.add(p,"validated original event and fixed spline matrix",prior.case_sha256)
        dd=read(p,dtype={"cell_id":str})
        assert dd.cell_id.is_unique and dd.cell_id.isin(ax).all()
        assert set(dd.G)=={0,1} and set(dd.y)<={0,1}
        assert n_and_events(dd)=={"n_S":a.n_S,"n_R":a.n_R,"events_S":a.n_event_S,"events_R":a.n_event_R}
        dd=dd.join(cells[PROG+[OX+"__"+me+"__label"]],on="cell_id",validate="one_to_one")
        assert np.array_equal(dd[OX+"__"+me+"__label"],np.where(dd.G.eq(1),"pred_S","pred_R"))
        assert np.isfinite(dd[PROG]).all(axis=None)
        dd=dd.join(author,on="cell_id",validate="one_to_one")
        dd["join_status"]=np.select(
            [dd.cell_id.isin(conflicts),dd.cell_id.isin(duplicate_bcs),dd.author_state.notna()],
            ["conflict","duplicate","unique"],default="unmatched")
        dd["author_state"]=dd.author_state.fillna("Unmatched")
        dd["author_raw_state"]=dd.author_raw_state.fillna("")
        dd["arm"]=np.where(dd.G.eq(1),"S","R")
        for arm,g in dd.groupby("arm"):
            den=len(g)
            matching=g.join_status.eq("unique")
            k=g.author_state.isin(KNOWN)&matching
            census.append(coord|{"arm":arm,"n_original_support":den,
                "n_one_to_one":int(matching.sum()),"n_duplicate_nonunique":int(g.join_status.eq("duplicate").sum()),
                "n_conflict":int(g.join_status.eq("conflict").sum()),"n_unmatched":int(g.join_status.eq("unmatched").sum()),
                "n_unknown_author":int((matching&g.author_state.eq("Unknown")).sum()),
                "n_other_author":int((matching&g.author_state.eq("Unexpected_author_code")).sum()),
                "n_named_state":int(k.sum()),"n_author_putative_malignant":int(matching.sum()),
                "coverage":float(matching.mean()),"state_coverage":float(k.mean()),
                "event_source":case_loc,"qualification":"GO_verified_author_label_subset"})
            for n in KNOWN+["Unknown","Unexpected_author_code","Unmatched"]:
                z=g[g.author_state.eq(n)]
                alle=int(g.y.sum())
                matched_e=int(g.loc[matching,"y"].sum())
                cross.append(coord|{"arm":arm,"author_state":n,
                    "author_raw_codes":"|".join(sorted(set(z.author_raw_state)-{""})),
                    "n_cells":len(z),"n_colow":int(z.y.sum()),"n_original_support":den,
                    "n_matched_support":int(matching.sum()),"n_original_colow":alle,"n_matched_colow":matched_e,
                    "fraction_colow_in_state":rate(int(z.y.sum()),len(z)),
                    "state_fraction_of_all_arm":rate(len(z),den),
                    "state_fraction_of_matched_arm":rate(len(z),int(matching.sum())) if n!="Unmatched" else np.nan,
                    "state_fraction_of_all_colow":rate(int(z.y.sum()),alle),
                    "state_fraction_of_matched_colow":rate(int(z.y.sum()),matched_e) if n!="Unmatched" else np.nan,
                    "case_locator":case_loc})
        named=dd[dd.author_state.isin(KNOWN)&dd.join_status.eq("unique")]
        d2=n_and_events(named)
        eligible=[]
        for state in KNOWN+["Unknown","Unexpected_author_code","Unmatched"]:
            L,used=state_layer(dd,state)
            layers.append(coord|L|{"case_locator":case_loc})
            if L["support_status"]=="COMPARABLE":
                eligible.append(used)
        kept=pd.concat(eligible,ignore_index=True) if eligible else dd.iloc[:0].copy()
        st=n_and_events(kept)
        record=coord|{
            "case_id":prior.case_id,"case_locator":case_loc,
            "original_raw_S_minus_R_pp":100*a.raw_S_minus_R,"original_logit_S_minus_R_pp":100*prior.standardized_difference,
            "named_subset_raw_pp":100*(rate(d2["events_S"],d2["n_S"])-rate(d2["events_R"],d2["n_R"])),
            "named_subset_n_S":d2["n_S"],"named_subset_n_R":d2["n_R"],
            "named_subset_events_S":d2["events_S"],"named_subset_events_R":d2["events_R"],
            "retained_states":"|".join(sorted(kept.author_state.unique())),
            "n_comparable_states":len(eligible),
            **{f"stable_subset_{k}":v for k,v in st.items()},
            "stable_subset_raw_pp":100*(rate(st["events_S"],st["n_S"])-rate(st["events_R"],st["n_R"]))
        }
        if len(eligible)<2:
            status.append(record|{"status":"HOLD","reason":"fewer_than_two_comparable_named_states"})
            continue
        # The reference is the first retained state in fixed alphabetical order.
        levels=sorted(kept.author_state.unique())
        xa=kept[XCOLS].copy()
        for state in levels[1:]:
            xa["state_"+state]=kept.author_state.eq(state).astype(float)
        design0=model_ok(xa[XCOLS])
        design1=model_ok(xa)
        for nm, v in [("baseline",design0),("adjusted",design1)]:
            record.update({nm+"_"+k:y for k,y in v.items()})
        if design0["decision"] or design1["decision"]:
            status.append(record|{"status":"HOLD","reason":"design_rank_or_overlap"})
            continue
        checks=[separate(x,kept.y) for x in (xa[XCOLS],xa)]
        record.update(separation_baseline=checks[0],separation_adjusted=checks[1])
        if not all(x=="NO_SEPARATION_WITHIN_TOLERANCE" for x in checks):
            status.append(record|{"status":"HOLD","reason":"separation_diagnostic"})
            continue
        fout=write(prior.case_id+".csv",pd.concat([kept[["y"]],xa],axis=1),run_cases)
        queued.append({"case_id":prior.case_id,"file":fout.name})
        status.append(record|{"status":"READY","reason":""})

for a in archive[archive.dataset_id.eq(PDAC)].itertuples():
    coord={"dataset_id":PDAC,"unit_id":a.unit_id,"donor_id":a.donor_id,"method":a.method,
           "signature_id":OX,"drug":"oxaliplatin","signature_source":"CTRP","program_version":"fixed_full"}
    for arm in ("S","R"):
        n=getattr(a,"n_"+arm)
        census.append(coord|{"arm":arm,"n_original_support":n,
            "n_one_to_one":0,"n_unmatched":n,"coverage":0.0 if n>0 else np.nan,
            "qualification":"HOLD_missing_author_barcode_state_map","label_source":"https://zenodo.org/records/5552404"})
    layers.append(coord|{"state":"Author_annotation_unavailable","n_S":a.n_S,"n_R":a.n_R,"events_S":a.n_event_S,
        "events_R":a.n_event_R,"support_status":"HOLD","reason":sourced_missing,
        "case_locator":diskpath(source_path)})
    status.append(coord|{"status":"HOLD","reason":sourced_missing,"case_id":a.case_id,
        "original_raw_S_minus_R_pp":100*a.raw_S_minus_R,"original_logit_S_minus_R_pp":100*a.standardized_difference})
write("hcmi_state_library_receipts.csv",match_units)
write("known_state_match_by_arm.csv",census)
write("known_state_composition_and_events.csv",cross)
write("known_state_within_state_support.csv",layers)
sf=pd.DataFrame(status)
if queued:
    write("queue.csv",queued,run_cases)
    with (TASK/"logs/state_models_R.log").open("w",encoding="utf-8") as log:
        cp=subprocess.run([str(RSC),"--vanilla","scripts/fit_states.R"],cwd=TASK,stdout=log,stderr=subprocess.STDOUT)
    if cp.returncode!=0:
        sf.loc[sf.status.eq("READY"),["status","reason"]]=["HOLD","state_R_execution_failed"]
    else:
        fitted=read(run_cases/"fits.csv")
        assert fitted.case_id.is_unique and set(fitted.case_id)=={d["case_id"] for d in queued}
        sf=sf.merge(fitted,on="case_id",how="left",validate="one_to_one")
        ready=sf.status.eq("READY")
        sf.loc[ready,"status"]=sf.loc[ready,"fit_status"]
        sf.loc[ready,"reason"]=sf.loc[ready,"fit_reason"]
else:
    (TASK/"logs/state_models_R.log").write_text("No eligible diagnostic case met both support and event gates.\n",encoding="utf-8")
for c in ["baseline_pp","state_adjusted_pp","state_adjusted_minus_baseline_pp"]:
    if c not in sf.columns:
        sf[c]=np.nan
assert len(sf)==32 if len(match_units)==4 and all(a["status"]=="PASS_VERIFIED_AUTHOR_SUBSET" for a in match_units) else len(sf)<=32
for col in ["original_raw_S_minus_R_pp","original_logit_S_minus_R_pp"]:
    assert col in sf
write("known_state_donor_model_pairs.csv",sf)
sources.save("known_state_input_hashes.csv")
jwrite(CHECK/"known_state_complete.json",{
 "time_utc":now(),"library_rows":len(match_units),"group_rows":len(census),"state_rows":len(layers),
 "hcm_cases":int(sf.dataset_id.eq(HCMI).sum()),"model_slots":len(sf),"n_sent_to_fit":len(queued),
 "fit_status":{str(k):int(v) for k,v in sf.status.value_counts().items()},
 "alias_verified_in_author_notebook":{"ALS":"PLS","evidence_cells":[30,35]},
 "n_k_cannot_match":int(sf.dataset_id.eq(PDAC).sum()),"acceptance_scope":"mapping, numerics and exploratory estimates only",
})
print("Known-state technical completion, fitted status",sf.groupby(["dataset_id","status"]).size().to_dict(),flush=True)
