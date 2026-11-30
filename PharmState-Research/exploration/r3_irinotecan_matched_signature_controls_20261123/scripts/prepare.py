from study import *
import argparse
import platform
import subprocess
def prepare():
    dirs()
    if (CHK/"plan.json").exists():freeze_check();print("PROTOCOL_VERIFIED");return
    release=load(REPAIR/"current_repair_release.json")
    assert release["scientific_method_gate"]=="HOLD_FOR_SCIENTIFIC_VALIDATION"
    err=load(REPAIR/release["active_eligibility_errata"]);assert not set(STUDIES)&set(err["overrides"])
    t=real();cy=outcomes();assert len(set(cy))==164 and not set(cy)&set(t["up"]+t["down"])
    m=read(CYCLE/"inputs/unit_roster.csv")
    actual=read(PREV/"tables/unit_effects.csv");actual=actual[actual.comparison.eq("both")].set_index("unit_id")
    for s,n,pos,S,R in zip(PRIMARY,(9,12),(8,12),(6543,6968),(6518,7042)):
        z=actual[actual.dataset_id.eq(s)];assert len(z)==n and z.effect164.gt(0).sum()==pos and z.fit_S.sum()==S and z.fit_R.sum()==R
    ids=read(PD/"assets/PDO_metadata.csv").set_index("pdo_id")
    rows=[]
    for w in m.itertuples():
        s=w.dataset_id;u=w.unit_id;study_id=ids.loc[u,"source_id"] if s==PRIMARY[1] else u
        raw={
          PRIMARY[0]:CRC/"inputs/scoring"/u, PRIMARY[1]:SCO/"inputs"/study_id,
          "GSE297148":IND/"units"/u,"GSE185214":IND/"units"/u,"GSE173278":PILOT/"units"/u,
          "GSE214295":DB24/"inputs/independent_214295"/u}[s]
        ok=pd.notna(w.input_file)
        if ok:assert (raw/"x.bin").exists(),str(raw)
        old=actual.loc[u]
        rows.append(dict(dataset_id=s,donor_id=w.donor_id,unit_id=u,source_id=study_id,gsm=w.gsm,n_registered=w.n_registered,
             input_present=ok,raw_folder=loc(raw) if ok else None,case_file=loc(CYCLE/w.input_file) if ok else None,
             historical_status=old.status,old_reason=old.reason,old_real_effect=old.effect164,
             old_real_S=old.fit_S,old_real_R=old.fit_R,source_hold_reason=w.input_hold_reason,
             official_rank_file=loc(PD/"cache"/(study_id+".ranks.rds")) if s==PRIMARY[1] else None))
    write(IN/"roster.csv",rows)
    protocol={"frozen_at":now(),"version":"1.0","primary":PRIMARY,"possible_extension":EXTRA,"known":"Frozen two-method high vs low real CRC +0.0878 (8/9), Krieger +0.1771 (12/12). Old CRC 199 replaced readout, here only grouping genes change.",
         "seed":SEED,"planned_per_study":199,"real_signature":SIG,"response":"fixed 164 mean log1p(CP10k); no signature dependence of outcome",
         "unit_and_scoring":"Frozen raw UMI, exact native features and cell IDs. UCell 2.8.0 average ties, maxRank=1500, actual measured arm size. Beyondcell original signed arms on log1p CP10k, sample SD, sign difference rounded to 2 decimals, >=50 detected across arms; min 200 mapped per arm in each eligible unit. Strict original quartile rules; >=400 finite, 4 distinct, >=100 each tail. Test both parents then S/S vs R/R; ties never middle or tail.",
         "mapping":"500 disjoint named slots, up250/down250. Exact vector of measured/absent across raw unit axes (within both studies for shared bank). Absent slots get genuine off-platform GENCODE v44 or other verified native human gene names; no expression imputation. Exclude true genes, all 164 outcomes, ambiguous technical keys, and numeric duplicate variants of excluded symbols.",
         "matching":"For each native gene use culture mean log1p(CP10k) and fraction RNA counts>0, aggregate equal units per donor then equal donors per study. Shared kNN in four raw standardized features (two per study), plus two rank-percentile coordinates per study. Scale using all measured features; rank coordinates weighted 0.5. Same measured-mask first, prioritized large feature norm/rare strata first; random pick without replacement from up to 24 nearest unused candidates. Independent replicate seeds. Keep every failure and no redraw for effects. Same name cannot occur twice in a set. Matching uses no cycle phenotype or correlations. Off-axis slots compete in their own mask.",
         "match_QC":"Each arm must preserve mapped counts in every unit, physical 250 slots. Per study and arm on measured genes: absolute difference of equal-donor mean expression/detection divided by pooled arm SD <=0.10 for both, two-sample KS statistic <=0.12 for both, 95th percentile across units of absolute arm mean detection gap <=0.03 and expression gap <=0.05. A failed list is not used in a qualified rank.",
         "bank_choice":"Try 199 common lists first, before any control outcomes. If at least 190/199 simultaneously pass in both studies, use common bank in both; otherwise generate exactly 199 study-specific lists per study from separate fixed seed streams. No tuning. Extension uses same criteria, study-specific lists to match its own assay and raw units.",
         "RNA_model":"Original R preflight and design: M1 group + ns(log1p(total RNA),3), intersect 5th-95th depth ranges, >=100 per arm and mixed bins, >=0.5 mixed fraction, >=4 distinct depths, full rank, kappa <=1e8, residual group variance fraction >=.05, outcome variance >1e-12.",
         "ranking":"Real and control use identical eligible cultures in each donor, then equal donors. One-sided k=sum(control >= real on same donors/units), smoothed (k+1)/(m+1), type7 median and 2.5th/97.5th percentile of control effects. Primary fixed 9/12 full roster; partial separately and retain zero-coverage. Leave one donor: fixed full-list bank and alternative all lists covering remaining fixed roster, comparable cultures each time. Donor results including reverse/abs<0.01 in tables.",
         "extension_rule":"Both primary studies require >=190 quality-passing lists out of 199, >=100 complete-donor controls each, and (k+1)/(m+1) <=.05 in both. 100 ensures minimum rank step under .01. Donor omission is sensitivity, not an extra gate. If triggered test remaining four study strata with their original real-eligible donor/units, separately report complete registered-roster rank (unavailable if true signature cannot cover registered donors) and eligible-scope rank. No pooled ranking across studies.",
         "scope":"Internal descriptive expression comparison, observational ranking; no release change.","software":{"Python":platform.python_version(),"numpy":np.__version__,"pandas":pd.__version__,"R":subprocess.check_output([str(RS),"--version"],text=True,stderr=subprocess.STDOUT).strip()}}
    save(ROOT/"protocol.json",protocol)
    paths=[ROOT/"protocol.json",IN/"roster.csv",HAND,REPAIR/"README.md",REPAIR/"current_repair_release.json",REPAIR/release["active_eligibility_errata"],
           PREV/"protocol.json",PREV/"tables/study_summary.csv",PREV/"tables/donor_effects.csv",PREV/"tables/unit_effects.csv",PREV/"scripts/models.R",
           CYCLE/"tables/crc_background_summary.csv",CYCLE/"inputs/unit_roster.csv",GENES,SIGN,REF/"support_lib.R",IND/"score_formulas.py",IND/"score_adapter.R",
           PD/"score_ucell_cached.R",PD/"score_and_group.py",PD/"freeze_controls.py",SCO/"run_scoring.py",GTF]
    save(CHK/"plan.json",{"frozen_at":now(),"no_new_control_outcome":True,"core":[ack(p) for p in paths]})
    event("plan_frozen","Two primary studies; real benchmark and matching/rank/extension rules locked before new control scores or effects")
    print("PLAN_FROZEN",len(rows))
def profile(phase):
    freeze_check()
    for u in roster(phase).itertuples(index=False):
        if not u.input_present:continue
        dest=CACHE/u.unit_id;dest.mkdir(exist_ok=True);out=dest/"feature_profiles.csv.gz";ck=dest/"profile.json"
        if ck.exists():
            verify(load(ck)["files"]);continue
        genes,cs,_,meta=rawinfo(u);d=case(u);check_axis(u,d,cs)
        gi={g:i for i,g in enumerate(genes)}
        yidx=[gi[g] for g in outcomes()];n=len(cs)
        exp=np.zeros(len(genes));count=np.zeros(len(genes),dtype=np.int64)
        yerror=0.
        for a,b,mat in read_counts(u):
            assert mat.has_sorted_indices and np.all(mat.data>0) and np.all(mat.data==np.floor(mat.data))
            total=np.asarray(mat.sum(axis=0)).ravel()
            assert np.array_equal(total,d.n_counts.to_numpy()[a:b])
            value=np.log1p(mat.data*np.repeat(10000/total,np.diff(mat.indptr)))
            exp+=np.bincount(mat.indices,weights=value,minlength=len(genes));count+=np.bincount(mat.indices,minlength=len(genes))
            y=np.log1p(mat[yidx,:].toarray()*(10000/total)[None,:]).mean(axis=0)
            err=np.abs(y-d[Y].to_numpy()[a:b]);assert np.isfinite(err).all() and err.max()<1e-11
            yerror=max(yerror,float(err.max()))
        write(out,pd.DataFrame({"gene":genes,"mean_logCP10k":exp/n,"detection":count/n,"detected_cells":count}),gz=True)
        raw=folder(u);sources=[ack(raw/f) for f in ("genes.txt","cells.txt","matrix.json","x.bin","i.bin","p.bin","ucell.csv")]
        if pd.notna(u.official_rank_file):sources.append(ack(PROJECT/current_source_path(u.official_rank_file)))
        sources.append(ack(PROJECT/current_source_path(u.case_file)))
        save(ck,{"time":now(),"dataset_id":u.dataset_id,"unit_id":u.unit_id,"source_files":sources,"files":[ack(out)],"max_164_error":yerror,
                 "native_features":len(genes),"n_cells":n,"total_UMI":meta["total_UMI"],"mapped_up_down":[sum(g in gi for g in real()[arm]) for arm in ("up","down")]})
        print("PROFILE",u.unit_id,n,flush=True)
if __name__=="__main__":
    a=argparse.ArgumentParser();a.add_argument("phase",choices=["plan","primary","extension"]);cmd=a.parse_args()
    if cmd.phase=="plan":prepare()
    else:profile(cmd.phase)
