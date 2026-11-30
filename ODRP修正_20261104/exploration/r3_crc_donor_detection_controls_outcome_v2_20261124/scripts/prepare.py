"""Seal the narrow authorization, exact arrays, and rule version before new outcome fits."""
from context import *
from scipy import sparse

def freeze():
    destination=ROOT/"protocol.json"
    if destination.exists():
        meta=load(destination)
        verify_scientific_inputs(meta)
        assert meta["version"]==VERSION
        print("Existing local authorization verified",meta["time_beijing"],flush=True)
        return
    assert not (ROOT/"fits").exists()
    policy=load(REPAIR/"current_repair_release.json")
    errata=REPAIR/policy["active_eligibility_errata"]
    assert STUDY not in load(errata)["overrides"]
    prior=load(V1/"checks/delivery.json")
    assert prior["blinded_rank_fields_all_null"] and prior["distinct_native_nuclei"]==48827
    verify([prior["database"],prior["technical_checks"]])
    vplan=load(V1/"protocol.json")
    verify(vplan["sources"]+vplan["sealed_outputs"])
    protected=REPAIR/"manuscript/r1_r4_integrated_20261123"
    files=[ROOT/"局部放行与冻结规则.md",REPAIR/"current_repair_release.json",errata,V1/"冻结方案.md",V1/"protocol.json",
        V1/"checks/delivery.json",V1/"checks/verification.json",V1/"inputs/units.csv",V1/"tables/donor_controls.csv",
        V1/"tables/donor_summary.csv",V1/"tables/control_summary.csv",V1/"scripts/common.py",GENES,M1,OLD/"protocol.json",
        OLD/"scripts/model.R",OLD/"scripts/evaluate.py",OLD/"inputs/roster.csv",OLD/"tables/primary_real_replay.csv",
        OLD/"tables/primary_study_ranking.csv",OLD/"tables/primary_leave_one_donor_out.csv",
        protected/"R1–R4_Results_中文工作稿.md",protected/"主图与补充材料.md",
        protected/"figures/Fig1_irinotecan_R3.pdf",protected/"figures/Fig1_irinotecan_R3.png",
        PROJECT/".agents/skills/statistical-analysis/SKILL.md",PROJECT/".agents/skills/scientific-visualization/SKILL.md"]
    units=read(V1/"inputs/units.csv")
    expected=read(OLD/"inputs/roster.csv").query("dataset_id==@STUDY").set_index("unit_id")
    assert units.unit_id.tolist()==UNITS and units.n_registered.sum()==48827 and units.donor_id.nunique()==9
    assert all(units.tissue.eq("tumor"))
    table=units[["dataset_id","donor_id","donor","unit_id","GEX_gsm","GEX_library","n_registered"]].copy()
    for bank in ("A","B"):
        gate=load(R2/"checks"/("bank_"+bank+"_gate.json"))
        assert gate["qualified"]==199 and gate["attempts"]==199
        files+= [R2/"controls"/("crc_donor_detection_"+bank)/"all_sets.json",R2/"checks"/("bank_"+bank+"_gate.json")]
    for u in units.itertuples(index=False):
        orig=expected.loc[u.unit_id]
        assert (orig.donor_id,orig.gsm,orig.n_registered)==(u.donor_id,u.GEX_gsm,u.n_registered)
        raw=RAW/u.unit_id
        profile=load(OLD/"cache"/u.unit_id/"profile.json")
        verify(profile["source_files"])
        assert PROJECT/orig.case_file==raw/"cells.csv.gz" and PROJECT/orig.raw_folder==raw
        files += [raw/x for x in ("cells.csv.gz","genes.txt","cells.txt","p.bin","i.bin","x.bin","matrix.json")]
        files += [OLD/"fits/real"/u.unit_id/"support.bin"]
        for bank in ("REAL","A","B"):
            sc=scores(bank,u.unit_id); ck=load(sc/"score.json")
            verify(ck["files"])
            assert ck["n_input"]==u.n_registered and ck["n_sets"]==len(ids(bank))
            assert (sc/"set_ids.txt").read_text(encoding="utf-8-sig").splitlines()==ids(bank)
            files+=[sc/key for key in ("set_ids.txt","ucell.bin","bcs.bin","ucell_labels.bin","bcs_labels.bin","joint.bin","group_audit.csv","score.json")]
        for bank in ("A","B"):
            files.append(V1/"cache"/bank/"support"/u.unit_id/"membership.bin")
    table["raw_rel"]=table.unit_id.map(lambda u:os.path.relpath(RAW/u,ROOT).replace(os.sep,"/"))
    write(ROOT/"inputs/units.csv",table)
    files.append(ROOT/"inputs/units.csv")
    save(destination,dict(version=VERSION,time_beijing=now(),scope="User-authorized local exploratory outcome analysis only",
        release=policy["release"],global_scientific_gate=policy["scientific_method_gate"],authorization=record(ROOT/"局部放行与冻结规则.md"),
        frozen_design=record(V1/"protocol.json"),study=STUDY,signature="sig-20898",readout=Y,n_genes=164,
        units=UNITS,bank_ids={b:ids(b) for b in ("A","B")},expected_inputs=48827,n_planned_unit_contrasts=3591,
        ranking="Separate full-nine matched-donor/identical-culture banks; include equal in k; type-7 quantiles; both leave-one denominator rules.",
        fixed_inputs=[record(f) for f in dict.fromkeys(files)]))
    local_event("local_outcome_scope_sealed","User authorization recorded before evaluating control outcomes.",["statistical-analysis"])
    print("Sealed CRC scope and historical inputs",flush=True)

def verify_outcome():
    prog=load(GENES)["cycle_program"]["common_raw4_remove_all11"]
    assert len(set(prog))==len(prog)==164
    countchecks=[]
    for u in read(ROOT/"inputs/units.csv").itertuples(index=False):
        raw=RAW/u.unit_id
        genes=(raw/"genes.txt").read_text(encoding="utf-8-sig").splitlines()
        cells=(raw/"cells.txt").read_text(encoding="utf-8-sig").splitlines()
        ptr=np.fromfile(raw/"p.bin","<i4")
        ix=np.memmap(raw/"i.bin","<i4",mode="r"); x=np.memmap(raw/"x.bin","<f8",mode="r")
        idx=np.array([genes.index(g) for g in prog])
        d=read(raw/"cells.csv.gz",usecols=["cell_id","D","n_counts",Y])
        assert d.cell_id.tolist()==cells and len(cells)==u.n_registered
        vals=np.empty(u.n_registered)
        totals=np.empty(u.n_registered)
        for a in range(0,len(cells),128):
            z=min(len(cells),a+128); k,l=ptr[a],ptr[z]
            mat=sparse.csc_matrix((x[k:l],ix[k:l],ptr[a:z+1]-k),shape=(len(genes),z-a))
            totals[a:z]=np.asarray(mat.sum(axis=0)).ravel()
            vals[a:z]=np.log1p(mat[idx,:].toarray()*10000/totals[a:z]).mean(axis=0)
        assert np.array_equal(totals,d.n_counts) and np.allclose(d.D,np.log1p(totals),atol=2e-14,rtol=0)
        y=d[Y].to_numpy(); finite=np.isfinite(y)
        assert np.array_equal(finite,np.isfinite(vals))
        err=float(abs(y[finite]-vals[finite]).max())
        assert err<2e-12
        countchecks.append(dict(unit_id=u.unit_id,donor_id=u.donor_id,GEX_gsm=u.GEX_gsm,n_registered=u.n_registered,
                    mapped_outcome_genes=len(idx),finite_outcomes=int(finite.sum()),missing_outcomes=int((~finite).sum()),
                    min_raw_total=int(totals.min()),max_raw_total=int(totals.max()),max_abs_archived_vs_raw=err,
                    native_ids_identical=True))
    write(CHECK/"outcome_from_raw.csv",countchecks)
    print("Verified fixed cycle RNA directly from raw counts for",sum(t["n_registered"] for t in countchecks),"native nuclei",flush=True)
if __name__=="__main__":
    freeze()
    verify_outcome()
