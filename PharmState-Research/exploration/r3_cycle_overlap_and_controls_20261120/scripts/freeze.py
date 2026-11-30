"""Freeze the source units and analysis rules before new results."""
from common import *


def roster():
    old = read(REFINE/"metadata/units.csv")
    old = old[old.is_main&old.dataset_id.isin(REPLAY)]
    a = read(ARCHIVE_UNITS)
    normed = a[a.version.eq(VERSION)].drop_duplicates("unit_id").set_index("unit_id")
    src = []
    rows = []

    def add(data,root,case_col,hold_col,support=False):
        for u in data.itertuples(index=False):
            x = normed.loc[u.unit_id]
            assert x.dataset_id==u.dataset_id and x.donor_id==u.donor_id
            case = getattr(u,case_col)
            case = root/case if pd.notna(case) and case else None
            support_path = root/"support"/(u.unit_id+".rds") if support else None
            labels = PROJECT/x.labels_source if case is not None and pd.notna(x.labels_source) else None
            why = getattr(u,hold_col)
            if case is None:
                assert u.dataset_id==GBM and why=="fewer_than400_registered_cells" and x.registered_n<400
            else:
                assert not pd.isna(case) and labels is not None
            for p in (case,support_path,labels):
                if p is not None:
                    src.append(p)
            rows.append({"dataset_id":u.dataset_id,"unit_id":u.unit_id,"donor_id":u.donor_id,
                         "n_registered":int(x.registered_n),"input_file":rel(case) if case else "",
                         "archive_support":rel(support_path) if support_path else "",
                         "labels_file":rel(labels) if labels else "",
                         "input_hold_reason":"" if pd.isna(why) else why,
                         "gsm":None if pd.isna(x.gsm) else x.gsm,
                         "stratum":getattr(u,"stratum","all")})

    add(old,REFINE,"input_file","pre_score_hold",True)
    add(read(IND/"metadata/units.csv"),IND,"input_file","pre_score_hold",True)
    add(read(PRIOR/"tables/independent_unit_qualification.csv"),PRIOR,"case_file","reason")
    add(read(CRC_SCORED),SNAPSHOT,"case_file","reason")
    r = pd.DataFrame(rows)
    assert len(r)==83 and r.unit_id.is_unique and set(r.unit_id)==set(a.unit_id)
    assert dict(r.groupby("dataset_id").unit_id.size())=={
        PDAC:12,GBM:51,HCMI:4,"GSE185214":4,"GSE214295":3,CRC:9}
    assert len(r[r.input_file.eq("")])==26
    return r,list(dict.fromkeys(src))


def main():
    if (CHECK/"freeze.json").exists():
        frozen()
        print("FROZEN_INPUTS_VERIFIED")
        return
    plan = load(PROTOCOL)
    release = load(REPAIR/"current_repair_release.json")
    assert release["scientific_method_gate"]=="HOLD_FOR_SCIENTIFIC_VALIDATION"
    assert not release["allow_full_scientific_analysis"] and not release["allow_production_website_import"]
    assert load(SNAPSHOT/"checks/final_qa.json")["status"]=="PASS"
    r,sources = roster()
    write(ROSTER,r)
    full,reduced,removed,union,s = gene_sets()
    s = {x["signature_id"]:x for x in s}
    overlap = []
    for sig,k in plan["signatures"].items():
        record = s[sig]
        assert record["study"]==k["source"] and record["drug"].casefold()==k["drug"].casefold()
        a,b = [set(full)&set(record[arm]) for arm in ("up","down")]
        overlap.append({"signature_id":sig,"drug":k["drug"],"source":k["source"],"expected":k["expected"],
                        "full_cycle":len(full),"reduced_cycle":len(reduced),"all11_union_genes":len(union),
                        "full_cycle_in_any_of_11":len(removed),"direct_in_this_signature":len(a|b),
                        "direct_up":len(a),"direct_down":len(b),"up_genes":"|".join(sorted(a)),
                        "down_genes":"|".join(sorted(b))})
    assert [z["direct_in_this_signature"] for z in overlap]==[78,25,5]
    assert [(x["direct_up"],x["direct_down"]) for x in overlap]==[(1,77),(25,0),(4,1)]
    write(TABLE/"fixed_gene_overlap.csv",overlap)
    paths = [
        PROJECT/"AGENTS.md", REPAIR/"README.md", REPAIR/"current_repair_release.json",
        REPAIR/release["active_eligibility_errata"], REPAIR/release["overview"],
        REPAIR/"supervision/POLICY.md", REPAIR/"supervision/registry.json", HANDOFF,
        PROTOCOL, GS, SIG, MODEL_LIB, REFINE/"protocol.json", REFINE/"fit_models.R",
        REFINE/"metadata/units.csv", REFINE/"tables/unit_effects.csv",
        IND/"metadata/units.csv", IND/"support_lib.R", IND/"results_20261113/validation_table.csv",
        PRIOR/"scripts/match_references.py", PRIOR/"ox_matched_reference_freeze.json",
        PRIOR/"tables/independent_unit_qualification.csv", PRIOR/"tables/independent_cycle_effects.csv",
        ARCHIVE_UNITS, ARCHIVE_DONORS, ARCHIVE_DB, CRC_QUAL, CRC_SCORED,
        SNAPSHOT/"checks/final_qa.json", SNAPSHOT/"scripts/qualify_crc.py",
        SNAPSHOT/"scripts/evaluate_crc.R", SNAPSHOT/"tables/crc_unit_effects.csv",
        *(SNAPSHOT/"manuscript"/n for n in ("Results.md","Methods.md","Discussion.md","图注.md")),
        BASE/"inputs/colow_programs.json", *sources,
    ]
    save(CHECK/"freeze.json",{
        "frozen_beijing":now(),"before_new_fits_or_controls":True,"prior_analysis_known":True,
        "protocol_sha256":sha(PROTOCOL),"roster_sha256":sha(ROSTER),"files":attestation(paths),
        "no_access_to_new_control_effects":True,
        "model_gate":release["scientific_method_gate"],"source_unit_count":len(r)})
    event("freeze","complete","Frozen six existing studies, version comparison and expression/detection control rules",("statistical-analysis",))
    print("FROZEN",len(r),"units",now())


if __name__=="__main__":
    main()
