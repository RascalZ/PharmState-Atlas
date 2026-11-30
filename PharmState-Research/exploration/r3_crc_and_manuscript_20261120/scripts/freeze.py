"""Fix candidate slots and numerical rules before screening any association."""
from context import *


def main():
    if (CHECK/"freeze.json").exists():
        frozen()
        print("FROZEN_INPUTS_VERIFIED")
        return
    release_path = REPAIR/"current_repair_release.json"
    release = load(release_path)
    assert release["scientific_method_gate"]=="HOLD_FOR_SCIENTIFIC_VALIDATION"
    assert not release["allow_full_scientific_analysis"] and not release["allow_production_website_import"]
    assert load(BASE/"checks/final_qa.json")["status"]=="PASS"
    source = HANDOFF/"GSE294559_公开目录核对.json"
    handoff = load(source)
    roster = []
    for i,(record,url) in enumerate(zip(handoff["tumour_organoid_GEX_records"],handoff["native_TO_file_urls"]),1):
        patient = f"P{i:03d}"
        assert record["gsm"]==f"GSM{8911262+i}" and record["author_title"].endswith(f"tumor_organoid_{patient},GEX")
        assert url==INDEX+f"GSE294559_TO{i:03d}.h5" and record["sample_level_file"]==["NONE"]
        roster.append({"dataset_id":CRC,"candidate":patient,"gsm_GEX":record["gsm"],
                       "author_title":record["author_title"],"candidate_url_only":url,
                       "candidate_filename":url.rsplit("/",1)[-1],"association_permission":"PENDING_IDENTITY"})
    assert len(roster)==9
    output = INPUT/"candidate_roster.csv"
    write(output,roster)
    docs = [PROJECT/"AGENTS.md",REPAIR/"README.md",release_path,REPAIR/release["active_eligibility_errata"],
        REPAIR/release["overview"],REPAIR/"supervision/POLICY.md",REPAIR/"supervision/registry.json",
        HANDOFF/"下一轮执行指令.md",source,CONFIG,BASE/"checks/final_qa.json",BASE/"结果与主文去向.md",
        BASE/"GSE214295_组织学勘误.md",REFINE/"protocol.json",REFINE/"support_lib.R",
        IND/"support_lib.R",IND/"assets/drug_signatures.json",IND/"assets/proposed_program_gene_sets.json",
        IND/"score_formulas.py",IND/"score_adapter.R",PRIOR/"independent_branch_freeze.json",
        PRIOR/"scripts/author_adapter_local.R",PRIOR/"scripts/evaluate_independent.R",
        PRIOR/"scripts/build_r3.py",REVISED/"Results_审查修订稿.md",REVISED/"Methods_初稿.md",
        REVISED/"Discussion_初稿.md",REVISED/"图表安排与图注.md",
        BASE/"database/ODRP_6h_addendum.sqlite"]
    hashes = attestation(docs)
    registry = load(REPAIR/"supervision/registry.json")
    registered = os.environ.get("CODEX_THREAD_ID") in {x["thread_id"] for x in registry["allowed_threads"]}
    save(CHECK/"freeze.json", {"frozen_beijing":now(),"before_new_associations":True,
        "candidate_count":len(roster), "roster_sha256":sha(output),"files":hashes,
        "protocol_sha256":sha(CONFIG),"thread_registered":registered,
        "method_gate":release["scientific_method_gate"],"author_signoff":"PENDING"})
    event("scope","start","Nine candidate slots and all scoring/support predicates frozen before estimates",
          ("database-lookup","statistical-analysis"))
    print("FROZEN_CRC_ROSTER",len(roster),now())


if __name__=="__main__":
    main()
