"""Freeze this task's predicates and hash its archived entry points before any new effects."""
from common import *


def main():
    if (CHECK / "freeze.json").exists():
        validate_freeze()
        print("FROZEN_INPUTS_VERIFIED")
        return
    release_path = REPAIR / "current_repair_release.json"
    release = jread(release_path)
    assert release["scientific_method_gate"] == "HOLD_FOR_SCIENTIFIC_VALIDATION"
    assert not release["allow_full_scientific_analysis"] and not release["allow_production_website_import"]
    assert jread(PRIOR / "checks/final_qa.json")["technical_status"] == "PASS"
    registry = jread(REPAIR / "supervision/registry.json")
    enrolled = os.environ.get("CODEX_THREAD_ID") in {x["thread_id"] for x in registry["allowed_threads"]}
    audit = SourceAudit()
    files = {
        "scope and current gate": [PROJECT / "AGENTS.md", REPAIR / "README.md", release_path,
            REPAIR / release["active_eligibility_errata"], REPAIR / release["overview"],
            HANDOFF / "6小时执行指令.md"],
        "1110-1 delivery": [PRIOR / f for f in ("结果与文章安排.md", "tables/decisions.csv",
            "checks/final_qa.json", "方案_冻结.json", "independent_branch_freeze.json",
            "ox_matched_reference_freeze.json", "scripts/build_r3.py")],
        "prior manuscript": [REVISED / f for f in ("Results_审查修订稿.md", "Methods_初稿.md",
            "Discussion_初稿.md", "图表安排与图注.md")],
        "fixed source signatures and cycle programs": [PILOT / "assets/drug_signatures.json",
            PILOT / "assets/proposed_program_gene_sets.json"],
        "original 5-FU input locations and numeric baselines": [
            PILOT / "metadata/unit_plan.csv", PILOT / "评分与标签来源清单.csv",
            PILOT / "tables/unit_effects_all_planned.csv",
            PRIOR / "tables/five_fu_donor_pairs.csv", PRIOR / "tables/five_fu_unit_technical.csv",
            PRIOR / "checks/r3_input_hashes.csv", REFINE / "protocol.json",
            REFINE / "support_lib.R", REFINE / "fit_models.R"],
        "frozen co-low source support and scoring": [COLOW / "protocol.json",
            COLOW / "inputs/frozen_units.csv", COLOW / "inputs/frozen_input_manifest.csv",
            COLOW / "assets/derived_diagnostic_gene_sets.json",
            IND / "support_lib.R", IND / "assets/proposed_program_gene_sets.json",
            PRIOR / "tables/independent_input_coverage.csv", PRIOR / "tables/independent_colow_effects.csv",
            PRIOR / "tables/independent_unit_qualification.csv",
            PRIOR / "checks/independent_read_and_score.json", HANDOFF / "GSE296813_特征轴预查.json"],
        "HCMI original Fig. 2 counts and state mapping": [
            PRIOR / "tables/known_state_composition_and_events.csv",
            PRIOR / "tables/known_state_match_by_arm.csv",
            PRIOR / "tables/known_state_donor_model_pairs.csv"],
        "supervision scope": [REPAIR / "supervision" / f for f in ("registry.json", "POLICY.md", "status.md")],
    }
    for role, paths in files.items():
        for p in paths:
            audit.pin(p, role)
    audit.save(CHECK / "core_input_hashes.csv")
    jwrite(CHECK / "freeze.json", {
        "frozen_beijing": now(), "before_new_estimates": True, "protocol_sha256": sha(PLAN_PATH),
        "n_hashed_entry_files": len(audit.records), "thread_enrolled": enrolled,
        "supervision": "Current execution chat is outside the registry. Record actual events locally."
                       if not enrolled else "Registered workspace execution chat.",
        "scientific_gate": release["scientific_method_gate"], "author_signoff": "PENDING",
        "python": sys.version.split()[0], "numpy": np.__version__, "pandas": pd.__version__,
    })
    log_event("task", "start", "Frozen predicates and archived input entry points", ("statistical-analysis",
              "database-lookup"))
    print("FROZEN_BEFORE_ESTIMATION", len(audit.records), "entry files", now())


if __name__ == "__main__":
    main()
