"""Reconcile delivered figures and donor answers against independently read tables."""
import importlib.metadata
import platform
import re
import subprocess
from datetime import datetime, timedelta, timezone
from collections import Counter, defaultdict

from PIL import Image

from prepare_inputs import OUT, PROJECT, POSITIONS, FOLLOW, read_csv, read_json, save_json, sha256


def main():
    protocol = read_json(OUT/"protocol.json")
    for file, digest in protocol["sources_sha256"].items():
        assert sha256(file)==digest, file
    assert sha256(OUT/"tables/01_sample_label_counts.csv")==protocol["sample_table_sha256"]
    assert sha256(OUT/"tables/01_explant_roster.csv")==protocol["explant_roster_sha256"]
    scan = read_json(OUT/"checks/raw_stream.json")
    assert scan["status"]=="SOURCE_MATCHED" and scan["rows_genes_cells_nnz"]==[29127,86532,252349468]
    assert scan["raw_source_identity"]["expected_sha256"]==protocol["raw_pinned_sha256"]
    for gsm,digest in scan["sample_checkpoint_hashes"].items():
        assert sha256(OUT/"cache"/gsm/"matrix_checkpoint.json")==digest
    replay = read_json(OUT/"checks/replay_M1.json")
    assert replay["status"]=="MATCH_ARCHIVED_M1" and replay["rows"]==4 and replay["maximum_error"]<1e-12

    eligibility = read_csv(OUT/"tables/02_sample_method_eligibility.csv")
    fits = read_csv(OUT/"tables/03_unit_effects.csv")
    prior = {(r["gsm"],r["method"],r["version"]):r for r in read_csv(FOLLOW/"tables/unit_cycle_estimates.csv")
             if r["cohort"]=="author_malignant_own_support"}
    assert len(eligibility)==len(fits)==108
    by_key = {}
    for row,fit in zip(eligibility,fits):
        assert all(fit[k]==v for k,v in row.items()), fit
        key = (fit["gsm"],fit["method"],fit["version"])
        assert key not in by_key
        by_key[key] = fit
        assert bool(fit["estimate"])==(fit["status"]=="eligible_support")
        if fit["material"]=="explant":
            assert abs(float(fit["estimate"])-float(prior[key]["estimate"]))<1e-15, key
            assert fit["support_high"]==prior[key]["support_high"] and fit["support_low"]==prior[key]["support_low"]
    pairs = read_csv(OUT/"tables/05_paired_regions.csv")
    assert [(r["donor"],int(r["region"])) for r in pairs]==list(POSITIONS)
    donors = read_csv(OUT/"tables/06_donor_summary.csv")
    assert len(donors)==4
    count = read_json(OUT/"checks/summaries.json")
    all_directions=Counter()
    paired_donors=set()
    for row in pairs:
        values=defaultdict(list)
        for material in ("tissue","explant"):
            gsms=[gsm for gsm in row[material+"_common_GSMs"].split("|") if gsm]
            for method in ("ucell_signed","bcs"):
                key=f"{material}_{method}_164"
                if not gsms:
                    assert not row[key]
                    continue
                parts=[by_key[gsm,method,"164"] for gsm in gsms]
                actual=float(row[key])
                assert abs(actual-sum(float(r["estimate"]) for r in parts)/len(parts))<1e-12
                assert int(row[key+"_high"])==sum(int(r["support_high"]) for r in parts)
                assert int(row[key+"_low"])==sum(int(r["support_low"]) for r in parts)
                assert (row[key+"_near_zero"]=="True")==bool(0<abs(actual)<.01)
                values[material].append(actual)
        if len(values["tissue"])==len(values["explant"])==2:
            paired_donors.add(row["donor"])
            if all(v<0 for group in values.values() for v in group):
                assert row["pair_164"]=="both_materials_both_methods_negative"
            elif all(v>0 for v in values["tissue"]) and all(v<0 for v in values["explant"]):
                assert row["pair_164"]=="tissue_positive_both_methods"
        else:
            assert row["pair_164"]=="HOLD"
        all_directions[row["pair_164"]]+=1
    assert len(paired_donors)==count["common_eligible_donors"]
    assert 8-all_directions["HOLD"]==count["common_eligible_positions"]
    assert all_directions["both_materials_both_methods_negative"]==count["both_negative_positions"]
    assert all_directions["tissue_positive_both_methods"]==count["reverse_positions"]
    figure = OUT/"figures/gbm_tissue_explant_cycle_pair"
    with Image.open(figure.with_suffix(".png")) as image:
        size=list(image.size)
        assert all(abs(dpi-300)<.05 for dpi in image.info["dpi"])
        image.verify()
    dump=subprocess.run(["pdftotext","-layout","-enc","UTF-8",str(figure.with_suffix(".pdf")),"-"],
                        capture_output=True,check=True).stdout.decode("utf-8")
    assert dump.count("\f")==1 and all(f"{d}  R{r}" in re.sub(r"[ \t]+","  ",dump) for d,r in POSITIONS)
    traced=read_json(OUT/"checks/figure_replay.json")
    for file, digest in traced["SHA256"].items():
        assert sha256(OUT/file)==digest
    environment = {
        "python":platform.python_version(),
        "packages":{key:importlib.metadata.version(key) for key in ("numpy","pandas","scipy","Matplotlib","Pillow","psutil")},
        "R":replay["R"],
        "R_package_replay":read_json(OUT/"cache/GSM5264682/ucell_environment.json"),
        "compute_policy":{"matrix_workers":1,"BLAS_threads":1,"R_BiocParallel":"SerialParam","child_priority":"BELOW_NORMAL"},
    }
    save_json(OUT/"checks/environment.json",environment)
    prose = [OUT/f for f in ("一页结论.md","论文补充结果与图注.md","来源与复跑.md")]
    for f in prose:
        for link in re.findall(r"\]\(([^)]+)\)",f.read_text(encoding="utf-8")):
            if not link.startswith(("https://","http://")):
                assert (OUT/link).is_file(), link
    table_paths=sorted((OUT/"tables").glob("*.csv"))
    delivered=[*prose,*table_paths,figure.with_suffix(".pdf"),figure.with_suffix(".png"),OUT/"protocol.json",OUT/"checks/environment.json"]
    skills=PROJECT/".agents/skills"
    receipt = {
        "status":"SOURCE_AND_NUMERICAL_QA_PASS",
        "recorded_at":datetime.now(timezone(timedelta(hours=8))).isoformat(timespec="seconds"),
        "scientific_gate":protocol["scientific_method_gate"],
        "scope":"Exploratory same-region expression comparison.",
        "case_counts":count,"tissue_status_counts":{k:int(v) for k,v in all_directions.items()},
        "figure_png_pixels":size,"example_traced":traced["one_position"],
        "delivered_sha256":{str(f.relative_to(OUT)):sha256(f) for f in delivered},
        "skills_applied":{s:sha256(skills/s/"SKILL.md") for s in
                           ("statistical-analysis","get-available-resources","scientific-visualization","scientific-writing")},
        "supervision":"Branch-local delivery record. Current independent chat outside the central supervision registry.",
    }
    save_json(OUT/"checks/delivery.json",receipt)
    print("DELIVERY_PASS",count,flush=True)


if __name__=="__main__":
    main()
