"""Verify actual deliverables and replay models and SQLite queries from saved inputs."""
import argparse
import hashlib
import re
import subprocess

from common import *
from prepare_atac import ATAC,CONS
from summarize import A,B,SUMMARY,LOO,P005,FINDINGS,SEED,NBOOT
from build_db import DB,QUERIES,OLD_QUERIES,NEW_QUERIES,same

FIG = TASK/"figures"
PAPER = TASK/"manuscript"


def model_evidence(a,b):
    checks = {}
    groups = read(TABLE/"A_group_QC_retention.csv")
    assert a.shape[0]==18 and b.shape[0]==36
    assert groups.groupby(["donor","method"]).initial_n.sum().sum()==2*48827
    assert a.signature_id.eq(SIGID).all() and b.signature_id.eq(SIGID).all()
    for d in a.donor.unique():
        e = read(SUPPORT/f"A_{d}.csv.gz")
        a0 = a[a.donor.eq(d)]
        b0 = b[b.donor.eq(d)]
        assert len(e)==2*a0.n_native_RNA.iloc[0]
        for r in a0.itertuples(index=False):
            q = e[e.method.eq(r.method)]
            assert q.cell_id.is_unique and q.original_score.notna().sum()==r.n_original_finite
            assert q.original_group.eq("pred_S").sum()==r.n_original_S
            assert q.original_group.eq("pred_R").sum()==r.n_original_R
            passed = q[q.used_in_fit]
            if r.joint_model_estimable:
                assert len(passed)==r.n_joint_S+r.n_joint_R
                assert passed.original_group.eq("pred_S").sum()==r.n_joint_S
                assert passed.original_group.eq("pred_R").sum()==r.n_joint_R
                assert passed.used_in_fit.all() and passed.in_joint_support.all()
                np.testing.assert_allclose(r.RNA_overall_difference,
                       r.RNA_support_selection_difference+r.RNA_second_depth_adjustment_difference,atol=1e-12)
            else:
                assert not len(passed) and isinstance(r.reason,str)
        for r in b0.itertuples(index=False):
            if r.pair_is_estimable:
                np.testing.assert_allclose(r.delta_tumor_minus_normal,r.delta_tumor-r.delta_normal,atol=1e-12)
            else:
                assert isinstance(r.pair_HOLD_reason,str) and pd.isna(r.delta_tumor_minus_normal)
    checks["A_cell_groups_read_back"] = len(a)
    checks["B_paired_rows_checked"] = len(b)
    return checks


def intervals(a,b,s):
    n = 0
    for r in s.itertuples(index=False):
        if r.branch=="A":
            table,flag = a,"joint_model_estimable"
        else:
            table,flag = b,"pair_is_estimable"
        x0 = table[table.version.eq(r.version)&table.method.eq(r.method)].sort_values("donor")
        x = x0[x0[flag if r.donor_scope=="own" else "both_methods_evaluable"]]
        v = x[r.metric].to_numpy()
        assert len(v)==r.n and np.isfinite(v).all()
        if r.n>=3:
            v1 = np.array([np.mean(np.delete(v,i)) for i in range(len(v))])
            np.testing.assert_allclose([v1.min(),v1.max()],[r.LOO_min,r.LOO_max],atol=1e-12,rtol=0)
        if r.n>=6:
            assert r.bootstrap_reps==NBOOT
            d = hashlib.sha256(("/".join([r.branch,r.version,r.donor_scope,*x.donor.tolist()])).encode("ascii")).digest()[:8]
            gen = np.random.Generator(np.random.PCG64(np.random.SeedSequence([SEED,int.from_bytes(d,"little")])))
            ids = gen.integers(0,r.n,size=(20000,r.n))
            lo,hi = np.percentile(v[ids].sum(axis=1)/float(r.n),[2.5,97.5],method="linear")
            np.testing.assert_allclose([lo,hi],[r.CI95_low,r.CI95_high],atol=1e-12,rtol=0)
            n += 1
        else:
            assert pd.isna(r.CI95_low) and pd.isna(r.CI95_high) and r.bootstrap_reps==0
    return n


def sources(a):
    utc = load(CHECK/"freeze.json")
    assert utc["before_new_A_or_B_effects"]
    assert sha(PROTOCOL)==utc["protocol_sha256"]
    p = load(CHECK/"peak_atlas.json")
    check_attestation(p["sources_and_outputs"])
    assert p["n_consensus_peaks"]==345480
    src = []
    if (CHECK/"motif_scan_provenance.json").exists():
        rec = load(CHECK/"motif_scan_provenance.json")
        check_attestation(rec["assets"])
        up = PUBLIC/"hg38.2bit"
        official = PUBLIC/"UCSC_hg38_md5sum.txt"
        want, = [a1 for a1,b1 in (line.split() for line in official.read_text().splitlines() if line.strip())
                 if b1.lstrip("*")=="hg38.2bit"]
        with up.open("rb") as f:
            md5 = hashlib.file_digest(f,"md5").hexdigest()
        assert md5==want
        src += [CHECK/"motif_scan_provenance.json",official]
        save(CHECK/"UCSC_assembly_digest.json",{"hg38_2bit_official_md5":want,"actual_md5":md5,"status":"PASS",
             "source":"https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/md5sum.txt"})
    free = ATAC/"P001"
    core = [CHECK/"counter_fixture.json",CHECK/"P001_independent_fragment_audit.json",
            CHECK/"P001_raw_peak_count_independent.json",CHECK/"P001_motif_Z_independent.csv",
            free/"motif_provenance.json"]
    pa = a[a.donor.eq("P001")]
    if pa.ATAC_status.eq("PASS").all():
        assert all(q.exists() for q in core)
        assert read(core[3]).absolute_error.max()<1e-8
        assert load(core[2])["peaks_checked"]==12
        check_attestation(load(core[4])["outputs"])
        if pa.joint_model_estimable.any():
            audit = read(CHECK/"P001_joint_M2_independent.csv")
            assert audit.max_design_entry_error.max()<1e-12
            src.append(CHECK/"P001_joint_M2_independent.csv")
        src += core
    normal = INPUT/"normal_scoring/GSE294559_P001_normal/scoring_receipt.json"
    if normal.exists() and load(normal)["status"]=="PASS":
        z = load(normal)
        fixture, = z["numerical_fixture"]
        assert fixture["signature_id"]==SIGID and fixture["fixture_nuclei"]==12
        assert max(fixture["ucell_arm_max_abs"].values())<1e-12 and fixture["bcs_max_abs"]<.0051
        assert z["R_readback"]["UCell"]=="2.8.0" and z["program_errors"][REDUCED]<1e-12
        src += [normal,CHECK/"P001_normal_M1_independent.csv"]
    clean = CHECK/"P001_clean_replay.json"
    if clean.exists():
        z = load(clean)
        assert z["status"]=="PASS" and z["same_numeric_normal_table"]
        assert len(z["P001_fragment_counter_output_exact"])==4
        for item in z["P001_fragment_counter_output_exact"]:
            assert sha(TASK/item["source"])==item["sha256"]
        src.append(clean)
    return attestation(src)


def links(p):
    body = p.read_text(encoding="utf-8-sig")
    urls = re.findall(r"\]\(([^)]+)\)",body)
    for lnk in urls:
        q = lnk.split("#",1)[0]
        if q and not q.startswith(("https://","http://")):
            target = (p.parent/q).resolve()
            assert target.exists() or target==CHECK/"final_qa.json",(p.name,lnk)
    return len(urls)


def validate():
    a,b,s = [read(p) for p in (A,B,SUMMARY)]
    result = model_evidence(a,b)
    result["donor_bootstrap_intervals_recalculated"] = intervals(a,b,s)
    result["independent_source_receipts"] = sources(a)
    r = load(CHECK/"database_receipt.json")
    assert r["query_rows"]==OLD_QUERIES|NEW_QUERIES
    assert sha(OLD_DB)==r["old_DB_verified_sha256"] and sha(DB)==r["new_DB_sha256"]
    for n,t in (("R3_A_same_nucleus_irinotecan",a),("R3_B_tumour_normal_irinotecan",b)):
        source = read(FIG/(n+"_source.csv"))
        same(source,t[source.columns])
        with (FIG/(n+".pdf")).open("rb") as f:
            assert f.read(5)==b"%PDF-"
        assert (FIG/(n+".png")).stat().st_size>20000
    assert set(read(P005).donor)=={"P005"} and len(read(P005))==6
    docs = [TASK/"一页结论.md",TASK/"README.md",QUERIES/"README.md",
           *(PAPER/x for x in ("Results.md","Methods.md","Discussion.md","图注.md"))]
    result["manuscript_and_guide_links_checked"] = sum(map(links,docs))
    bt = (PAPER/"Results.md").read_text(encoding="utf-8")
    assert "0/24" in bt and len(re.findall(r"0/9",bt))>=2 and "完整 159" in bt
    assert "HOLD_FOR_SCIENTIFIC_VALIDATION"==load(REPAIR/"current_repair_release.json")["scientific_method_gate"]
    result |= {"status":"PASS","time_beijing":now(),"original_inference":"0/24 and 0/9 maintained",
               "scope":"verified experimental computations and sources, current release scientific gate remains in force",
               "outcome_status":load(FINDINGS)["A_conclusion"],"queries":r["query_rows"],
               "delivered":attestation([A,B,SUMMARY,LOO,P005,DB,*docs,*sorted(FIG.glob("*.pdf")),
                                        *sorted(FIG.glob("*_source.csv"))])}
    save(CHECK/"final_qa.json",result)
    print("MULTIOME_QA",result["outcome_status"],result["A_cell_groups_read_back"],
          result["B_paired_rows_checked"],result["donor_bootstrap_intervals_recalculated"])


def replay():
    reg = [TABLE/"A_same_nucleus_M2.csv",TABLE/"B_normal_rna_M1.csv",A,B,SUMMARY,LOO,P005,
           *(QUERIES/(name+".csv") for name in OLD_QUERIES|NEW_QUERIES)]
    reg += [p for p in (CHECK/"P001_joint_M2_independent.csv",CHECK/"P001_normal_M1_independent.csv") if p.exists()]
    before = {p:sha(p) for p in reg}
    commands = [[str(R),"--vanilla","scripts/normal_m1.R"],[str(R),"--vanilla","scripts/joint_A.R"],
                [sys.executable,"-B","-X","utf8","scripts/summarize.py"],
                [sys.executable,"-B","-X","utf8","scripts/build_db.py","query"]]
    with (LOG/"independent_replay.log").open("wb") as log:
        for command in commands:
            subprocess.run(command,cwd=TASK,stdout=log,stderr=subprocess.STDOUT,check=True)
    assert all(sha(p)==h for p,h in before.items())
    save(CHECK/"reproduction.json",{"status":"PASS","time_beijing":now(),"commands":commands,
         "exact_CSV_SHA256_matches":len(before),"outputs":attestation(reg),
         "scope":"both R model entry points on saved raw-derived nuclei features and strict grouping; equal donor summaries and all 9 SQLite queries",
         "public_fetch_resume":"see checks/downloads, motif and fragment provenance; whole raw assets kept"})
    print("MULTIOME_REPLAY",len(before),"matched exact file hashes",flush=True)


def main():
    select = argparse.ArgumentParser()
    select.add_argument("stage",choices=("verify","replay"))
    mode = select.parse_args().stage
    frozen()
    if mode=="replay":
        replay()
    validate()


if __name__=="__main__":
    main()
