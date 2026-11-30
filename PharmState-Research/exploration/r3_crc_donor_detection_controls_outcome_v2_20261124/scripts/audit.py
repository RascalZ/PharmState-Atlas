"""Independent local readback, figure/links check, source hashes and protected manuscript receipts."""
from context import *
from contextlib import closing
import sqlite3
import re
import subprocess
import struct
def audit():
    auth=load(ROOT/"protocol.json")
    assert auth["version"]==VERSION and auth["study"]==STUDY
    n_scientific,editorial=verify_scientific_inputs(auth)
    sources=read(TAB/"source_manifest.csv")
    verify(sources[["path","bytes","sha256"]].to_dict("records"))
    replay=read(CHECK/"replay_table_hashes.csv")
    assert len(replay)==11 and replay.file.is_unique
    for item in replay.itertuples(index=False):
        candidates=[p for p in (TAB/item.file,ROOT/"figures"/item.file) if p.is_file()]
        assert len(candidates)==1 and item.before_sha256.lower()==item.after_sha256.lower()==sha(candidates[0])
    numeric=load(CHECK/"numeric_verification.json")
    raw=read(CHECK/"outcome_from_raw.csv")
    assert numeric["eligible_models"]==3591 and numeric["max_FWL_minus_R"]<1e-11
    assert numeric["native_model_membership_disagreements"]==0 and numeric["differences_from_blind_support_or_real_archive"]==0
    assert len(raw)==9 and raw.finite_outcomes.sum()==48827 and raw.mapped_outcome_genes.eq(164).all()
    assert raw.max_abs_archived_vs_raw.max()==0
    r=read(CHECK/"independent_ranks.csv");assert len(r)==56 and r.max_abs_distribution_error.max()<1e-11
    dbpath=ROOT/"database/r3_crc_donor_controls_outcomes_v2.sqlite"
    counts={}
    with closing(sqlite3.connect(dbpath.resolve().as_uri()+"?mode=ro",uri=True)) as conn:
        assert conn.execute("PRAGMA integrity_check").fetchone()==("ok",)
        assert conn.execute("PRAGMA foreign_key_check").fetchall()==[]
        for (name,) in conn.execute("SELECT name FROM sqlite_master WHERE type='table'"):
            n=conn.execute(f"SELECT count(*) FROM {name}").fetchone()[0]
            assert n==len(read(TAB/(name+".csv"))),name
            counts[name]=n
        ranked=conn.execute("""WITH per_list AS (SELECT bank,set_id,AVG(control_cycle_effect) AS c,
              AVG(real_effect) AS r FROM donor_controls WHERE paired_unit=1 GROUP BY bank,set_id HAVING COUNT(DISTINCT donor_id)=9)
              SELECT bank,SUM(c>=r),COUNT(*),MIN(c),MAX(c) FROM per_list GROUP BY bank ORDER BY bank""").fetchall()
        published=conn.execute("SELECT bank,rank_k,rank_m,control_min,control_max FROM new_crc_rank ORDER BY bank").fetchall()
        assert len(ranked)==len(published)==2
        for sql,ref in zip(ranked,published):
            assert sql[:3]==ref[:3] and np.allclose(sql[3:],ref[3:],atol=1e-14,rtol=0)
        assert all(x[1:3]==(0,199) for x in published)
        assert conn.execute("SELECT bank,COUNT(*),SUM(paired_unit) FROM donor_controls GROUP BY bank ORDER BY bank").fetchall()==[("A",1791,1791),("B",1791,1791)]
        exceptions=conn.execute("SELECT bank,donor_id,rank_k,rank_m FROM donor_summary WHERE donor_id LIKE '%P005' OR donor_id LIKE '%P007' ORDER BY bank,donor_id").fetchall()
        assert [(x[0],x[1][-4:],x[2],x[3]) for x in exceptions]==[("A","P005",58,199),("A","P007",0,199),("B","P005",56,199),("B","P007",0,199)]
        assert conn.execute("SELECT count(*) FROM leave_one_donor WHERE rank_k=0 AND rank_m=199").fetchone()==(36,)
        assert conn.execute("SELECT SUM(real_high),SUM(real_low),SUM(real_effect>0),COUNT(*) FROM real_by_donor").fetchone()==(6543,6518,8,9)
    fs=load(CHECK/"figure.json");verify(fs["outputs"])
    sets=read(TAB/"control_summary.csv").set_index("set_id")
    a=read(ROOT/"figures/A_empirical_distribution.csv")
    assert len(a)==398 and a.set_id.is_unique
    for bank,group in a.groupby("bank"):
        assert group.control_mean.is_monotonic_increasing and np.allclose(group.cumulative,np.arange(1,200)/199)
    assert np.array_equal(sets.loc[a.set_id,"control_mean"],a.control_mean)
    d=read(TAB/"donor_summary.csv").set_index(["bank","donor_id"])
    sp=read(ROOT/"figures/B_donor_points.csv");assert len(sp)==18
    for t in sp.itertuples(index=False):
        row=d.loc[(t.bank,t.donor_id)]
        assert np.array_equal([t.real_effect,t.median,t.p025,t.p975,t.k,t.m],[row.real_effect,row.control_median,row.control_p025,row.control_p975,row.rank_k,row.rank_m])
    leave=read(TAB/"leave_one_donor.csv")
    fixed=leave[leave.denominator_rule.eq("fixed_full_nine")].set_index(["bank","omitted_donor"])
    other=leave[leave.denominator_rule.eq("all_covering_eight")].set_index(["bank","omitted_donor"])
    assert fixed.index.equals(other.index) and np.array_equal(fixed[["rank_k","rank_m","control_max"]],other[["rank_k","rank_m","control_max"]])
    c=read(ROOT/"figures/C_leave_one_points.csv");assert len(c)==18
    for t in c.itertuples(index=False):
        row=fixed.loc[(t.bank,t.omitted_donor)]
        assert (t.real_remaining,t.control_max,t.k,t.m)==(row.real_remaining,row.control_max,row.rank_k,row.rank_m)
    brief=(ROOT/"一页结论.md").read_text(encoding="utf-8")
    for donor in sorted(c.omitted_donor.unique()):
        x=fixed.loc[("A",donor)];y=fixed.loc[("B",donor)]
        line=f"| {donor[-4:]} | {x.real_remaining:+.5f} | {x.control_max:+.5f} | {int(x.rank_k)}/{int(x.rank_m)} | {y.control_max:+.5f} | {int(y.rank_k)}/{int(y.rank_m)} |"
        assert line in brief,line
    text=(ROOT/"论文补充结果与图注.md").read_text(encoding="utf-8")
    for z in read(TAB/"bank_summary.csv").itertuples(index=False):
        def signed(v):return f"{v:+.6f}".replace("-","−")
        line="| "+" | ".join([z.bank,f"{z.rank_m}/{z.n_planned}",f"{z.rank_k}/{z.rank_m}",*[signed(v) for v in (z.real_mean,z.control_min,z.control_p025,z.control_median,z.control_p975,z.control_max)]])+" |"
        assert line in text,line
    pdf=ROOT/"figures/R3_CRC_donor_matched_cycle.pdf"
    pi=subprocess.check_output(["C:/poppler/Library/bin/pdfinfo.exe",str(pdf)]).decode("utf-8",errors="replace")
    pt=subprocess.check_output(["C:/poppler/Library/bin/pdftotext.exe","-enc","UTF-8","-layout",str(pdf),"-"]).decode("utf-8")
    assert re.search(r"Pages:\s+1\b",pi) and all(k in pt for k in ("P005","P007","0/199","+0.0878"))
    printpdf=ROOT/"一页结论.pdf"
    brief_info=subprocess.check_output(["C:/poppler/Library/bin/pdfinfo.exe",str(printpdf)]).decode("utf-8",errors="replace")
    brief_text=subprocess.check_output(["C:/poppler/Library/bin/pdftotext.exe","-enc","UTF-8","-layout",str(printpdf),"-"]).decode("utf-8")
    assert re.search(r"Pages:\s+1\b",brief_info) and all(k in brief_text for k in ("58/199","56/199","P009","0/170","0/191"))
    with (ROOT/"figures/R3_CRC_donor_matched_cycle.png").open("rb") as f:
        hdr=f.read(24);assert list(struct.unpack(">II",hdr[16:24]))==fs["pixels"]
    docs=sorted(ROOT.glob("*.md"));links=0
    for doc in docs:
        for url in re.findall(r"\]\(([^)\n]+)\)",doc.read_text(encoding="utf-8")):
            if url.startswith(("http:","https:","#")):continue
            path=(doc.parent/url.split("#")[0]).resolve()
            if path!=CHECK/"delivery.json":assert path.is_file(),(doc.name,url)
            links+=1
    assert len(docs)>=4
    eligible=read(TAB/"bank_summary.csv")
    verify([numeric["script"],numeric["fixed_gene_names"]])
    save(CHECK/"delivery.json",dict(version=VERSION,time_beijing=now(),scope=auth["scope"],prior_global_gate=auth["global_scientific_gate"],
        n_frozen_scientific_and_protocol_files_verified=n_scientific,all_model_input_hashes_unchanged=True,
        read_only_manuscript_observations=editorial,changed_external_editorial_references=[t["path"] for t in editorial if not t["unchanged"]],
        n_native_nuclei=int(raw.finite_outcomes.sum()),unit_model_n=3591,independent_ranks_n=len(r),identical_numeric_csvs_across_replay=len(replay),
        max_abs_independent_rank_quantile_error=r.max_abs_distribution_error.max(),table_rows=counts,local_links=links,
        rank_k_m=eligible[["bank","rank_k","rank_m","real_mean"]].to_dict("records"),exception_ranks=exceptions,
        sqlite_integrity="ok",foreign_key_violations=0,figure_panels=["A","B","C"],pdf_pages=1,print_brief_pages=1,png_pixels=fs["pixels"],
        script_receipts=[record(p) for p in sorted((ROOT/"scripts").glob("*")) if p.is_file()]+[record(ROOT/"run.ps1")],
        documents=[record(doc) for doc in docs],source_tables=[record(p) for p in sorted(TAB.glob("*.csv"))],
        native_fit_files=[record(p) for p in sorted((ROOT/"fits").glob("*/*/*")) if p.is_file()],
        sqlite=record(dbpath),scope_receipt=record(ROOT/"protocol.json")))
    local_event("delivery_verified","Both banks, native fits, 56 rankings, tables, figure and links verified. Scientific input hashes verified. Concurrent changes in the read-only editorial references recorded.",["statistical-analysis","scientific-visualization"])
    print("PASS: 3591 native M1 fits, 56 rankings, tables, figure, SQLite and scientific sources. Live editorial reference hashes recorded separately.",flush=True)
if __name__=="__main__":audit()
