"""Final readback of versioned source rows, eligibility, SQLite, graphics and local links."""
import re
import sqlite3
import subprocess
import struct
from contextlib import closing
from urllib.parse import unquote
from common import *

def audit():
    ver=load(ROOT/"checks/verification.json")
    assert ver["independently_checked_designs"]==3582 and ver["n_native_list_pairs"]==19433146
    assert ver["new_outcome_access"] is False and ver["full_R_quartile_disagreements"]==0
    freeze=load(ROOT/"protocol.json")
    verify(freeze["sources"]+freeze["sealed_outputs"])
    old_freeze=load(SIX/"protocol.json")
    verify(old_freeze["frozen_external_inputs"]+old_freeze["data_and_protocol_inputs"])
    verify(load(ROOT/"checks/scoring.json")["receipts"])
    verify(ver["scripts"]+ver["references"])
    state=load(REPAIR/"current_repair_release.json")
    assert state["scientific_method_gate"]==GATE and state["allowed_use"]=="algorithm_and_data_chain_diagnostics_only"
    readout=set(load(EXP/"cross_cancer_state_refinement_20261110/metadata/fixed_program_gene_sets.json")["cycle_program"]["common_raw4_remove_all11"])
    all_real=load(EXP/"cross_cancer_independent_validation_20261110/assets/drug_signatures.json")
    iri,=[s for s in all_real if s["signature_id"]=="sig-20898"]
    true_genes=set(iri["up"]+iri["down"])
    assert len(readout)==164 and len(true_genes)==500
    eleven=load(EXP/"cross_cancer_state_pilot_20261109/assets/drug_signatures.json")
    assert len(eleven)==11 and all(readout.isdisjoint(s["up"]+s["down"]) for s in eleven)
    full_iri,=[s for s in eleven if s["signature_id"]=="sig-20898"]
    assert all(iri[side]==full_iri[side] for side in ("up","down"))
    excluded=readout|true_genes
    for bank in ("A","B"):
        for s in load(bank_dir(bank)/"all_sets.json"):
            assert not any(g in excluded or re.sub(r"\.\d+$","",g) in excluded or g.startswith("__") for g in s["up"]+s["down"])
    def select(db,q):
        return db.execute(q).fetchall()
    table_rows={}
    with closing(sqlite3.connect((ROOT/"database/r3_crc_donor_detection.sqlite").resolve().as_uri()+"?mode=ro",uri=True)) as db:
        assert select(db,"PRAGMA integrity_check")==[("ok",)] and not select(db,"PRAGMA foreign_key_check")
        tables=[r[0] for r in select(db,"SELECT name FROM sqlite_master WHERE type='table'")]
        for name in tables:
            csv=read(ROOT/"tables"/(name+".csv"))
            count=db.execute("SELECT count(*) FROM "+name).fetchone()[0]
            assert len(csv)==count,(name,count)
            table_rows[name]=count
        assert select(db,"SELECT bank,count(*),sum(depth_design_pass),count(distinct donor_id),sum(n_registered),sum(both_finite) FROM donor_controls GROUP BY bank ORDER BY bank")==[
            ("A",1791,1791,9,9716573,9360716),("B",1791,1791,9,9716573,9361169)]
        assert select(db,"SELECT bank,sum(n_technical_donors=9),sum(n_groupable_donors=9),sum(n_finite_donors=9) FROM control_summary GROUP BY bank ORDER BY bank")==[("A",199,199,199),("B",199,199,199)]
        assert select(db,"SELECT bank, min(n_technical), max(n_technical) FROM donor_summary GROUP BY bank ORDER BY bank")==[("A",199,199),("B",199,199)]
        assert select(db,"SELECT min(all_technical_lists_supporting_remaining8),max(full9_technical_lists_supporting_remaining8),count(*) FROM leave_one_donor")==[(199,199,18)]
        assert select(db,"SELECT bank,min(supported_high),min(supported_low),min(design_rank),max(design_columns) FROM donor_controls GROUP BY bank ORDER BY bank")==[("A",164,191,5,5),("B",169,184,5,5)]
        assert select(db,"SELECT dataset_id,k,m,n_registered FROM archive_original ORDER BY dataset_id")==[(STUDY,0,170,9),("Krieger2021_PDAC",0,191,12)]
        for table,col in (("bank_summary","rank_k"),("bank_summary","rank_m"),("bank_summary","new_rank_real_mean"),
                          ("bank_summary","control_median"),("donor_summary","rank_m"),("donor_controls","fit_high"),
                          ("donor_controls","control_cycle_effect"),("control_summary","control_effect_mean9"),
                          ("leave_one_donor","fixed_rank_k")):
            assert db.execute(f"SELECT COUNT({col}) FROM {table}").fetchone()==(0,)
        row=db.execute("SELECT GEX_gsm,n_registered,both_finite,joint_high,joint_low,supported_high,supported_low,mixed_high,mixed_low,source_file,source_csv_line FROM donor_controls WHERE set_id='A_C064' AND unit_id='GSE294559_P003'").fetchone()
        assert row[:9]==("GSM8911265",2115,2061,255,299,164,261,164,261)
        replay=read(ROOT/row[-2]).iloc[row[-1]-2]
        assert replay.set_id=="A_C064" and replay.supported_high==164 and replay.supported_low==261
        assert select(db,"SELECT DISTINCT rank_status FROM bank_summary")==[(STATUS,)]
        assert db.execute("SELECT min(length(seed_decimal)),max(length(seed_decimal)),min(typeof(seed_decimal)) FROM bank_summary").fetchone()==(19,20,"text")
        assert all(r[2]=="TEXT" for r in select(db,"PRAGMA table_info(donor_controls)") if r[1] in ("technical_reason","depth_design_reason"))
    # Numeric-only visualization and document checks use local Poppler and PNG headers.
    figs=load(ROOT/"checks/figure.json");verify(figs["outputs"]+[figs["source"]])
    points=read(ROOT/"figures/support_points.csv")
    assert len(points)==36 and not points.duplicated(["bank","donor_id","tail"]).any()
    d=read(ROOT/"tables/donor_summary.csv").set_index(["bank","donor_id"])
    for point in points.itertuples(index=False):
        s=d.loc[(point.bank,point.donor_id)]
        assert [point.min_n,point.median_n,point.max_n]==[s[f"supported_{point.tail}_{stat}"] for stat in ("min","median","max")]
    with (ROOT/"figures/CRC_DD_support.png").open("rb") as fh:
        ihdr=fh.read(24); assert ihdr[:8]==bytes.fromhex("89504e470d0a1a0a")
        assert list(struct.unpack(">II",ihdr[16:24]))==figs["pixels"]
    pdf_audit={}
    for name,expected in [("一页结论.pdf",["P005","P007","0/170","0/191"]),("figures/CRC_DD_support.pdf",["P001","P009","199/199","100"])]:
        file=ROOT/name
        info=subprocess.check_output(["C:/poppler/Library/bin/pdfinfo.exe",str(file)]).decode("utf-8",errors="replace")
        txt=subprocess.check_output(["C:/poppler/Library/bin/pdftotext.exe","-enc","UTF-8","-layout",str(file),"-"]).decode("utf-8")
        assert re.search(r"Pages:\s+1\b",info) and all(word in txt for word in expected)
        pdf_audit[name]={"pages":1,"key_text_present":expected}
    docs=[ROOT/"一页结论.md",ROOT/"图注与图1B用语.md",ROOT/"证据与复跑.md",ROOT/"database/字段与接入.md"]
    audit_path=ROOT/"checks/delivery.json"
    link_count=0
    for md in docs:
        for url in re.findall(r"\]\(([^)\n]+)\)",md.read_text(encoding="utf-8-sig")):
            if url.startswith(("http:","https:","#")): continue
            target=(md.parent/unquote(url.split("#")[0])).resolve()
            if target!=audit_path: assert target.is_file(),(md.name,url)
            link_count+=1
    source_rows=read(ROOT/"tables/source_manifest.csv")
    verify(source_rows[["path","bytes","sha256"]].to_dict("records"))
    save(audit_path,dict(time_beijing=now(),version=VERSION,release=GATE,scientific_ranks=STATUS,distinct_donors=9,
        distinct_native_nuclei=48827,scoring_checkpoints=18,table_rows=table_rows,sqlite_integrity="ok",
        foreign_key_violations=0,blinded_rank_fields_all_null=True,source_sha256_verified=len(source_rows),
        fixed_readout_gene_names=len(readout),readout_overlap_real_11_signatures=0,excluded_gene_hits_in_new_398_lists=0,
        historical_immutable_inputs_verified=len(old_freeze["frozen_external_inputs"])+len(old_freeze["data_and_protocol_inputs"]),
        pdf=pdf_audit,png_pixels=figs["pixels"],figure_points_verified=36,local_links_checked=link_count,
        trace_A_C064_P003=list(row),technical_checks=record(ROOT/"checks/verification.json"),
        database=record(ROOT/"database/r3_crc_donor_detection.sqlite"),
        deliverables=[record(x) for x in [*docs,ROOT/"run.ps1",*sorted((ROOT/"scripts").glob("*.py")),ROOT/"scripts/depth.R"]]))
    print("Verified 2 banks, 398 lists, 3582 donor-list rows, 9 unique donors, original ranks, SQL NULL, figures and links.",flush=True)

if __name__=="__main__":
    audit()
