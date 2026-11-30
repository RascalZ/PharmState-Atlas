"""Check the released local artifacts, scoped evidence and all five read-only queries."""
import ast
import struct

from common import *
from database import DB, export_queries, DEMO, OLD_QUERIES


def check_figures():
    f = jread(CHECK/"figure_manifest.json")
    assert len(f["figures"])==6
    for row in f["figures"]:
        for c in row["sources"]:
            assert sha(PROJECT/c["path"])==c["sha256"]
        for c in row["outputs"]:
            path = TASK/c["path"]
            assert sha(path)==c["sha256"]
            with path.open("rb") as stream:
                h = stream.read(24)
            if path.suffix==".png":
                assert h.startswith(b"\x89PNG\r\n\x1a\n")
                width,height = struct.unpack(">II",h[16:24])
                assert abs(width-row["width_in"]*row["png_dpi"])<2
                assert abs(height-row["height_in"]*row["png_dpi"])<2
            else:
                assert path.suffix==".pdf" and h.startswith(b"%PDF")


def main():
    validate_freeze()
    for stage in ("r3","r4_baseline","hcmi","database"):
        assert jread(CHECK/(stage+"_qa.json"))["status"]=="PASS"
    for name in ("r3","r4_baseline","r4_gse214295","r4_gse296813"):
        verify_manifest(CHECK/(name+"_input_hashes.csv"))
    x = read(TABLE/"colow_donors.csv")
    for ds,n in (("GSE214295",3),("GSE296813",4)):
        subset = x[x.dataset_id.eq(ds)]
        assert len(subset)==n*4 and subset.donor_id.nunique()==n
        full = subset[subset.version.eq(FULL)]
        sens = subset[subset.version.eq(SENS)]
        assert full.status.eq("HOLD").all() and full.reason.str.contains("GPX1").all()
        assert full[["n_S","n_R","events_S","events_R","difference_pp"]].isna().all().all()
        assert sens.status.eq("ESTIMABLE_ACTUAL").all() and sens.difference_pp.gt(0).all()
        assert sens.parent_support_same.all() and sens.apoptosis_genes.eq(158).all()
    assert x[x.dataset_id.eq("GSE214295")].histology_resolution.str.contains("unresolved").all()
    assert x[x.dataset_id.eq("GSE296813")].cohort_histology.str.contains("DMSO").all()
    for name in ("r4_gse214295_adapter","r4_gse296813_adapter"):
        receipts = jread(CHECK/(name+".json"))
        roster = "gse214295" if "214295" in name else "gse296813"
        cases = read(INPUT/("colow_"+roster+".csv")).set_index("unit_id")
        for u in receipts["units"]:
            recorded = u.get("sha256_case_file") or u["case_sha256"]
            assert sha(TASK/cases.loc[u["unit_id"],"case_file"])==recorded
    check_figures()
    db_receipt = jread(CHECK/"database_qa.json")
    assert db_receipt["sha256"]==sha(DB)
    queries = export_queries(DB, CHECK/"readonly_replay")
    assert [queries[k] for k in (*OLD_QUERIES,*DEMO)]==[16,16,72,88,93]
    for name in queries:
        assert sha(CHECK/"readonly_replay"/(name+".csv"))==sha(TASK/"queries"/(name+".csv"))
    for p in (TASK/"scripts").glob("*.py"):
        ast.parse(p.read_text(encoding="utf-8-sig"),filename=str(p))
    for name in ("README.md","结果与主文去向.md","图源和图注.md","SCP1644_资格核查.md",
                 "GSE214295_组织学勘误.md","GSE296813_资格核查.md","database/README.md","run.ps1"):
        assert (TASK/name).is_file(), name
    for p in read(TABLE/"source_access.csv").local_evidence:
        assert (TASK/p).is_file(), p
    for p in read(TABLE/"decisions.csv").evidence:
        assert (TASK/p).is_file(), p
    files = sorted(list(TABLE.glob("*.csv"))+list((TASK/"figures").glob("*"))+
                   list((TASK/"scripts").glob("*.*"))+list((TASK/"queries").glob("*.*"))+
                   list(TASK.glob("*.md"))+[TASK/"run.ps1",DB,TASK/"database/README.md"])
    write(CHECK/"delivery_manifest.csv",[{"path":task_rel(p),"bytes":p.stat().st_size,"sha256":sha(p)} for p in files])
    jwrite(CHECK/"final_qa.json", {"status":"PASS","checked_beijing":now(),"scope":"technical reproducibility",
        "author_scientific_signoff":"PENDING","scientific_method_gate":"HOLD_FOR_SCIENTIFIC_VALIDATION",
        "read_only_queries":queries,"sources_reverified":True,"six_pdf_and_png_source_sets_reverified":True,
        "n_files_in_delivery_manifest":len(files),"gse214295_mixed_histology_flag":True,
        "outputs":"delivery_manifest.csv","numeric_and_file_integrity_only":True})
    log_event("delivery","complete","Source hashes, six PDF/PNG figures, and five query returns verified",
              ("scientific-writing","scientific-visualization"))
    print("DELIVERY_PASS",queries,len(files),flush=True)


if __name__=="__main__":
    main()
