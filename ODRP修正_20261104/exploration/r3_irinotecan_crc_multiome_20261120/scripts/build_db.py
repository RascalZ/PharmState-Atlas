"""Create a new local SQLite and replay the nine concrete reader queries."""
import argparse
from contextlib import closing
import sqlite3

from common import *
from summarize import A,B,SUMMARY,LOO,P005
from prepare_atac import ATAC

DB = TASK/"database/ODRP_r3_irinotecan_multiome.sqlite"
QUERIES = TASK/"queries"
OLD_QUERIES = {
    "01_new_GBM":16,"02_GSE297148_two_versions":16,"03_known_state_support":72,
    "04_5FU_donor_depth_steps":88,"05_oxaliplatin_159_and_158":93,
    "06_R3_oxaliplatin_donor_to_unit":166,"07_R3_erlotinib_cycle_trace":166,
}
NEW_QUERIES = {"08_R3_irinotecan_same_nucleus":4, "09_R3_irinotecan_paired_normal":8}
STEM = "r3_irinotecan_multiome_"
SOURCE = TABLE/"atac_source_receipts.csv"

ADDED = {
    "roster":(MANIFEST,("donor",)),
    "identity":(ASSIGNED,("unit_id",)),
    "A":(A,("donor","method")),
    "B":(B,("donor","method","version")),
    "ATAC_sources":(SOURCE,("donor",)),
    "donor_summary":(SUMMARY,("branch","version","method","donor_scope","metric")),
    "leave_one_out":(LOO,("branch","version","method","donor_scope","metric","omitted_donor")),
    "P005":(P005,("branch","method","version")),
    "group_retention":(TABLE/"A_group_QC_retention.csv",("donor","method","group")),
    "normal_groups":(TABLE/"normal_groups.csv",("donor","method")),
    "normal_qualification":(TABLE/"normal_input_qualification.csv",("donor",)),
    "normal_coverage":(TABLE/"normal_fixed_coverage.csv",("donor","item_id","version_or_arm")),
    "native_peak_axes":(TABLE/"native_peak_axes.csv",("donor",)),
    "ATAC_QC_distributions":(TABLE/"atac_qc_distributions.csv",("donor","metric")),
    "ATAC_count_unit_diagnostics":(TABLE/"atac_count_unit_diagnostics.csv",("donor",)),
    "ATAC_pairwise_assignment":(TABLE/"atac_pairwise_source_audit.csv",("donor_1","donor_2")),
    "ATAC_motif_distribution":(TABLE/"atac_motif_chromosome_distribution.csv",("donor","chromosome")),
}


def reader(path):
    c = sqlite3.connect(path.resolve().as_uri()+"?mode=ro&immutable=1",uri=True)
    c.execute("PRAGMA query_only=ON")
    return c


def same(a,b):
    a,b = [x.astype(object).where(x.notna(),pd.NA) for x in (a,b)]
    pd.testing.assert_frame_equal(a,b,check_dtype=False,atol=1e-14,rtol=1e-13)


def with_state(p):
    return load(p) if p.is_file() else {"status":"PENDING","reason":"receipt not available"}


def materialize_source_table():
    rows = []
    for u in ordered_roster().itertuples(index=False):
        f = ATAC/u.donor
        files = {"download":download_receipt(u.tumor_fragment_file),"fragment":f/"count_receipt.json",
                 "assignment":f/"assignment_receipt.json","motif":f/"motif_receipt.json"}
        dt,ct,ass,m = (with_state(p) for p in files.values())
        q = {"donor":u.donor,"units":"unique published fragments, once per positive consensus-peak overlap",
             "local_fragment_file":rel(PUBLIC/u.tumor_fragment_file),"fragment_sha256":dt.get("sha256"),
             "expected_fragment_bytes":u.tumor_fragment_bytes,"received_fragment_bytes":dt.get("bytes"),
             "n_with_fragment":ct.get("n_with_fragment"),"n_ATAC_QC":ct.get("n_ATAC_QC"),
             "n_finite_Z":m.get("n_finite_Z"),"n_accessible_peaks":m.get("n_accessible_peaks"),
             "n_motif_peaks":m.get("n_motif_peaks"),"decoded_crc32":ct.get("decoded_crc32"),
             "decoded_bytes":ct.get("decoded_bytes"),
             "background_source":rel(f/"chromVAR_background.rds") if m["status"]=="PASS" else None}
        for step,info in zip(files,(dt,ct,ass,m)):
            q[f"{step}_status"] = info["status"]
            q[f"{step}_reason"] = info.get("reason")
            q[f"{step}_receipt"] = rel(files[step])
        rows.append(q)
    write(SOURCE,rows)


def initialize():
    materialize_source_table()
    DB.parent.mkdir(parents=True,exist_ok=True)
    temp = DB.with_suffix(".building.sqlite")
    temp.unlink(missing_ok=True)
    sizes = {}
    with closing(reader(OLD_DB)) as prev, closing(sqlite3.connect(temp)) as c:
        prev.backup(c)
        for name,(p,key) in ADDED.items():
            x = read(p)
            assert not {"cell_id","barcode","donor_name"}.intersection(x.columns)
            assert not x.duplicated(list(key)).any()
            ident = STEM+name
            fields = ", ".join('"'+k+'"' for k in key)
            x.to_sql(ident,c,if_exists="fail",index=False)
            c.execute(f'CREATE UNIQUE INDEX "{ident}_key" ON "{ident}" ({fields})')
            same(x,pd.read_sql_query(f'SELECT * FROM "{ident}" ORDER BY rowid',c))
            sizes[ident] = len(x)
        c.commit()
        assert c.execute("PRAGMA integrity_check").fetchone()==("ok",)
    temp.replace(DB)
    return sizes


def readback_A(z):
    audit = []
    for r in z.itertuples(index=False):
        case = PROJECT/r.original_RNA_case
        q = read(TASK/r.cell_evidence)
        q = q[q.method.eq(r.method)]
        archived = read(case)
        assert len(q)==len(archived)==r.n_native_RNA and sha(case)==r.case_sha256
        assert q.cell_id.tolist()==archived.cell_id.tolist()
        assert q.original_group.tolist()==archived[r.signature_id+"__"+r.method+"__label"].tolist()
        keep = q[q.used_in_fit]
        trace = {"donor":r.donor,"method":r.method,"RNA_source":r.original_RNA_case,
                 "n_registered_RNA":r.n_native_RNA,"joint_status":r.joint_status,
                 "S":int(keep.original_group.eq("pred_S").sum()),"R":int(keep.original_group.eq("pred_R").sum()),
                 "unit_evidence_sha256":sha(TASK/r.cell_evidence)}
        if pd.notna(r.same_ATAC_Z_M2):
            assert trace["S"]==r.n_joint_S and trace["R"]==r.n_joint_R
            assert r.fragment_status==r.motif_status==r.assignment_status=="PASS"
            assert keep.ATAC_chromVAR_Z.notna().all() and keep.ATAC_qc.eq(True).all()
            trace |= {"RNA_joint_effect":r.same_RNA_M2,"ATAC_joint_effect":r.same_ATAC_Z_M2,
                      "fragment_sha256":r.fragment_sha256}
        else:
            assert pd.notna(r.reason) and not len(keep)
            trace["reason"] = r.reason
        audit.append(trace)
    return audit


def readback_B(z):
    r = z[z.donor.eq("P001")&z.method.eq("ucell_signed")&z.cycle_genes.eq(164)].iloc[0]
    if not r.pair_is_estimable:
        return {"donor":r.donor,"method":r.method,"status":"HOLD","reason":r.pair_HOLD_reason}
    x = read(CHECK/"P001_normal_M1_independent.csv")
    x = x[x.method.eq(r.method)&x.version.eq(REDUCED)]
    assert len(x)==1
    x = x.iloc[0]
    rna = read(TASK/r.normal_case_file)
    assert sha(TASK/r.normal_case_file)==r.normal_case_sha256
    count = read(TASK/r.normal_support_source)
    count = count[count.method.eq(r.method)&count.version.eq(REDUCED)]
    assert count.cell_id.tolist()==rna.iloc[count.row_index-1].cell_id.tolist()
    assert count.G.sum()==r.normal_support_S==x.n_S
    assert count.G.eq(0).sum()==r.normal_support_R==x.n_R
    np.testing.assert_allclose([r.delta_tumor,r.delta_normal,r.delta_tumor_minus_normal],
                               [x.tumor_T_original,x.normal_independent_lm,x.paired_delta_T_minus_N],
                               rtol=0,atol=1e-12)
    return {"donor":r.donor,"method":r.method,"genes":164,"normal_case_sha256":r.normal_case_sha256,
            "normal_GEX":r.normal_GEX,"tumor_GEX":r.tumor_GEX,
            "S":int(r.normal_support_S),"R":int(r.normal_support_R),
            "T":float(r.delta_tumor),"N":float(r.delta_normal),"T_minus_N":float(r.delta_tumor_minus_normal),
            "independent_N":float(x.normal_independent_lm),"independent_T_minus_N":float(x.paired_delta_T_minus_N)}


def execute():
    results = {}
    with closing(reader(OLD_DB)) as prev, closing(reader(DB)) as c:
        assert c.execute("PRAGMA integrity_check").fetchone()==("ok",)
        sql = "SELECT * FROM study_overview_current ORDER BY dataset_id"
        same(pd.read_sql_query(sql,c),pd.read_sql_query(sql,prev))
        for name,n in (OLD_QUERIES|NEW_QUERIES).items():
            path = QUERIES/(name+".sql")
            if name in OLD_QUERIES:
                path.write_bytes((PREVIOUS/"queries"/path.name).read_bytes())
            sql = path.read_text(encoding="utf-8-sig")
            rows = pd.read_sql_query(sql,c)
            assert len(rows)==n
            if name in OLD_QUERIES:
                same(rows,pd.read_sql_query(sql,prev))
                same(rows,read(PREVIOUS/"queries"/(name+".csv")))
            else:
                assert rows.donor.drop_duplicates().tolist()==["P001","P005"] and rows.signature_id.eq(SIGID).all()
            write(QUERIES/(name+".csv"),rows)
            results[name] = len(rows)
        az,bz = [read(QUERIES/(name+".csv")) for name in NEW_QUERIES]
    trace = {"A":readback_A(az),"B_independent_P001":readback_B(bz)}
    save(CHECK/"query_donor_traces.json",trace)
    return results


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage",choices=("build","query"))
    a = ap.parse_args()
    frozen()
    prev = sha(OLD_DB)
    counts = initialize() if a.stage=="build" else load(CHECK/"database_receipt.json")["added_tables"]
    query = execute()
    assert sha(OLD_DB)==prev
    save(CHECK/"database_receipt.json",{"status":"PASS","time_beijing":now(),"new_DB_sha256":sha(DB),
          "old_DB_verified_sha256":prev,"query_rows":query,"added_tables":counts,
          "all_old_SQL_and_rows_match":True,"new_sources_reconciled":True,"read_only_queries":True,
          "SQLite":sqlite3.sqlite_version,"integrity":"ok"})
    print("MULTIOME_QUERIES",query,flush=True)


if __name__=="__main__":
    main()
