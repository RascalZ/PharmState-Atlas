"""Append results to a task-local database and replay all reader queries."""
import argparse
from contextlib import closing
import sqlite3
import subprocess

from common import *
from summarize_pairs import UNITS,DONORS,SUMMARY,LOO,FLAGGED,RAW
from evaluate_controls import DONOR as BG_DONOR,DRAW as BG_DRAW,SUMMARY as BG_SUMMARY,LOO as BG_LOO

DB = TASK/"database/ODRP_r3_cycle_overlap.sqlite"
QUERIES = TASK/"queries"
CURRENT = "07_R3_erlotinib_cycle_trace"
TABLES = {
    "r3_cycle_paired_units":UNITS,"r3_cycle_paired_donors":DONORS,"r3_cycle_pairing_summary":SUMMARY,
    "r3_cycle_pairing_loo":LOO,"r3_cycle_near_zero_and_flips":FLAGGED,
    "r3_cycle_source_receipts":CHECK/"source_label_audit.csv",
    "r3_cycle_fixed_gene_overlap":TABLE/"fixed_gene_overlap.csv",
    "crc_cycle_background_donors":BG_DONOR,"crc_cycle_background_draws":BG_DRAW,
    "crc_cycle_background_summary":BG_SUMMARY,"crc_cycle_background_loo":BG_LOO,
    "crc_cycle_background_members":TABLE/"background_gene_members.csv",
    "crc_cycle_background_matching_quality":TABLE/"background_matching_quality.csv",
    "crc_cycle_background_matching_summary":TABLE/"background_quality_summary.csv",
    "crc_cycle_r4_gene_coverage":TABLE/"crc_fixed_r4_gene_coverage.csv",
}
QUERY_COUNTS = {
    "01_new_GBM":16,"02_GSE297148_two_versions":16,"03_known_state_support":72,
    "04_5FU_donor_depth_steps":88,"05_oxaliplatin_159_and_158":93,
    "06_R3_oxaliplatin_donor_to_unit":166,CURRENT:166,
}


def ro(path):
    c = sqlite3.connect(path.resolve().as_uri()+"?mode=ro&immutable=1",uri=True)
    c.execute("PRAGMA query_only=ON")
    return c


def same(a,b):
    a,b = [x.astype(object).where(x.notna(),pd.NA) for x in (a,b)]
    pd.testing.assert_frame_equal(a,b,check_dtype=False,atol=1e-14,rtol=1e-13)


def initialize():
    DB.parent.mkdir(exist_ok=True)
    temp = DB.with_suffix(".building.sqlite")
    temp.unlink(missing_ok=True)
    rows = {}
    with closing(ro(ARCHIVE_DB)) as old, closing(sqlite3.connect(temp)) as c:
        old.backup(c)
        for n,p in TABLES.items():
            x = read(p)
            assert not {"cell_id","barcode","donor_name"}.intersection(x.columns)
            x.to_sql(n,c,if_exists="fail",index=False)
            restored = pd.read_sql_query(f'SELECT * FROM "{n}" ORDER BY rowid',c)
            same(restored,x)
            rows[n] = len(x)
        indexes = {
            "r3_cycle_paired_units":KEY,"r3_cycle_paired_donors":DKEY,
            "r3_cycle_pairing_summary":SKEY,"r3_cycle_source_receipts":["unit_id"],
            "crc_cycle_background_donors":DKEY+["draw_id"],
            "crc_cycle_background_summary":SKEY,
        }
        for n,cols in indexes.items():
            c.execute(f'CREATE UNIQUE INDEX "{n}_key" ON "{n}" ({", ".join(cols)})')
        c.commit()
    temp.replace(DB)
    return rows


def trace_reader(result):
    picks = [(PDAC,"p003"),(CRC,"GSE294559_P001")]
    ids = read(RAW).set_index(["unit_id","signature_id","method"],verify_integrity=True)
    aud = []
    for study,uid in picks:
        x = result[result.dataset_id.eq(study)&result.unit_id.eq(uid)&result.method.eq("ucell_signed")].iloc[0]
        u = ids.loc[uid,x.signature_id,x.method]
        assert u.full_plan_id==x.full_plan_id and u.reduced_plan_id==x.reduced_plan_id
        case_file = TASK/x.case_source
        assert sha(case_file)==x.case_sha256
        model_support = TASK/x.support_source
        m = read(model_support)
        m = m[m.signature_id.eq(x.signature_id)&m.method.eq(x.method)&m.scope.eq("paired")]
        d = read(case_file)
        ids0 = d.iloc[m.row_index.to_numpy()-1]
        assert ids0.cell_id.tolist()==m.cell_id.tolist()
        S = ids0[x.signature_id+"__"+x.method+"__label"].eq("pred_S")
        assert np.array_equal(S.to_numpy(),m.G.eq(1).to_numpy())
        assert int(m.G.eq(1).sum())==x.unit_paired_S==u.paired_S
        assert int(m.G.eq(0).sum())==x.unit_paired_R==u.paired_R
        source_values = [u.paired_full,u.paired_reduced]
        rebuilt = [float(m[col]@m.beta_weight) for col in ("cycle312","cycle164")]
        np.testing.assert_allclose(rebuilt,source_values,atol=1e-12,rtol=0)
        np.testing.assert_allclose(rebuilt,[x.unit_312,x.unit_164],atol=1e-12,rtol=0)
        np.testing.assert_allclose(rebuilt,[x.donor_312,x.donor_164],atol=1e-12,rtol=0)
        item = {"dataset_id":study,"donor_id":x.donor_id,"unit_id":uid,"signature_id":x.signature_id,
                "method":x.method,"n_S":int(x.unit_paired_S),"n_R":int(x.unit_paired_R),
                "effect_312":float(x.unit_312),"effect_164":float(x.unit_164),
                "effect_164_minus_312":float(x.donor_164_minus_312),
                "full_plan_id":x.full_plan_id,"reduced_plan_id":x.reduced_plan_id,
                "case_sha256":x.case_sha256,"support":loc(model_support),"support_sha256":sha(model_support)}
        if study==CRC and pd.notna(x.unit_BG001):
            val = read(CHECK/"P001_BG001_independent.csv")
            w = val[val.method.eq(x.method)&val.signature_id.eq(x.signature_id)].iloc[0]
            assert w.n_S==x.BG001_S==x.unit_paired_S and w.n_R==x.BG001_R==x.unit_paired_R
            assert abs(w.OLS_effect-x.unit_BG001)<1e-12
            item |= {"BG001":float(x.unit_BG001),"BG001_refit":float(w.OLS_effect),
                     "raw_H5":x.crc_matrix_source,"raw_H5_sha256":x.crc_matrix_sha256}
        aud.append(item)
    return aud


def execute_queries():
    out = {}
    with closing(ro(ARCHIVE_DB)) as old, closing(ro(DB)) as c:
        assert c.execute("PRAGMA integrity_check").fetchone()==("ok",)
        try:
            c.execute("create table should_fail(example)")
        except sqlite3.OperationalError as e:
            assert "readonly" in str(e)
        else:
            raise AssertionError("Unexpected reader write access")
        view = "select * from study_overview_current order by dataset_id"
        same(pd.read_sql_query(view,c),pd.read_sql_query(view,old))
        for n,count in QUERY_COUNTS.items():
            q = QUERIES/(n+".sql")
            if n!=CURRENT:
                q.write_bytes((SNAPSHOT/"queries"/q.name).read_bytes())
            expr = q.read_text(encoding="utf-8-sig")
            x = pd.read_sql_query(expr,c)
            assert len(x)==count
            if n!=CURRENT:
                same(x,pd.read_sql_query(expr,old))
                same(x,read(SNAPSHOT/"queries"/(n+".csv")))
            else:
                assert x[x.dataset_id.eq("GSE185214")].pair_status.eq("HOLD").all()
                assert x[x.dataset_id.eq("GSE173278")&x.unit_input_n.lt(400)].pair_status.eq("HOLD").all()
                assert x[x.dataset_id.eq("GSE214295")].study_model.str.contains("胰胆管混合").all()
                save(CHECK/"reader_to_support.json",trace_reader(x))
            write(QUERIES/(n+".csv"),x)
            out[n] = len(x)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode",choices=("build","query"))
    args = ap.parse_args()
    frozen()
    baseline = sha(ARCHIVE_DB)
    if args.mode=="build":
        counts = initialize()
    else:
        counts = load(CHECK/"database_receipt.json")["added_table_rows"]
    result = execute_queries()
    assert sha(ARCHIVE_DB)==baseline
    save(CHECK/"database_receipt.json",{"status":"PASS","checked_beijing":now(),"query_rows":result,
        "added_table_rows":counts,"sqlite":sqlite3.sqlite_version,"database_sha256":sha(DB),
        "archive_sha256":baseline,"original_queries_match_previous_snapshot":True,
        "read_only":True,"integrity":"ok"})
    event("reader_queries","complete","Six unchanged queries plus an actual seventh query with two donor-to-support traces")
    print("QUERY_ROWS",result)


if __name__=="__main__":
    main()
