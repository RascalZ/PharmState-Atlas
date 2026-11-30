"""Build a read-only queryable copy of the accepted 1110-1 database with the new tables."""
import argparse
from contextlib import closing
import sqlite3

from common import *

DB = TASK/"database/ODRP_6h_addendum.sqlite"
OLD = PRIOR/"database/ODRP_exploratory_results.sqlite"
Q = TASK/"queries"
OLD_QUERIES = ("01_new_GBM","02_GSE297148_two_versions","03_known_state_support")
DEMO = ("04_5FU_donor_depth_steps","05_oxaliplatin_159_and_158")
TABLE_MAP = {
    "five_fu_depth_units":"five_fu_units",
    "five_fu_depth_donors":"five_fu_donors",
    "five_fu_depth_studies":"five_fu_studies",
    "five_fu_depth_loo":"five_fu_leave_one_out",
    "five_fu_depth_agreement":"five_fu_method_agreement",
    "ox_colow_159_158_donors":"colow_donors",
    "ox_colow_159_158_paired":"colow_version_pairs",
    "ox_colow_159_158_studies":"colow_studies",
    "ox_colow_gse214295_support":"colow_gse214295_support",
    "ox_colow_gse296813_support":"colow_gse296813_support",
    "hcmi_fig2_counts":"hcmi_fig2_state_arm_counts",
    "hcmi_fig2_contributions":"hcmi_fig2_contributions",
    "hcmi_fig2_donors":"hcmi_fig2_donors",
    "hcmi_fig2_aggregate":"hcmi_fig2_summary",
    "addendum_source_access":"source_access",
    "addendum_decisions":"decisions",
}


def read_only(path):
    conn = sqlite3.connect(path.resolve().as_uri()+"?mode=ro&immutable=1",uri=True)
    conn.execute("PRAGMA query_only=ON")
    return conn


def assert_same(got,expected):
    assert len(got)==len(expected) and set(got.columns)<=set(expected.columns)
    for name in got.columns:
        a, b = got[name].reset_index(drop=True), expected[name].reset_index(drop=True)
        if pd.api.types.is_numeric_dtype(a) or pd.api.types.is_numeric_dtype(b):
            c = [pd.to_numeric(v.replace("",np.nan)).to_numpy(dtype=float) for v in (a,b)]
            np.testing.assert_allclose(c[0],c[1],rtol=1e-13,atol=1e-14,err_msg=name)
        else:
            pd.testing.assert_series_equal(a.fillna(""),b.fillna(""),check_dtype=False,
                                           check_names=False,obj=name)


def verify_q04(result):
    x = read(TABLE/"five_fu_donors.csv").sort_values(["dataset_id","donor_id","version","method"])
    sub = "__same_units_both_three_steps"
    full,overlap,fitted = [x[stage+sub] for stage in ("M0_full","M0_on_M1","M1")]
    mapped = x.assign(
        shared_unit_ids=x["M0_full"+sub+"__unit_ids"],n_shared_units=x["M0_full"+sub+"__n_units"],
        all_cells_M0_available=x["M0_full__available"],
        all_cells_available_direction=x.M0_full__available.map(direction),
        depth_overlap_M0_available=x["M0_on_M1__available"],
        depth_adjusted_available=x["M1__available"],depth_adjusted_available_direction=x.M1__available.map(direction),
        all_cells_M0_shared=full,depth_overlap_M0_shared=overlap,depth_adjusted_M1_shared=fitted,
        shared_direction_path=full.map(direction)+" > "+overlap.map(direction)+" > "+fitted.map(direction),
        trimming_delta=overlap-full,spline_delta_on_same_cells=fitted-overlap,
        adjusted_near_zero_abs_lt_001=fitted.map(lambda y: int(abs(y)<.01) if pd.notna(y) else np.nan),
        all_cells_n_S=x["M0_full"+sub+"__n_S"],all_cells_n_R=x["M0_full"+sub+"__n_R"],
        depth_overlap_n_S=x["M1"+sub+"__n_S"],depth_overlap_n_R=x["M1"+sub+"__n_R"],
        shared_status=np.where(fitted.notna(),"ESTIMABLE","HOLD_no_same_eligible_unit_across_methods"))
    assert len(result)==len(mapped)==88 and set(result.columns)<=set(mapped.columns)
    assert_same(result,mapped)


def verify_q05(result):
    x = read(TABLE/"colow_donors.csv")
    pairs = read(TABLE/"colow_version_pairs.csv",usecols=["dataset_id","donor_id","method",
                  "delta_pp","gain_S","loss_S","gain_R","loss_R"])
    matched = x.merge(pairs,on=["dataset_id","donor_id","method"],how="left",validate="many_to_one")
    matched = matched.rename(columns={"delta_pp":"shared_cells_158_minus_159_pp","reason":"hold_reason"})
    matched.insert(0,"row_scope","donor")
    matched = matched.sort_values(["dataset_id","donor_id","method","apoptosis_genes"],
                                  ascending=[True,True,True,False])
    donors = result[result.row_scope.eq("donor")]
    assert set(donors.columns)<=set(matched.columns) and len(donors)==len(matched)
    assert_same(donors,matched)
    blocked = result[result.row_scope.eq("study_qualification")]
    s = read(TABLE/"source_access.csv").set_index("dataset_id").loc["SCP1644"]
    assert len(blocked)==1 and blocked.dataset_id.iloc[0]=="SCP1644"
    assert blocked.status.iloc[0]=="HOLD" and blocked.hold_reason.iloc[0]==s.technical_reason
    assert blocked.outcome_table.iloc[0]==s.local_evidence
    assert blocked[["donor_id","n_S","n_R","events_S","events_R","difference_pp"]].isna().all().all()


def import_tables(conn):
    sizes = {}
    for name,stem in TABLE_MAP.items():
        path = TABLE/(stem+".csv")
        if not path.is_file() and name=="ox_colow_gse296813_support":
            continue
        d = read(path)
        assert not {"barcode","cell_id","donor_name","source_barcode","sequence"}.intersection(d.columns)
        d.to_sql(name,conn,index=False,if_exists="fail")
        sizes[name] = len(d)
        stored = pd.read_sql_query(f'SELECT * FROM "{name}" ORDER BY rowid',conn)
        assert_same(stored,d)
    conn.execute("CREATE UNIQUE INDEX five_fu_depth_key ON five_fu_depth_donors (dataset_id,donor_id,version,method)")
    conn.execute("CREATE UNIQUE INDEX ox_colow_edition_key ON ox_colow_159_158_donors (dataset_id,donor_id,method,version)")
    conn.execute("CREATE UNIQUE INDEX ox_colow_pair_key ON ox_colow_159_158_paired (dataset_id,donor_id,method)")
    inventories = []
    for f in sorted(CHECK.glob("*input_hashes.csv")):
        inventories.append(read(f).assign(inventory=task_rel(f)))
    inv = pd.concat(inventories,ignore_index=True)
    inv.to_sql("addendum_input_provenance",conn,index=False,if_exists="fail")
    sizes["addendum_input_provenance"] = len(inv)
    conn.commit()
    return sizes


def export_queries(db, directory):
    directory.mkdir(parents=True,exist_ok=True)
    counts = {}
    with closing(read_only(db)) as latter, closing(read_only(OLD)) as earlier:
        assert latter.execute("PRAGMA integrity_check").fetchone()==("ok",)
        assert earlier.execute("PRAGMA query_only").fetchone()==(1,)
        assert latter.execute("PRAGMA query_only").fetchone()==(1,)
        try:
            latter.execute("CREATE TABLE rejected_write(x)")
        except sqlite3.OperationalError as exc:
            assert "readonly" in str(exc)
        else:
            raise AssertionError("Query connection accepted a write")
        for n,wanted in zip(OLD_QUERIES,(16,16,72)):
            p = PRIOR/"queries"/(n+".sql")
            query = p.read_text(encoding="utf-8-sig")
            original = pd.read_sql_query(query,earlier)
            actual = pd.read_sql_query(query,latter)
            assert len(original)==len(actual)==wanted
            assert_same(original,read(PRIOR/"queries"/(n+".csv")))
            assert_same(actual,original)
            (directory/(n+".sql")).write_text(query,encoding="utf-8")
            write(directory/(n+".csv"),actual)
            counts[n] = len(actual)
        for n,verify in zip(DEMO,(verify_q04,verify_q05)):
            actual = pd.read_sql_query((Q/(n+".sql")).read_text(encoding="utf-8-sig"),latter)
            verify(actual)
            write(directory/(n+".csv"),actual)
            counts[n] = len(actual)
    return counts


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("action",choices=("build","query"))
    ap.add_argument("--db",type=Path,default=DB)
    ap.add_argument("--out",type=Path,default=Q)
    args = ap.parse_args()
    validate_freeze()
    db = args.db.resolve()
    if not db.is_relative_to(TASK) or not args.out.resolve().is_relative_to(TASK):
        raise ValueError("Place local query outputs inside this addendum")
    old_sha = sha(OLD)
    table_counts = None
    if args.action=="build":
        db.parent.mkdir(parents=True,exist_ok=True)
        # Rebuild using a fresh temporary file so the old accepted database is never writable.
        staging = db.with_suffix(".building.sqlite")
        if staging.is_file():
            staging.unlink()
        with closing(read_only(OLD)) as archived, closing(sqlite3.connect(staging)) as fresh:
            archived.backup(fresh)
            table_counts = import_tables(fresh)
        staging.replace(db)
    counts = export_queries(db,args.out)
    assert sha(OLD)==old_sha
    if args.action=="build":
        jwrite(CHECK/"database_qa.json",{"status":"PASS","checked_at":now(),
            "database":loc(db),"sha256":sha(db),"sqlite":sqlite3.sqlite_version,
            "old_archive_sha256_preserved":old_sha,"old_and_new_queries_verified_against_source":counts,
            "added_table_rows":table_counts,"read_only_connection_write_rejected":True,
            "integrity_check":"ok","public_release":"HOLD_AUTHOR"})
    print("DATABASE_QUERY_ROWS",counts,flush=True)


if __name__=="__main__":
    main()
