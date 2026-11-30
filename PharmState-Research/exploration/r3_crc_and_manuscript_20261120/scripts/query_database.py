"""Attach the current results to a copy of the accepted read-only database."""
import argparse
from contextlib import closing
from importlib.util import spec_from_file_location,module_from_spec
import sqlite3
import subprocess

from context import *

ARCHIVE = BASE/"database/ODRP_6h_addendum.sqlite"
DB = TASK/"database/ODRP_crc_author_review.sqlite"
QUERIES = TASK/"queries"
NAMES = ("01_new_GBM","02_GSE297148_two_versions","03_known_state_support",
         "04_5FU_donor_depth_steps","05_oxaliplatin_159_and_158","06_R3_oxaliplatin_donor_to_unit")
MAP = {
   "r3_current_studies":"study_qualification", "r3_current_donors":"r3_donor_total",
   "r3_current_unit_evidence":"r3_unit_evidence", "r3_current_unit_membership":"r3_unit_membership",
   "r3_current_study_summary":"r3_study_summary", "crc_current_input_qualification":"crc_input_qualification",
   "r3_current_near_zero_or_flip":"r3_near_zero_and_version_flip",
   "crc_current_fixed_coverage":"crc_program_signature_coverage", "crc_current_group_counts":"crc_scoring_groups",
   "figure1_current_source":"figure1_source", "figure2_full_159_source":"figure2_actual_rates_source",
}


def archived_audit_module():
    script = BASE/"scripts/database.py"
    sys.path.insert(0,str(script.parent))
    try:
        spec = spec_from_file_location("prior_database_audit",script)
        archive = module_from_spec(spec)
        spec.loader.exec_module(archive)
    finally:
        sys.path.pop(0)
    return archive


def install(db,audit):
    sizes = {}
    db.parent.mkdir(exist_ok=True)
    stage = db.with_suffix(".building.sqlite")
    stage.unlink(missing_ok=True)
    with closing(audit.read_only(ARCHIVE)) as old, closing(sqlite3.connect(stage)) as conn:
        old.backup(conn)
        for name,source in MAP.items():
            t = read(TABLE/(source+".csv"))
            assert not {"barcode","cell_id","sequence","donor_name"}.intersection(t.columns)
            t.to_sql(name,conn,if_exists="fail",index=False)
            audit.assert_same(pd.read_sql_query(f'SELECT * FROM "{name}" ORDER BY rowid',conn),t)
            sizes[name] = len(t)
        conn.execute("CREATE VIEW study_overview_current AS SELECT * FROM r3_current_studies")
        conn.execute("CREATE UNIQUE INDEX current_studies_key ON r3_current_studies (dataset_id)")
        conn.execute("CREATE UNIQUE INDEX crc_current_qualification_key ON crc_current_input_qualification (unit_id)")
        conn.execute("""
          CREATE UNIQUE INDEX r3_current_unit_key ON r3_current_unit_evidence
              (dataset_id, unit_id, donor_id, signature_id, version, method)
        """)
        conn.execute("""
          CREATE UNIQUE INDEX r3_current_donor_key ON r3_current_donors
              (dataset_id, donor_id, signature_id, version, method)
        """)
        conn.commit()
    stage.replace(db)
    return sizes


def trace(result):
    estimable = result[result.unit_effect.notna()&result.S_union.gt(0)]
    new = estimable[estimable.dataset_id.eq(CRC)]
    focus = new if not new.empty else estimable[estimable.dataset_id.eq(PDAC)]
    x = focus[focus.method.eq(METHODS[0])].iloc[0]
    model_path = PROJECT/x.model_source
    m = read(model_path)
    matches = m[m.plan_id.eq(x.plan_id)]
    assert len(matches)==1
    model = matches.iloc[0]
    for k in ("n_original_finite","n_original_S","n_original_R","n_support_S","n_support_R"):
        assert int(model[k])==int(x[k])
    np.testing.assert_allclose(model.effect,x.unit_effect,rtol=0,atol=1e-13)
    if x.donor_units_estimable==1:
        np.testing.assert_allclose(x.donor_effect,model.effect,rtol=0,atol=1e-13)
    totals = {}
    for arm in ("S","R"):
        n,k = int(x[arm+"_intersection"]),int(x[arm+"_union"])
        np.testing.assert_allclose(n/k,x[arm+"_jaccard"],rtol=0,atol=1e-13)
        totals[arm] = {"intersection":n,"union":k,"jaccard":n/k}
    source = PROJECT/x.labels_source
    if x.dataset_id==CRC:
        sig = x.signature_id
        scores = [sig+"__"+m+"__score" for m in METHODS]
        labs = [sig+"__"+m+"__label" for m in METHODS]
        cells = read(source,usecols=["cell_id",*scores,*labs])
        assert cells.cell_id.is_unique and len(cells)==x.unit_input_cells_or_nuclei
        assert int((np.isfinite(cells[scores]).all(axis=1)).sum())==x.both_finite
        common = cells[np.isfinite(cells[scores]).all(axis=1)]
        for arm,k in totals.items():
            a,b = [set(common.loc[common[l].eq("pred_"+arm),"cell_id"]) for l in labs]
            assert len(a&b)==k["intersection"] and len(a|b)==k["union"]
        args = [str(R),"--vanilla","scripts/audit_one_fit.R",relative(source),sig,x.method,x.version,
                str(int(x.n_support_S)),str(int(x.n_support_R)),repr(float(x.unit_effect))]
        log = subprocess.run(args,cwd=TASK,capture_output=True,encoding="utf-8",check=True)
        assert "INDEPENDENT_OLS" in log.stdout
        (CHECK/"reader_fit_recheck.log").write_text(log.stdout,encoding="utf-8")
    else:
        membership = read(PROJECT/x.membership_source)
        m = membership[membership.unit_id.eq(x.unit_id)&membership.signature_id.eq(x.signature_id)]
        assert len(m)==1
        for group,v in totals.items():
            assert int(m[group+"_intersection"].iloc[0])==v["intersection"]
            assert int(m[group+"_union"].iloc[0])==v["union"]
    return {"dataset_id":x.dataset_id,"donor_id":x.donor_id,"unit_id":x.unit_id,
            "sig":x.signature_id,"method":x.method,"plan_id":x.plan_id,"model_source":x.model_source,
            "model_source_sha256":sha(model_path),"labels_source":x.labels_source,"labels_sha256":sha(source),
            "effect":float(x.unit_effect),"support_S":int(x.n_support_S),"support_R":int(x.n_support_R),
            "n_both_finite":int(x.both_finite),"membership":totals,
            "independent_refit_from_scored_nuclei":x.dataset_id==CRC}


def run_queries(audit):
    counts = {}
    with closing(audit.read_only(ARCHIVE)) as prior, closing(audit.read_only(DB)) as conn:
        assert conn.execute("PRAGMA integrity_check").fetchone()==("ok",)
        assert conn.execute("PRAGMA query_only").fetchone()==(1,)
        try:
            conn.execute("CREATE TABLE must_fail (x)")
        except sqlite3.OperationalError as exc:
            assert "readonly" in str(exc)
        else:
            raise AssertionError("Reader unexpectedly accepted a write")
        sql = "SELECT * FROM study_overview ORDER BY dataset_id"
        audit.assert_same(pd.read_sql_query(sql,conn),pd.read_sql_query(sql,prior))
        for name,count in zip(NAMES,(16,16,72,88,93,166)):
            dest = QUERIES/(name+".sql")
            if name!=NAMES[-1]:
                origin = BASE/"queries"/dest.name
                dest.write_bytes(origin.read_bytes())
                assert sha(origin)==sha(dest)
            sql = dest.read_text(encoding="utf-8-sig")
            result = pd.read_sql_query(sql,conn)
            assert len(result)==count
            if name!=NAMES[-1]:
                audit.assert_same(result,pd.read_sql_query(sql,prior))
                audit.assert_same(result,read(BASE/"queries"/(name+".csv")))
            else:
                assert result[result.dataset_id.eq(CRC)].crc_input_eligibility.notna().all()
                label = result[result.dataset_id.eq("GSE214295")].study_identity.drop_duplicates().tolist()
                expected = read(TABLE/"study_qualification.csv").set_index("dataset_id").loc["GSE214295"]
                assert label==[expected.model] and "2 位胰腺导管腺癌" in label[0] and "逐 PDO 组织学待核" in label[0]
                save(CHECK/"reader_query_to_denominators.json",trace(result))
            write(QUERIES/(name+".csv"),result)
            counts[name] = len(result)
    return counts


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("action",choices=("build","query"))
    arg = ap.parse_args()
    frozen()
    audit = archived_audit_module()
    orig = sha(ARCHIVE)
    imported = install(DB,audit) if arg.action=="build" else None
    counts = run_queries(audit)
    assert sha(ARCHIVE)==orig
    old = CHECK/"database_qa.json"
    if imported is None:
        imported = load(old)["table_rows"]
    save(old,{"status":"PASS","checked_at":now(),"archive_sha256":orig,"database_sha256":sha(DB),
              "history_study_table_unmodified":True,"current_study_view":"study_overview_current",
              "sqlite":sqlite3.sqlite_version,"integrity_check":"ok","read_only_mutation_rejected":True,
              "table_rows":imported,"query_rows":counts})
    event("reader_queries","complete","Five archived results replayed; current oxaliplatin query reconciled to an effect and membership denominator")
    print("QUERY_COUNTS",counts)


if __name__=="__main__":
    main()
