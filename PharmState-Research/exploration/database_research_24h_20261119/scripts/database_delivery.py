from common import *
import argparse
import csv
from contextlib import closing
import sqlite3
import stat

# Curated derived tables. No cell/barcode or raw matrix tables are passed through.
FILE_TABLES=[
 "r1_study_qualification","study_overview","r3_unit_pairs","r3_donor_pairs","r3_study_summary",
 "new_gbm_support_steps","new_gbm_support_summary","five_fu_donor_pairs","five_fu_unit_technical",
 "hcmi_cycle_and_colow_versions","prior_six_drugs_cycle","prior_loo","preserved_validation_gates","prior_p100_method_difference",
 "prior_paclitaxel_source_membership","prior_paclitaxel_control_summary",
 "prior_0_of_24","prior_0_of_9","hcmi_state_library_receipts",
 "known_state_match_by_arm","known_state_composition_and_events",
 "known_state_within_state_support","known_state_donor_model_pairs","known_state_paired_descriptives","known_state_descriptive_summary",
 "independent_metadata_screen","independent_cycle_effects","independent_cycle_summary","independent_donor_pairs",
 "independent_unit_qualification","independent_input_coverage","independent_missing_GPX1_trace","independent_colow_effects",
 "matched_reference_real_donors","matched_real_replay_check","matched_donor_comparisons",
 "matched_reference_draw_comparisons","matched_reference_summary","match_balance_summary","match_balance_each_arm",
 "match_generation_attempts","decisions","evidence_catalog","source_inventory","field_dictionary",
]
OPTIONAL_MATCH={
 "matched_donor_comparisons","matched_reference_draw_comparisons","matched_reference_summary","matched_real_replay_check",
 "matched_reference_real_donors","match_balance_summary","match_balance_each_arm","match_generation_attempts"
}
QUERIES=["01_new_GBM","02_GSE297148_two_versions","03_known_state_support"]
NO_CELL_COLS={"barcode","cell_id","source_barcode","sequence","donor_name","personal_id","email"}
def evidence_index():
    all_rows=[]
    for file in ("r3_donor_pairs","independent_donor_pairs"):
        pp=read(TABLE/(file+".csv"))
        for row in pp.to_dict("records"):
            for meth in METHODS:
                e=row[meth+"_effect_own_units"]
                all_rows.append({
                    "dataset_id":row["dataset_id"],"donor_id":row["donor_id"],"method":meth,
                    "signature_id":row["signature_id"],"signature_source":row["signature_source"],"version":row["version"],
                    "endpoint":"cycle "+row["effect_definition"],"effect":e,"effect_unit":"mean log1p(CP10k)",
                    "n_S":row[meth+"_effect_support_S_own_units"],"n_R":row[meth+"_effect_support_R_own_units"],
                    "paired_units":row["paired_effect_unit_ids"],
                    "S_Jaccard":row["S_Jaccard_paired_effect_units"],"R_Jaccard":row["R_Jaccard_paired_effect_units"],
                    "status":"ESTIMABLE" if pd.notna(e) else "HOLD","reason":row[meth+"_hold_reasons"],
                    "table_file":"tables/"+file+".csv","source_locator":row["effect_source"],
                    "figure_file":"figures/FigS4_GSE214295_independent_cycle.png" if file.startswith("independent") else
                      ("figures/FigS2_5FU_study_difference_and_0073.png" if row["drug"]=="5-fu" else
                       ("figures/Fig1_R3_paired_donor_effects_and_membership.png" if row["dataset_id"] in (PDAC,"GSE173278",HCMI,GBM) else "")),
                })
    for name in ["known_state_within_state_support"]:
        pp=read(TABLE/(name+".csv"))
        for row in pp.to_dict("records"):
            effect=row["within_matched_depth_cycle_pp"]
            all_rows.append({
                "dataset_id":row["dataset_id"],"donor_id":row["donor_id"],"method":row["method"],
                "signature_id":row["signature_id"],"signature_source":row["signature_source"],"version":row["program_version"],
                "endpoint":"colow observed depth-cycle overlap: "+row["state"],"effect":effect,"effect_unit":"percentage points",
                "n_S":row["overlap_n_S"] if pd.notna(row["overlap_n_S"]) else row["n_S"],
                "n_R":row["overlap_n_R"] if pd.notna(row["overlap_n_R"]) else row["n_R"],
                "paired_units":row["unit_id"],"status":row["support_status"],"reason":row["reason"],
                "table_file":"tables/"+name+".csv",
                "source_locator":row["case_locator"],
                "figure_file":"figures/FigS3_HCMI_state_composition_and_GLS.png" if row["dataset_id"]==HCMI else "",
            })
    for row in read(TABLE/"hcmi_cycle_and_colow_versions.csv").to_dict("records"):
        all_rows.append({
            "dataset_id":row["dataset_id"],"donor_id":row["donor_id"],"method":row["method"],
            "signature_id":row["signature_id"],"signature_source":row["signature_source"],"version":row["r4_gene_version"],
            "endpoint":"colow frozen binary standardized difference","effect":row["r4_logit_S_R_pp"],
            "effect_unit":"percentage points","n_S":row["r4_S"],"n_R":row["r4_R"],"status":row["r4_fit_status"],
            "table_file":"tables/hcmi_cycle_and_colow_versions.csv","source_locator":row["r4_source"],
            "figure_file":"see existing R4 Fig.2 for raw complete case; supplementary binary provenance"
        })
    for row in read(TABLE/"prior_paclitaxel_source_membership.csv").to_dict("records"):
        all_rows.append({
            "dataset_id":row["dataset_id"],"donor_id":row["donor_id"],"method":row["method"],
            "signature_id":row["signature_id"],"signature_source":row["signature_source"],"version":row["version"],
            "endpoint":"Archived paclitaxel source swap membership","effect":np.nan,"effect_unit":"Jaccard via dedicated columns",
            "common_finite_n":row["n_common"],"S_Jaccard":row["S_jaccard"],"R_Jaccard":row["R_jaccard"],
            "status":"ESTIMABLE","table_file":"tables/prior_paclitaxel_source_membership.csv","source_locator":row["source_file"],
        })
    return pd.DataFrame(all_rows)

def open_ro(path):
    path=Path(path).resolve()
    db=sqlite3.connect(path.as_uri()+"?mode=ro&immutable=1",uri=True)
    db.execute("PRAGMA query_only=ON")
    return db
def build(path):
    path=path.resolve()
    path.parent.mkdir(exist_ok=True,parents=True)
    if path.exists():
        raise FileExistsError(f"Choose a new result database path for a rebuild: {path}")
    tmp=path.with_suffix(".sqlite.part")
    if tmp.exists():
        raise FileExistsError(f"Intermediate database exists, use another path: {tmp}")
    imported={}
    with closing(sqlite3.connect(tmp)) as db:
        db.execute("PRAGMA journal_mode=DELETE")
        for table in FILE_TABLES:
            file=TABLE/(table+".csv")
            if table in OPTIONAL_MATCH and not file.is_file():
                continue
            df=read(file,low_memory=False)
            assert not (NO_CELL_COLS & set(df.columns)),table
            df.to_sql(table,db,index=False,if_exists="fail")
            n=db.execute(f'SELECT COUNT(*) FROM "{table}"').fetchone()[0]
            assert n==len(df)
            imported[table]={"rows":n,"sha256":sha(file),"source":"tables/"+file.name}
        trace=evidence_index()
        write("donor_evidence_index.csv",trace)
        trace.to_sql("donor_evidence_index",db,index=False,if_exists="fail")
        imported["donor_evidence_index"]={"rows":len(trace),"sha256":sha(TABLE/"donor_evidence_index.csv"),
                                          "source":"tables/donor_evidence_index.csv"}
        db.execute("""CREATE INDEX donor_evidence_keys ON donor_evidence_index
             (dataset_id,donor_id,method,signature_id,signature_source,version)""")
        db.execute("""CREATE UNIQUE INDEX gbm_unique ON new_gbm_support_steps
             (dataset_id,donor_id,unit_id,method,signature_id,version)""")
        db.execute("""CREATE UNIQUE INDEX states_unique ON known_state_within_state_support
             (dataset_id,donor_id,unit_id,method,program_version,state)""")
        db.execute("CREATE TABLE database_scope (key TEXT PRIMARY KEY,value TEXT NOT NULL)")
        db.executemany("INSERT INTO database_scope VALUES(?,?)",[
            ("scope","Local exploratory results only"),
            ("public_access","Local only, no public deployment"),
            ("release",PLAN["release"]),("constructed_utc",now()),("read_only","URI mode=ro, immutable and read-only file bit"),
            ("author_signoff","pending researcher review"),
            ("statistical_unit","Donor within each study. Source/culture units averaged first when appropriate.")
        ])
        assert db.execute("PRAGMA integrity_check").fetchall()==[("ok",)]
        db.commit()
    tmp.replace(path)
    path.chmod(stat.S_IREAD)
    with closing(open_ro(path)) as db:
        integrity=db.execute("PRAGMA quick_check").fetchone()[0]
        assert integrity=="ok"
        try:
            db.execute("CREATE TABLE forbidden_write_probe(value INTEGER)")
        except sqlite3.OperationalError as exc:
            assert "readonly" in str(exc).replace(" ","").replace("-","").lower()
        else:
            raise AssertionError("Readonly connection accepted a write")
    return {"path":diskpath(path),"hash":sha(path),"size_bytes":path.stat().st_size,
            "sqlite_version":sqlite3.sqlite_version,"readonly_checked":True,"integrity":integrity,"tables":imported}

def check_query(key,rows,columns):
    t=pd.DataFrame(rows,columns=columns)
    if key==QUERIES[0]:
        p=read(TABLE/"new_gbm_support_steps.csv")
        p=p[p.signature_id.isin(["sig-21304","sig-20898"])]
        assert len(t)==len(p)==16
        kk=["unit_id","signature_id","method"]
        j=t.merge(p,on=kk,validate="one_to_one",suffixes=("","_source"))
        assert len(j)==16
        assert (j.first_failed_step==j.first_failed_step_source).all()
        for col in ["n_finite","n_original_S","n_original_R","n_support_S","n_support_R"]:
            assert j[col].fillna(-1).eq(j[col+"_source"].fillna(-1)).all(),col
        assert np.allclose(j.cycle_M1_S_minus_R,j.effect,equal_nan=True)
        assert not t[t.drug.eq("erlotinib")].cycle_M1_S_minus_R.notna().any()
        assert set(t.loc[t.drug.eq("irinotecan")&t.cycle_M1_S_minus_R.notna(),"donor_id"])=={GBM+"::"+k for k in ("8673","8977","9057")}
    elif key==QUERIES[1]:
        p=read(TABLE/"hcmi_cycle_and_colow_versions.csv")
        assert len(t)==len(p)==16
        j=t.merge(p,on=["donor_id","method","comparison_version"],suffixes=("","_source"),validate="one_to_one")
        assert len(j)==16 and np.allclose(j.r3_cycle_M1,j.r3_cycle_M1_source,atol=1e-7)
        assert np.allclose(j.r4_logit_S_R_pp,j.r4_logit_S_R_pp_source,atol=1e-5)
        v=t[t.method.eq("ucell_signed")&t.comparison_version.eq("reduced")]
        assert v.r3_positive_donors.eq(3).all() and v.r4_positive_donors.eq(4).all()
        assert v.loc[v.donor_id.str.contains("0073"),"r3_cycle_M1"].iloc[0]<0
    else:
        p=read(TABLE/"known_state_within_state_support.csv")
        assert len(t)==len(p)==72
        j=t.merge(p,on=["unit_id","method","state"],suffixes=("","_source"),validate="one_to_one")
        assert len(j)==72 and j.support_status.eq(j.support_status_source).all()
        assert j.n_S_original_support.fillna(-1).eq(j.n_S.fillna(-1)).all()
        assert j.n_R_original_support.fillna(-1).eq(j.n_R.fillna(-1)).all()
        assert len(t[t.support_status.eq("COMPARABLE")])==8
        assert set(t.loc[t.support_status.eq("COMPARABLE"),"state"])=={"GLS"}
    return t

def run_queries(dbpath,out,selected):
    out.mkdir(exist_ok=True,parents=True)
    log=[]
    with closing(open_ro(dbpath)) as db:
        for i in selected:
            key=QUERIES[i-1]
            sqlpath=TASK/"queries"/(key+".sql")
            cur=db.execute(sqlpath.read_text(encoding="utf-8-sig"))
            cols=[a[0] for a in cur.description]
            rows=cur.fetchall()
            check_query(key,rows,cols)
            result=out/(key+".csv")
            with result.open("w",encoding="utf-8",newline="") as handle:
                writer=csv.writer(handle,lineterminator="\n")
                writer.writerow(cols)
                writer.writerows(rows)
            log.append({"query":key, "rows":len(rows),"result":diskpath(result),
                        "sql_sha256":sha(sqlpath),"result_sha256":sha(result),"csv_verification":"PASS"})
    return log

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("mode",choices=["build","query"])
    p.add_argument("--db",default=str(TASK/"database"/"ODRP_exploratory_results.sqlite"))
    p.add_argument("--out",default=str(TASK/"queries"))
    p.add_argument("--query",type=int,choices=[1,2,3])
    args=p.parse_args()
    dest=Path(args.db)
    if args.mode=="build":
        receipt=build(dest)
        receipt["queries"]=run_queries(dest,Path(args.out),[1,2,3])
        jwrite(CHECK/"database_build_and_queries.json",receipt)
        print("BUILT",receipt["size_bytes"],"bytes",len(receipt["tables"]),"data tables", "and a scope table")
    else:
        print(json.dumps(run_queries(dest,Path(args.out),[args.query] if args.query else [1,2,3]),ensure_ascii=False,indent=2))
