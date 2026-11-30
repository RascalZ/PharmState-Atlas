"""Extend an isolated, transactional backup of the last task's database; preserve every inherited table."""
from agreement import *
from contextlib import closing
import shutil
import sqlite3
import argparse
import uuid
FILES={"ma_membership":TAB/"unit_membership.csv","ma_label_cross":TAB/"label_cross.csv","ma_study_membership":TAB/"study_membership.csv",
   "ma_all_units":TAB/"all_unit_effects.csv","ma_M1":TAB/"unit_effects.csv","ma_M2":TAB/"ATAC_effects.csv","ma_ATAC_retention":TAB/"ATAC_retention.csv",
   "ma_figure":FIG/"donor_figure_source.csv","ma_ATAC_figure":FIG/"CRC_ATAC_source.csv","ma_studies":TAB/"study_summary.csv",
   "ma_common_donors":TAB/"common_unit_donors.csv","ma_leave_one":TAB/"leave_one_donor_out.csv","ma_score_distributions":TAB/"score_depth_distributions.csv",
   "ma_score_extremity":TAB/"score_extremity_common_units.csv","ma_rank_balance":TAB/"rank_depth_balance.csv",
   "ma_matched_units":TAB/"rank_depth_matched_effects.csv","ma_matched_donors":TAB/"rank_depth_matched_donors.csv",
   "ma_matched_studies":TAB/"rank_depth_matched_studies.csv","ma_matched_members":SUP/"matched_rank_depth_cells.csv.gz",
   "ma_prior_claims":TAB/"prior_evidence_keys.csv","ma_new_claims":TAB/"new_evidence_keys.csv","ma_source_files":IN/"source_hashes.csv",
   "ma_original_replay":CHK/"original_coefficient_replay.csv","ma_independent_replay":CHK/"independent_P001_JK152.csv",
   "ma_ATAC_studies":TAB/"ATAC_study_summary.csv","ma_ATAC_leave_one":TAB/"ATAC_leave_one_out.csv"}
def RO(p):return sqlite3.connect(p.resolve().as_uri()+"?mode=ro",uri=True)
def shape(db):
    names=[v[0] for v in db.execute("SELECT name FROM sqlite_master WHERE type='table' AND name NOT LIKE 'sqlite_%'")]
    return {v:db.execute('SELECT count(*) FROM "'+v.replace('"','""')+'"').fetchone()[0] for v in names}
def query(db,kind,value):
    f,bind={"point":("01_figure_point.sql","point_id"),"unit":("02_unit_limits.sql","unit_id"),"inherited":("inherited_celltype_point.sql","point_id")}[kind]
    sql=(ROOT/"queries"/f).read_text(encoding="utf-8-sig")
    return pd.read_sql_query(sql,db,params={bind:value})
def build():
    parent=receipt(SOURCE_DB); staging=DB.with_name(DB.stem+"."+uuid.uuid4().hex+".building")
    with closing(RO(SOURCE_DB)) as origin,closing(sqlite3.connect(staging)) as temp:
        before=shape(origin);origin.backup(temp)
        assert temp.execute("PRAGMA integrity_check").fetchone()==("ok",) and shape(temp)==before
        for name,path in FILES.items():
            assert name not in before
            frame=read(path)
            integers={"n","S","R","u_S","u_R","b_S","b_R","both_finite","S_intersection","S_union","R_intersection","R_union","uS_bR","uR_bS"}
            for col in frame:
                if (col in integers or col.startswith(("n_original_","n_complete_","n_support_","n_mixed_","raw_","depth_","fit_"))) and pd.api.types.is_numeric_dtype(frame[col]) and frame[col].dropna().mod(1).eq(0).all():
                    frame[col]=frame[col].astype("Int64")
            frame.to_sql(name,temp,index=False)
        for i,path in enumerate(sorted((IN/"membership").glob("*.csv.gz"))):
            read(path).to_sql("ma_cell_labels",temp,index=False,if_exists="append" if i else "fail",dtype={"comparison":"TEXT","arm":"TEXT"})
        members=read(SUP/"depth_supported_cells.csv.gz")
        members.to_sql("ma_depth_members",temp,index=False)
        original=selected(UNIT)
        for unit,z in original[original.reduced_effect.notna()].groupby("unit_id"):
            v=selected(CYCLE/z.support_source.iloc[0])
            for w in z.itertuples():
                h=v[v.method.eq(w.method)]
                h=h[h.scope.eq("original_164" if h.scope.eq("original_164").any() else "paired")]
                pd.DataFrame(dict(unit_id=unit,comparison=("original_ucell" if w.method=="ucell_signed" else "original_bcs"),
                    model="M1",cell_id=h.cell_id,arm=np.where(h.G.eq(1),"S","R"),used_in_fit=True)).to_sql("ma_depth_members",temp,index=False,if_exists="append")
        temp.executescript("""
        CREATE UNIQUE INDEX ma_cell_id ON ma_cell_labels(dataset_id,donor_id,unit_id,library,native_id);
        CREATE UNIQUE INDEX ma_cell_by_unit ON ma_cell_labels(unit_id,cell_id);
        CREATE UNIQUE INDEX ma_cross_ix ON ma_label_cross(unit_id,u_label,b_label);
        CREATE UNIQUE INDEX ma_point_ix ON ma_figure(point_id);
        CREATE UNIQUE INDEX ma_all_units_ix ON ma_all_units(unit_id,comparison);
        CREATE UNIQUE INDEX ma_membership_ix ON ma_membership(unit_id);
        CREATE UNIQUE INDEX ma_support_ix ON ma_depth_members(unit_id,model,comparison,arm,used_in_fit,cell_id);
        CREATE UNIQUE INDEX ma_m2_ix ON ma_M2(unit_id,comparison);
        """)
        temp.commit()
        after=shape(temp)
        assert all(after[k]==n for k,n in before.items()) and temp.execute("PRAGMA integrity_check").fetchone()==("ok",)
        # Every nonempty M1 or M2 support comes from an actual original barcode.
        assert temp.execute("SELECT count(*) FROM ma_depth_members d LEFT JOIN ma_cell_labels c ON c.unit_id=d.unit_id AND c.cell_id=d.cell_id WHERE c.cell_id IS NULL").fetchone()[0]==0
    os.replace(staging,DB)
    d=ROOT/"queries"
    shutil.copyfile(TYPES/"queries/figure_point.sql",d/"inherited_celltype_point.sql")
    with closing(RO(DB)) as db,closing(RO(SOURCE_DB)) as origin:
        for kind,v,out in [("point","GSE173278/GSE173278::JK152/both","01_JK152_both"),("point","GSE294559/GSE294559::P005/both","01_P005_both"),
             ("unit","GSE173278__GSM5264740","02_GSM5264740_restricted"),("unit","GSE173278__GSM5264674","02_GSM5264674_no_input"),
             ("inherited","P006_normal_ucell_signed","inherited_P006_normal")]:
            result=query(db,kind,v);assert len(result)>0
            if kind=="point":
                assert result.unit_fit_high.eq(result.actual_high_ids).all() and result.unit_fit_low.eq(result.actual_low_ids).all()
                assert np.isclose(result.unit_M1_164.mean(),result.donor_equal_unit_mean.iloc[0])
            if out=="02_GSM5264740_restricted":assert list(result.status)==["eligible_support","HOLD","HOLD"]
            if out.endswith("no_input"):assert result.raw_S.isna().all() and result.measured_label_rows.isna().all()
            if kind=="inherited":
                old=pd.read_sql_query((TYPES/"queries/figure_point.sql").read_text(encoding="utf-8-sig"),origin,params={"point_id":v})
                pd.testing.assert_frame_equal(result,old)
            write(d/(out+".csv"),result)
    assert parent==receipt(SOURCE_DB)
    save(CHK/"database_receipt.json",{"time":now(),"parent":parent,"inherited_tables":len(before),"inherited_rows_by_table":before,
        "new_rows_by_table":{k:after[k] for k in after.keys()-before.keys()},"integrity_check":"ok","previous_query":"PASS exact rows",
        "database":receipt(DB)})
    print("DATABASE_VERIFIED",len(before),"inherited,",len(after)-len(before),"new tables")
if __name__=="__main__":
    parser=argparse.ArgumentParser();parser.add_argument("action",choices=["build","point","unit","inherited"]);parser.add_argument("id",nargs="?")
    a=parser.parse_args()
    if a.action=="build":build()
    else:
        with closing(RO(DB)) as db:
            q=query(db,a.action,a.id or ("P006_normal_ucell_signed" if a.action=="inherited" else None))
            if not len(q):raise SystemExit("No matching key")
            print(q.to_string(index=False))
