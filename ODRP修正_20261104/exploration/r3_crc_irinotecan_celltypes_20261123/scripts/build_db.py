"""Extend a private SQLite copy and exercise the actual figure-to-nucleus query."""
from contextlib import closing
import sqlite3

from common import *
from query_point import DB,QUERY,point

FIG=TASK/"figures"
SOURCES={
  "units":(IN/"units.csv",("unit_id",)),
  "native":(TAB/"native_axes.csv",("unit_id",)),
  "figure":(FIG/"R3_irinotecan_celltype_donors_source.csv",("point_id",)),
  "types":(TAB/"type_effects.csv",("unit_id","method","lineage")),
  "weights":(TAB/"type_weights.csv",("unit_id","method","lineage")),
  "denominators":(TAB/"denominators.csv",("unit_id","method")),
  "labels_by_group":(TAB/"label_counts_by_group.csv",("unit_id","method","group","lineage","transfer_status")),
  "support_gate":(TAB/"type_eligibility.csv",("unit_id","method","lineage")),
  "author_match":(TAB/"author_match_denominators.csv",("unit_id","method")),
  "sources":(TAB/"source_inventory.csv",("source_id",)),
  "reference_cv":(TAB/"normal_reference_cv.csv",("lineage",)),
  "reference_cv_by_donor":(TAB/"normal_reference_cv_by_donor.csv",("lineage","ref_donor")),
  "reference_files":(TAB/"reference_source_receipts.csv",("source_id",)),
  "donor_summary":(TAB/"donor_summary.csv",("tissue","endpoint","method","scope","metric")),
  "leave_one_donor":(TAB/"leave_one_donor_out.csv",("tissue","endpoint","method","scope","metric","omitted_donor")),
  "paired_typed_scope":(TAB/"paired_tumor_normal_type_scope.csv",("donor","method")),
  "original_B_replay":(TAB/"baseline_replay.csv",("unit_id","method","version")),
  "cycle312_sensitivity":(TAB/"cycle312_same_B_support_sensitivity.csv",("unit_id","method","scope","lineage")),
  "method_overlap":(TAB/"method_support_overlap.csv",("unit_id","scope")),
}
PREFIX="r3_crc_celltype_"

def catalog(src, table, records, g):
    a=attest(src)
    return {"table_name":table,"n_rows":len(g),"source_path":a["path"],
            "source_sha256":a["sha256"],"source_size":a["size"],"description":records}

def insert(db, table, keys, frame):
    assert not frame[list(keys)].duplicated().any() and not frame[list(keys)].isna().any().any()
    frame.to_sql(table,db,index=False,if_exists="fail")
    kl=", ".join('"'+k+'"' for k in keys)
    db.execute(f'CREATE UNIQUE INDEX "{table}_key" ON "{table}" ({kl})')
    assert db.execute(f'SELECT COUNT(1) FROM "{table}"').fetchone()[0]==len(frame)

def names(db):
    return db.execute("SELECT name, type, sql FROM sqlite_master WHERE name NOT LIKE 'sqlite_%' ORDER BY name").fetchall()

def main():
    source=OLD_DB.resolve()
    old_before=sha(source)
    tmp=DB.with_suffix(".tmp.sqlite")
    if tmp.exists():
        tmp.unlink()
    stock={}
    inventory=[]
    with closing(sqlite3.connect(source.as_uri()+"?mode=ro",uri=True)) as parent, closing(sqlite3.connect(tmp)) as db:
        parent.execute("PRAGMA query_only=ON")
        old_schema=names(parent)
        parent.backup(db)
        assert old_schema==names(db)
        for table,kind,_ in old_schema:
            if kind=="table":
                stock[table]=parent.execute(f'SELECT COUNT(1) FROM "{table}"').fetchone()[0]
        for name,(path,key) in SOURCES.items():
            p=read(path)
            put=PREFIX+name
            insert(db,put,key,p)
            inventory.append(catalog(path,put,"Unmodified portable table export",p))
        roster=read(IN/"units.csv")
        mfiles=[SUPPORT/"final_models"/(u.unit_id+".csv.gz") for u in roster.itertuples(index=False)]
        pieces=[read(f).assign(unit_id=u.unit_id,donor=u.donor,tissue=u.tissue,gsm=u.gsm,library=u.library,
                     final_support_file=relative(f))
                for f,u in zip(mfiles,roster.itertuples(index=False))]
        populated=[p for p in pieces if len(p)]
        nuclei=pd.concat(populated,ignore_index=True) if populated else pieces[0]
        stable=(PREFIX+"model_nuclei",("unit_id","method","cell_id"))
        insert(db,*stable,nuclei)
        by_nuclei=[catalog(f,stable[0],"Exact typed analysis nuclei, one file per culture",p)
                   for f,p in zip(mfiles,pieces)]
        inv=pd.DataFrame(inventory+by_nuclei)
        insert(db,PREFIX+"catalog",("table_name","source_path"),inv)
        for table,n in stock.items():
            assert db.execute(f'SELECT COUNT(1) FROM "{table}"').fetchone()[0]==n
        assert [r for r in names(db) if not r[0].startswith(PREFIX)]==old_schema
        assert db.execute("PRAGMA integrity_check").fetchall()==[("ok",)]
        db.commit()
    tmp.replace(DB)
    assert sha(source)==old_before
    figure=read(FIG/"R3_irinotecan_celltype_donors_source.csv")
    good=figure[figure.n_types.gt(0)].sort_values(["donor","tissue","method"])
    point_ids=good.point_id.tolist()+(["P005_tumor_ucell_signed"] if len(good) else
                                    ["P005_tumor_ucell_signed","P006_normal_ucell_signed"])
    receipts=[]
    for n in point_ids:
        q=point(n)
        f=figure[figure.point_id.eq(n)].iloc[0]
        assert len(q) in (1,4) and q.B_high.eq(f.original_B_S).all() and q.B_low.eq(f.original_B_R).all()
        assert q.type_model_high.eq(q.nucleus_rows_high).all() and q.type_model_low.eq(q.nucleus_rows_low).all()
        assert q.nucleus_rows_high.sum()==f.final_S and q.nucleus_rows_low.sum()==f.final_R
        assert q.within_type_delta.notna().sum()==f.n_types
        if f.n_types:
            assert abs(q.own_component.sum()-f.own_proportions_delta)<1e-12
            assert abs(q.common_component.sum()-f.common_proportions_delta)<1e-12
        dest=TASK/"queries"/(n+"_result.csv")
        write(dest,q)
        receipts.append(attest(dest))
    with closing(sqlite3.connect(DB.resolve().as_uri()+"?mode=ro",uri=True)) as final:
        assert final.execute("PRAGMA integrity_check").fetchone()[0]=="ok"
    save(CHECK/"database_verification.json",{"checked_at_beijing":now(),"integrity_check":"ok",
           "parent_used_read_only_and_hash_preserved":old_before,"parent_path":project_path(source),
           "parent_tables_unchanged":len(stock),"new_tables":len(SOURCES)+2,"exact_final_nuclei_rows_method_counted":len(nuclei),
           "actual_readonly_query":attest(QUERY),"query_results":receipts,"db":attest(DB)})
    print("DATABASE_CHECK",len(stock),len(SOURCES)+2,len(nuclei),len(receipts))

if __name__=="__main__":
    main()
