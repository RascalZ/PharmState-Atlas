"""Package the task's unit/denominator evidence in SQLite and execute the two read-only figure queries."""
from study import *
import sqlite3
from contextlib import closing

DB=ROOT/"database/figure_sources.sqlite"
QDIR=ROOT/"queries"
def collect():
    dec=load(CHK/"expansion_decision.json");phases=["primary","extension"] if dec["expand"] else ["primary"]
    reals=[];controls=[]
    for phase in phases:
        rr=read(TAB/(phase+"_real_replay.csv"))
        ro=roster(phase)
        r=rr.rename(columns={"true_effect":"effect","dataset_id":"study"})[["study","donor_id","unit_id","n_registered","raw_S","raw_R","fit_S","fit_R","effect","status","reason"]]
        reals.append(r)
        for s in ro.dataset_id.unique():
            sets=getsets(s,"controls");ordinal={v["id"]:i for i,v in enumerate(sets)}
            u=read(TAB/(s+"_unit_controls.csv.gz"))
            fields=["dataset_id","set_id","donor_id","unit_id","n_registered","match_pass","status","reason","n_original_S","n_original_R","n_support_S","n_support_R",
                    "fit_S","fit_R","effect","real_fit_S","real_fit_R","real_effect","paired_unit"]
            t=u[fields].copy()
            t.rename(columns=dict(dataset_id="study",status="model_status",reason="hold_reason",n_original_S="raw_S",n_original_R="raw_R",
                                   n_support_S="support_S",n_support_R="support_R"),inplace=True)
            axis={a.unit_id:a.raw_folder+"/cells.txt" for a in ro.itertuples() if a.dataset_id==s and a.input_present}
            t["native_ids_project_path"]=t.unit_id.map(axis)
            observed=t.match_pass&t.native_ids_project_path.notna()
            t["byte_offset"]=t.set_id.map(ordinal).mul(t.n_registered).where(observed).astype("Int64")
            t["support_span_cells"]=t.n_registered.where(observed).astype("Int64")
            t["support_task_path"]=("fits/controls/"+t.unit_id+"/support.bin").where(observed)
            t["real_support_task_path"]=("fits/real/"+t.unit_id+"/support.bin").where(t.native_ids_project_path.notna())
            controls.append(t)
    return pd.concat(reals,ignore_index=True),pd.concat(controls,ignore_index=True)
def build():
    DB.parent.mkdir(exist_ok=True)
    temp=DB.with_suffix(".writing")
    real,c=collect()
    with closing(sqlite3.connect(temp)) as conn,conn:
        real.to_sql("real_culture",conn,if_exists="replace",index=False)
        c.to_sql("culture_control",conn,if_exists="replace",index=False)
        conn.execute("CREATE UNIQUE INDEX real_unit ON real_culture(study,unit_id)")
        conn.execute("CREATE UNIQUE INDEX control_unit ON culture_control(study,set_id,unit_id)")
        conn.execute("CREATE INDEX donor_trace ON culture_control(study,donor_id,set_id)")
        assert conn.execute("PRAGMA integrity_check").fetchone()[0]=="ok"
    temp.replace(DB)
def queries():
    uri=DB.resolve().as_uri()+"?mode=ro"
    frames=[]
    with closing(sqlite3.connect(uri,uri=True)) as con:
        con.execute("PRAGMA query_only=ON")
        assert con.execute("PRAGMA integrity_check").fetchone()[0]=="ok"
        for script in sorted(QDIR.glob("*.sql")):
            d=pd.read_sql_query(script.read_text(encoding="utf-8"),con)
            frames.append(d);write(CHK/(script.stem+".csv"),d)
        assert len(frames)==2
    s=read(TAB/"primary_study_ranking.csv");s=s[s.scope=="registered_full"].set_index("dataset_id")
    for row in frames[0].itertuples():
        if row.study in PRIMARY:
            w=s.loc[row.study]
            np.testing.assert_allclose([row.registered,row.real_high,row.real_low,row.k,row.m,row.real_same_min,row.real_same_max,row.smoothed_upper],
                [w.n_registered,w.real_fit_S,w.real_fit_R,w.k,w.m,w.real_common_mean_min,w.real_common_mean_max,w.smoothed_upper],rtol=0,atol=1e-12)
    for v in frames[1].itertuples():
        if not v.match_pass or pd.isna(v.byte_offset):continue
        x=np.memmap(ROOT/v.support_task_path,dtype="uint8",mode="r",offset=int(v.byte_offset),shape=(int(v.support_span_cells),))
        assert (int((x==4).sum()),int((x==3).sum()))==(v.fit_S,v.fit_R)
        assert (PROJECT/current_source_path(v.native_ids_project_path)).exists()
    return frames
if __name__=="__main__":
    if "--readonly" not in sys.argv:build()
    x=queries()
    print(x[0].to_string(index=False))
    print(x[1][["study","set_id","unit_id","raw_S","raw_R","fit_S","fit_R","control_M1","real_M1"]].to_string(index=False))
