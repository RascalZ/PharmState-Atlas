"""Materialize this version's source-keyed result database in its own directory."""
from context import *
from contextlib import closing
import sqlite3
from pandas.api import types

KEYS={"bank_summary":["version","bank"],"control_summary":["version","bank","set_id"],
      "real_by_donor":["version","donor_id"],"donor_summary":["version","bank","donor_id"],
      "donor_controls":["version","bank","set_id","unit_id"],"leave_one_donor":["version","bank","omitted_donor","denominator_rule"],
      "leave_one_by_control":["version","bank","omitted_donor","set_id"],"archive_original":["version","dataset_id"],
      "source_manifest":["source_id"]}
REFERENCES={"control_summary":[("bank_summary",["version","bank"])],
    "donor_summary":[("bank_summary",["version","bank"]),("real_by_donor",["version","donor_id"])],
    "donor_controls":[("donor_summary",["version","bank","donor_id"]),("control_summary",["version","bank","set_id"])],
    "leave_one_donor":[("bank_summary",["version","bank"])],"leave_one_by_control":[("control_summary",["version","bank","set_id"])]}
def main():
    folder=ROOT/"database";folder.mkdir(exist_ok=True)
    rank=read(CHECK/"independent_ranks.csv")
    assert len(rank)==56 and all(rank.max_abs_distribution_error<1e-11)
    items={"local_scope":ROOT/"局部放行与冻结规则.md","version_freeze":ROOT/"protocol.json","blind_protocol":V1/"protocol.json",
           "frozen_units":V1/"inputs/units.csv","method_support":V1/"tables/donor_controls.csv","p007_matching":V1/"tables/donor_summary.csv",
           "M1_functions":M1,"M1_prior_driver":OLD/"scripts/model.R","prior_rank":OLD/"tables/primary_study_ranking.csv",
           "prior_real":OLD/"tables/primary_real_replay.csv","fixed_readout":GENES,"raw_reconstruction":CHECK/"outcome_from_raw.csv",
           "independent_unit_audit":CHECK/"independent_unit_models.csv","independent_rank_audit":CHECK/"independent_ranks.csv"}
    items.update({"gene_lists_"+k:R2/"controls"/("crc_donor_detection_"+k)/"all_sets.json" for k in ("A","B")})
    sr=[dict(source_id=name,**record(path)) for name,path in items.items()];write(TAB/"source_manifest.csv",sr)
    db=folder/"r3_crc_donor_controls_outcomes_v2.sqlite"; tmp=db.with_suffix(".building")
    if tmp.exists():tmp.unlink()
    dictionary=[]
    with closing(sqlite3.connect(tmp)) as conn, conn:
        conn.execute("PRAGMA foreign_keys=ON")
        for name,keys in KEYS.items():
            frame=read(TAB/(name+".csv"))
            assert not frame.duplicated(keys).any() and not frame[keys].isna().any().any()
            defs=[]
            for col in frame:
                dtype=frame[col].dtype
                kind="INTEGER" if types.is_integer_dtype(dtype) or types.is_bool_dtype(dtype) else "REAL" if types.is_float_dtype(dtype) else "TEXT"
                if col.endswith(("reason","reasons")):
                    kind="TEXT"
                defs.append(f'"{col}" {kind}'+(" NOT NULL" if col in keys else ""))
                dictionary.append(dict(table_name=name,field=col,sqlite_type=kind,primary_key=col in keys,missing=int(frame[col].isna().sum())))
            defs.append("PRIMARY KEY ("+",".join(keys)+")")
            for parent,cols in REFERENCES.get(name,[]):
                collist=",".join(cols);defs.append(f"FOREIGN KEY ({collist}) REFERENCES {parent} ({collist})")
            conn.execute(f"CREATE TABLE {name} ("+",".join(defs)+")")
            frame.to_sql(name,conn,if_exists="append",index=False)
        conn.execute("""CREATE VIEW new_crc_rank AS SELECT version,dataset_id,signature_id,bank,
          n_donors,n_planned,n_match_pass,n_technical_full9,rank_m,rank_k,real_mean AS new_rank_real_mean,
          smoothed_upper,control_min,control_p025,control_median,control_p975,control_max,rank_status,
          frozen_design,outcome_version FROM bank_summary""")
        assert conn.execute("PRAGMA integrity_check").fetchone()==("ok",) and not conn.execute("PRAGMA foreign_key_check").fetchall()
    tmp.replace(db);write(folder/"field_dictionary.csv",dictionary)
    print("Versioned local results database:",db.name,flush=True)
if __name__=="__main__":main()
