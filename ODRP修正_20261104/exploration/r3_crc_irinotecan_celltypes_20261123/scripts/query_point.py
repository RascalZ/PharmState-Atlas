"""Open the task's copy read-only and retrieve the numerator/denominator trail for one point."""
import argparse
from contextlib import closing
import sqlite3

from common import *

DB=TASK/"database/ODRP_r3_crc_irinotecan_celltypes.sqlite"
QUERY=TASK/"queries/figure_point.sql"

def point(id):
    with closing(sqlite3.connect(DB.resolve().as_uri()+"?mode=ro",uri=True)) as db:
        db.execute("PRAGMA query_only=ON")
        return pd.read_sql_query(QUERY.read_text("utf-8-sig"),db,params={"point_id":id})

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("point_id")
    d=point(p.parse_args().point_id)
    if d.empty:
        p.exit(1,"No figure point with that identifier.\n")
    print(d.to_csv(index=False,lineterminator="\n"),end="")
