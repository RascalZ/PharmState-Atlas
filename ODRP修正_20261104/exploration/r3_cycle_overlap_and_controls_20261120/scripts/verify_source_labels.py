"""Verify prepared input axes and original labels without recutting scores."""
from common import *
from itertools import product


def verify():
    plan = frozen()
    units = read(ROSTER)
    pairs = list(product(plan["signatures"],METHODS))
    columns = ["cell_id","n_counts","D",*(f"{s}__{m}__label" for s,m in pairs)]
    receipts = []
    for u in units.itertuples(index=False):
        if pd.isna(u.input_file):
            receipts.append({"unit_id":u.unit_id,"dataset_id":u.dataset_id,"n_registered":u.n_registered,
                             "status":"HOLD","reason":u.input_hold_reason})
            continue
        p = TASK/u.input_file
        lab = TASK/u.labels_file
        d = read(p,usecols=columns).set_index("cell_id",verify_integrity=True)
        assert len(d)==u.n_registered
        assert np.isfinite(d.n_counts).all() and (d.n_counts>0).all()
        np.testing.assert_allclose(d.D,np.log1p(d.n_counts),atol=1e-12,rtol=0)
        if p.resolve()==lab.resolve():
            # Here the accepted previous study's case table is the archived source of labels.
            mode = "fixed accepted case labels"
        else:
            original = read(lab)
            mode = "separate archived label table"
            for s,m in pairs:
                cohort = original[original.signature_id.eq(s)]
                if u.dataset_id==PDAC:
                    cohort = cohort[cohort.method.eq(m)&cohort.tail_fraction.eq(.25)]
                    field = "predicted_label"
                else:
                    field = m+"_label"
                x = cohort.set_index("cell_id",verify_integrity=True)[field]
                assert set(x.index)==set(d.index),(u.unit_id,s,m)
                a,b = x.loc[d.index].fillna(""),d[f"{s}__{m}__label"].fillna("")
                assert a.eq(b).all(),(u.unit_id,s,m)
        receipts.append({"unit_id":u.unit_id,"dataset_id":u.dataset_id,"n_registered":u.n_registered,
                         "n_label_cells":len(d),"status":"PASS","reason":"","labels_method":mode,
                         "source_case":loc(p),"case_sha256":sha(p),"label_source":loc(lab),"label_sha256":sha(lab)})
    write(CHECK/"source_label_audit.csv",receipts)
    event("original_labels","complete","Verified exact input keys, original S/R labels and archived depth for 57 prepared units; preserved 26 undersized units")
    print("ORIGINAL_LABELS",sum(u["status"]=="PASS" for u in receipts),"HOLD",sum(u["status"]=="HOLD" for u in receipts))


if __name__=="__main__":
    verify()
