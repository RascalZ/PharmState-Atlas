"""Attest the blinded label and support census, then verify it before any model."""
import argparse
from common import *

SEAL=CHECK/"type_support_freeze.json"

def build():
    if SEAL.exists():
        return verify_seal()
    protocol=load(TASK/"reference_protocol.json")
    verify(protocol["frozen_inputs"])
    m=read(TAB/"denominators.csv")
    b=read(TAB/"type_eligibility.csv")
    l=read(TAB/"label_counts_by_group.csv")
    units=read(IN/"units.csv")
    label=read(SUPPORT/"nucleus_labels.csv.gz",usecols=["unit_id","cell_id","row_index","lineage"])
    expected=b[b.status_pre_outcome=="depth_eligible"].set_index(["unit_id","method","lineage"],verify_integrity=True)
    assert len(m)==36 and m.donor.nunique()==9 and len(label)==83152
    assert not label.cell_id.duplicated().any() and len(b)==90
    assert set(m.tissue)=={"normal","tumor"} and set(m.method)==set(METHODS)
    assert not (TASK/"tables/type_effects.csv").exists()
    assert int(m.n_scored_input.sum())==2*len(label)
    assert (m.original_B_S==m.B_unknown_S+m.B_S_labelled_but_type_HOLD+
                           m.B_S_eligible_type_outside_support+m.depth_eligible_S).all()
    assert (m.original_B_R==m.B_unknown_R+m.B_R_labelled_but_type_HOLD+
                           m.B_R_eligible_type_outside_support+m.depth_eligible_R).all()
    assert int(l.n_input.sum())==2*len(label) and int(l.n_B164.sum())==int((m.original_B_S+m.original_B_R).sum())
    assert int(m.author_matched_all.sum())==0 and not m.author_explicit_unclassified_observable.any()
    all_paths=[]
    seen=[]
    nfit=0
    for u in units.itertuples(index=False):
        p=SUPPORT/"provisional_models"/(u.unit_id+".csv.gz")
        old_path=SUPPORT/"original_B"/(u.unit_id+".csv.gz")
        z=read(p)
        old=read(old_path)
        old=old[old.version.eq(VERSIONS[0])].set_index(["method","cell_id"],verify_integrity=True)
        q=z.set_index(["method","cell_id"],verify_integrity=True)
        for col in ("G","row_index","D","RNA_UMI"):
            assert np.array_equal(q[col].to_numpy(dtype=float),old.loc[q.index,col].to_numpy(dtype=float))
        ty=label[label.unit_id.eq(u.unit_id)].set_index("cell_id",verify_integrity=True)
        assert z.lineage.tolist()==ty.loc[z.cell_id,"lineage"].tolist()
        assert z.row_index.tolist()==ty.loc[z.cell_id,"row_index"].tolist()
        for (method,lineage),f in z.groupby(["method","lineage"],sort=True):
            key=(u.unit_id,method,lineage)
            e=expected.loc[key]
            assert int(f.G.sum())==e.S_after_depth and int((f.G==0).sum())==e.R_after_depth
            assert f.D.between(e.depth_low-1e-13,e.depth_high+1e-13).all()
            assert len(f)>=200
            seen.append(key)
        nfit+=len(z)
        all_paths.extend((p,old_path))
    assert set(seen)==set(expected.index)
    assert nfit==int((m.depth_eligible_S+m.depth_eligible_R).sum())
    sources=[TASK/"protocol.json",TASK/"reference_protocol.json",CHECK/"author_gate.json",
        CHECK/"native_roster.json",CHECK/"normal_reference_cv_folds.json",CHECK/"normal_reference_final_model.json",
        SUPPORT/"nucleus_labels.csv.gz", IN/"units.csv",
        *[TAB/f for f in ("author_match_denominators.csv","baseline_replay.csv","denominators.csv",
                          "type_eligibility.csv","label_counts_by_group.csv","normal_reference_cv.csv",
                          "normal_reference_cv_by_donor.csv","normal_reference_final_features.csv")],
        *[TASK/"scripts"/f for f in ("classify.py","count_types.R","type_support.R")],*all_paths]
    seal={"status":"PASS","freeze_time_beijing":now(),"effect_columns_read":False,
          "positions":len(m),"pre_outcome_eligible_type_rows":len(expected),
          "pre_outcome_positions_with_type":int(m.n_depth_eligible_types.gt(0).sum()),
          "pre_outcome_positions_with_two_or_more_types":int(m.n_depth_eligible_types.ge(2).sum()),
          "pre_outcome_model_rows_method_counted":nfit,
          "accounting":"All support IDs, G, depth and keys verified against the archived B rows; independent census reconstructed all denominators.",
          "inputs":[attest(p) for p in sources]}
    save(SEAL,seal)
    record("type_support","frozen", {k:v for k,v in seal.items() if k!="inputs"}, ("statistical-analysis",))
    return seal

def verify_seal():
    s=load(SEAL)
    assert s["status"]=="PASS" and not s["effect_columns_read"]
    verify(s["inputs"])
    return s

if __name__=="__main__":
    a=argparse.ArgumentParser()
    a.add_argument("--verify",action="store_true")
    r=verify_seal() if a.parse_args().verify else build()
    print("TYPE_SUPPORT_ATTESTED",r["freeze_time_beijing"],r["positions"],
          r["pre_outcome_eligible_type_rows"],r["pre_outcome_positions_with_two_or_more_types"])
