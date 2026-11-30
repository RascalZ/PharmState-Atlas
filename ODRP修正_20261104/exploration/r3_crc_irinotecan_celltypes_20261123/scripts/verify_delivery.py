"""Verify science accounting, independent replication, plotted values and actual SQL output."""
from contextlib import closing
import platform
import re
import sqlite3
import sys

import scipy
from common import *
from query_point import DB,point
from seal_types import verify_seal

FIG=TASK/"figures"
SAME=["original_B_164_M1","same_nuclei_M1","own_proportions_delta","common_proportions_delta"]
MARK=["marker_original","marker_same_M1","marker_own_weights","marker_common_weights"]
COMPARE_KEY=["unit_id","method"]

def close(a,b,atol=1e-12):
    np.testing.assert_allclose(a,b,rtol=0,atol=atol,equal_nan=True)

def validate_tables():
    original=read(TAB/"baseline_replay.csv")
    g=read(TAB/"donor_positions.csv")
    t=read(TAB/"type_effects.csv")
    w=read(TAB/"type_weights.csv")
    l=read(TAB/"label_counts_by_group.csv")
    keep=read(TAB/"denominators.csv")
    paired=read(TAB/"paired_tumor_normal_type_scope.csv")
    identity=read(IN/"units.csv")
    assert len(g)==len(keep)==36 and len(t)==90 and len(identity)==18
    assert g.groupby(["tissue","method"]).size().eq(9).all()
    assert len(original)==72 and len(paired)==18 and original.exact_archived_ids.all()
    assert set(g[g.n_types.gt(0)].donor)=={"P006"} and not g.n_types.ge(2).any()
    assert g.loc[g.n_types.gt(0),"composition_hold_reason"].eq("only_one_eligible_type").all()
    assert int((g[g.tissue.eq("tumor")].status_position=="HOLD").sum())==18
    assert g.composition_contribution_own_minus_common.isna().all()
    assert paired.within_comparable_type_delta_T_minus_N.isna().all()
    assert paired.composition_comparable_delta_T_minus_N.isna().all() and paired.pair_status.eq("HOLD").all()
    assert set(g[g.tissue.eq("tumor")&g.original_near_zero].donor)=={"P005"}
    assert len(t[t.status_within.eq("estimated")])==len(w)==2 and len(l)==653
    assert len(keep.drop_duplicates("unit_id"))==18
    assert int(keep.drop_duplicates("unit_id").n_native.sum())==83152
    assert int(keep.author_matched_all.sum())==0 and not keep.author_explicit_unclassified_observable.any()
    assert keep.n_scored_input.eq(keep.n_reference_labelled_input+keep.n_unknown_input).all()
    assert int(keep.drop_duplicates("unit_id").n_reference_labelled_input.sum())==13016
    assert original.signed_error.abs().max()<1e-12
    for side in ("S","R"):
        v=(g["B_unknown_"+side]+g["B_"+side+"_labelled_but_type_HOLD"]+
           g["B_"+side+"_eligible_type_outside_support"]+g["outcome_gate_excluded_"+side]+g["final_"+side])
        assert v.eq(g["original_B_"+side]).all()
        assert g["original_"+side].eq(g["original_B_"+side]+g["original_"+side+"_not_in_B"]).all()
    assert len(t[t.reference_lineage_valid & t.status_within.eq("HOLD")])==52
    cv=read(TAB/"normal_reference_cv.csv")
    assert set(cv[cv.valid].lineage)=={"absorptive","goblet","enteroendocrine"}
    sens=read(TAB/"cycle312_same_B_support_sensitivity.csv")
    assert len(sens)==38 and sens.exact_same_164_312_nuclei.all()
    assert sens.scope.eq("original_archived_B").sum()==36
    assert g.duplicated(COMPARE_KEY).sum()==0
    return g,t,w,identity,original

def validate_figure(g,w):
    s=read(FIG/"R3_irinotecan_celltype_donors_source.csv")
    assert s.point_id.is_unique and len(s)==36 and len(s[MARK[-1]].dropna())==2
    check=s.merge(g,on=COMPARE_KEY,suffixes=("_fig","_table"),validate="one_to_one")
    for m,y in zip(MARK,SAME):
        close(check[m],check[y+"_table"])
    for c in ("original_B_S","original_B_R","final_S","final_R","n_types"):
        assert check[c+"_fig"].eq(check[c+"_table"]).all()
    wt=read(FIG/"R3_irinotecan_celltype_donors_weights.csv")
    independent=read(CHECK/"independent_donor_lm.csv")
    assert len(w)==len(wt)==len(independent)==2
    assert independent.unit_id.eq("GSE294559_P006_normal").all()
    errs=[]
    for f in s[s.n_types.gt(0)].itertuples(index=False):
        cells=read(TASK/f.model_support_file)
        cells=cells[cells.method.eq(f.method)]
        k=wt[wt.point_id.eq(f.point_id)]
        h=independent[independent.unit_id.eq(f.unit_id)&independent.method.eq(f.method)]
        assert cells.G.eq(1).sum()==f.final_S and cells.G.eq(0).sum()==f.final_R
        assert h.S.sum()==f.final_S and h.R.sum()==f.final_R
        close(k[["p_S","p_R","common_weight"]].sum(axis=0),[1,1,1])
        close(k.common_weight,(k.p_S+k.p_R)/2)
        close(k.mu_S-k.mu_R,k.within_type_delta)
        calc_own=k.p_S*k.mu_S-k.p_R*k.mu_R
        calc_common=k.common_weight*(k.mu_S-k.mu_R)
        close(calc_own,k.own_component)
        close(calc_common,k.common_component)
        close(calc_own-calc_common,k.arithmetic_own_minus_common_component)
        close(calc_common.sum(),f.marker_common_weights)
        close(calc_own.sum(),f.marker_own_weights)
        close(h.common_component.sum(),f.marker_common_weights)
        errs.append(abs(h.common_component.sum()-f.marker_common_weights))
        assert not k.composition_reportable.any() and k.composition_component.isna().all()
        close(f.selection_same_nuclei_minus_original_M1,f.marker_same_M1-f.marker_original)
        close(f.estimand_own_minus_same_nuclei,f.marker_own_weights-f.marker_same_M1)
        close(f.total_common_minus_original,f.marker_common_weights-f.marker_original)
    cfg=load(CHECK/"figure_export.json")
    verify(cfg["exports"]+[cfg["source"]])
    sys.path.append(str(EXP/"database_research_24h_20261119/inputs/plot_dependencies"))
    from PIL import Image
    with Image.open(FIG/"R3_irinotecan_celltype_donors.png") as im:
        width,height=im.size
        im.verify()
    assert width>2800 and height>1800
    dat=(FIG/"R3_irinotecan_celltype_donors.pdf").read_bytes()
    assert dat.startswith(b"%PDF") and len(re.findall(rb"/Type /Page\b",dat))==1
    return max(errs),(width,height)

def validate_db():
    receipt=load(CHECK/"database_verification.json")
    verify([receipt["db"],receipt["actual_readonly_query"]]+receipt["query_results"])
    assert sha(OLD_DB)==receipt["parent_used_read_only_and_hash_preserved"]
    with closing(sqlite3.connect(DB.resolve().as_uri()+"?mode=ro",uri=True)) as s:
        s.execute("PRAGMA query_only=ON")
        assert s.execute("PRAGMA integrity_check").fetchone()==("ok",)
        assert s.execute("SELECT count(*) FROM r3_crc_celltype_figure").fetchone()==(36,)
        assert s.execute("SELECT count(*) FROM r3_crc_celltype_model_nuclei").fetchone()==(1412,)
        assert s.execute("SELECT count(*) FROM r3_crc_celltype_figure WHERE composition_contribution_own_minus_common IS NOT NULL").fetchone()==(0,)
    cases=("P006_normal_ucell_signed","P006_normal_bcs","P005_tumor_ucell_signed")
    for k in cases:
        saved=read(TASK/"queries"/(k+"_result.csv"))
        actual=point(k)
        prepared=actual.where(actual.notna(),None).copy()
        assert list(saved.columns)==list(prepared.columns)
        for c in saved:
            if pd.api.types.is_numeric_dtype(saved[c]) and pd.api.types.is_numeric_dtype(prepared[c]):
                close(saved[c],prepared[c])
            else:
                assert saved[c].fillna("").tolist()==prepared[c].fillna("").tolist()
    assert point(cases[-1]).within_type_delta.isna().all()
    return len(cases)

def validate_docs():
    docs=[TASK/"README.md",TASK/"一页结论.md",TASK/"资料核查与HOLD.md",TASK/"技术复跑记录.md",
          *sorted((TASK/"manuscript").glob("*.md"))]
    for f in docs:
        assert f.is_file()
        for link in re.findall(r"\]\((<[^>]+>|[^)]+)\)",f.read_text("utf-8-sig")):
            t=link.strip("<>").split("#",1)[0]
            if t.startswith(("https://","http://")):
                continue
            if (f.parent/t).resolve()==(CHECK/"delivery_verification.json").resolve():
                continue
            assert (f.parent/t).exists(),(f,t)
    d=(TASK/"一页结论.md").read_text("utf-8-sig")
    assert all(t in d for t in ("+0.0344","+0.0403","154/543","119/596","0/36"))
    return docs

def validate_summary():
    old=read(MULTIOME/"tables/donor_effect_summary.csv")
    new=read(TAB/"donor_summary.csv")
    for side,method in new.loc[new.tissue.isin(("normal","tumor")),["tissue","method"]].drop_duplicates().itertuples(index=False,name=None):
        for v,metric in zip(VERSIONS,("original_B_164_M1","original_B_312_M1")):
            a=new[new.tissue.eq(side)&new.method.eq(method)&new.metric.eq(metric)&
                  new.scope.eq("method_qualified")].iloc[0]
            b=old[old.branch.eq("B")&old.version.eq(v)&old.method.eq(method)&old.donor_scope.eq("own")&
                  old.metric.eq("delta_"+side)].iloc[0]
            close([a.CI95_low,a.CI95_high,a["mean"],a.LOO_min,a.LOO_max],
                  [b.CI95_low,b.CI95_high,b["mean"],b.LOO_min,b.LOO_max])
    for r in new[new.metric.eq("within_type_delta")].itertuples(index=False):
        assert r.bootstrap_reps==0 and r.n_donors<=1 and pd.isna(r.CI95_low) and pd.isna(r.LOO_min)

def main():
    verify_seal()
    fixed()
    g,t,w,roster,baseline=validate_tables()
    validate_summary()
    err,pixels=validate_figure(g,w)
    ndb=validate_db()
    docs=validate_docs()
    save(CHECK/"delivery_verification.json",{
      "status":"PASS_TECHNICAL_VALIDATION","date_and_time_beijing":now(),
      "workspace_scope":"exploratory descriptive expression analysis from fixed parent B supports",
      "registered_donors":int(roster.donor.nunique()),"verified_native_H5":len(roster),
      "registered_positions":len(g),"original_B_version_positions":len(baseline),
      "original_B_all_CI_and_LOO_reproduced":True,
      "original_B_max_effect_error":float(baseline.signed_error.abs().max()),
      "type_positions_audited":len(t),"estimated_type_rows":len(w),
      "donors_with_type_result":["P006"],"positions_with_composition":0,"eligible_paired_type_positions":0,
      "plot_weight_max_error_from_independent_H5":err,"figure_resolution_pixels":pixels,
      "database_integrity_and_query_rows_verified":ndb,
      "runtime":{"python":platform.python_version(),"numpy":np.__version__,"pandas":pd.__version__,
                 "scipy":scipy.__version__,"sqlite":sqlite3.sqlite_version,"R":load(CHECK/"R_runtime.json")}})
    outputs=[*docs,FIG/"R3_irinotecan_celltype_donors.pdf",FIG/"R3_irinotecan_celltype_donors.png",
             *sorted(FIG.glob("*.csv")),DB,TASK/"queries/figure_point.sql",TASK/"run.ps1",
             *sorted((TASK/"queries").glob("*.csv")), *sorted(TAB.glob("*.csv")),
             *sorted((TASK/"scripts").glob("*.*"))]
    save(CHECK/"output_manifest.json",{"checked_at":now(),"entries":[attest(p) for p in outputs]})
    record("delivery","technical_verified",
        {"native_H5":len(roster),"all_positions":len(g),"type_estimates":len(w),"composition_positions":0,
         "independent_donor_max_error":err,"query_cases":ndb},
        ("statistical-analysis","scientific-visualization","scientific-writing"))
    print("DELIVERY_VERIFIED",len(g),len(t),len(w),ndb,err)

if __name__=="__main__":
    main()
