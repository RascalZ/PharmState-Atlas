"""Publish typed, source-keyed tables for the technical supplement and an isolated SQLite copy."""
import sqlite3
from contextlib import closing
from common import *
import numpy as np
from pandas.api import types

T = ROOT/"tables"
DB = ROOT/"database"
ARCH = "R3-original-v1.0"
RANK_NULL_I=("rank_k","rank_m")
RANK_NULL_F=("new_rank_real_mean","control_p025","control_median","control_p975","smoothed_upper")
KEYS = {"bank_summary":["version","bank"],"donor_summary":["version","bank","donor_id"],
        "control_summary":["version","bank","set_id"],"donor_controls":["version","bank","set_id","unit_id"],
        "method_counts":["version","bank","set_id","unit_id","method"],"depth_bins":["version","bank","set_id","unit_id","bin"],
        "leave_one_donor":["version","bank","omitted_donor_id"],"archive_original":["version","dataset_id"],
        "source_manifest":["source_id"]}
FOREIGN = {"donor_summary":[("bank_summary",["version","bank"])],"control_summary":[("bank_summary",["version","bank"])],
           "donor_controls":[("control_summary",["version","bank","set_id"]),("donor_summary",["version","bank","donor_id"])],
           "method_counts":[("donor_controls",["version","bank","set_id","unit_id"])],
           "depth_bins":[("donor_controls",["version","bank","set_id","unit_id"])],
           "leave_one_donor":[("bank_summary",["version","bank"])]}
def nulls(frame,integers=(),floats=()):
    for fields,kind in [(integers,"Int64"),(floats,"Float64")]:
        for k in fields:
            frame[k]=pd.Series(pd.NA,index=frame.index,dtype=kind)
    return frame

def read_parts(units):
    rows=[]; bins=[]; methods=[]
    for bank in ("A","B"):
        for u in units.itertuples(index=False):
            s=ROOT/"cache"/bank/"support"/u.unit_id
            src=s/"donor_lists.csv"; x=read(src)
            x["source_file"]=src.relative_to(ROOT).as_posix()
            x["source_csv_line"]=np.arange(len(x))+2
            x["stage"]=np.where(x.source_id.isin(IDS[:3]),"archived_six_replayed","remaining_392")
            rows.append(x)
            b=read(s/"bins.csv"); b.insert(0,"version",VERSION); bins.append(b)
            m=read(cache(bank,u.unit_id)/"group_audit.csv")
            m.insert(0,"version",VERSION);m["bank"]=bank;methods.append(m)
    tab=pd.concat(rows,ignore_index=True); met=pd.concat(methods,ignore_index=True)
    assert len(tab)==3582 and len(met)==7164
    for column in ("technical_reason","depth_design_reason"):
        tab[column]=tab[column].astype("string")
    # A set may yield some finite scores without meeting the frozen parent grouping rules.
    tab["any_both_finite"]=tab.both_finite.gt(0)
    tab["both_methods_groupable"]=tab.ucell_status.eq("groupable") & tab.bcs_status.eq("groupable")
    tab["match_pass"]=True  # all 398 source IDs checked in freeze.py
    nulls(tab,("fit_high","fit_low"),("control_cycle_effect","same_unit_real_effect"))
    return tab,met,pd.concat(bins,ignore_index=True)

def version_row(**kwargs):
    return dict(version=VERSION,dataset_id=STUDY,signature_id="sig-20898",**kwargs)

def assemble():
    units=read(ROOT/"inputs/units.csv")
    ver=load(ROOT/"checks/verification.json")
    assert ver["all_native_memberships_verified"] and not ver["new_outcome_access"]
    tab,methods,bins=read_parts(units)
    identities=read(BANKS/"tables/new_list_identity.csv")
    match=read(BANKS/"tables/all_bank_donor_summary.csv")
    match=match[match.arm.eq("down") & match.feature.eq("detection")]
    old=read(OLD/"tables/primary_study_ranking.csv")
    old=old[old.scope.eq("registered_full")].copy()
    old.insert(0,"version",ARCH)
    old["source_file"]=(OLD/"tables/primary_study_ranking.csv").relative_to(REPAIR).as_posix()
    old["reference_definition"]="original_average_expression_and_detection"
    true=read(OLD/"tables/primary_real_replay.csv")
    true=true[true.dataset_id.eq(STUDY)].set_index("donor_id",verify_integrity=True)
    orig_donor=read(OLD/"tables/primary_donor_summary.csv").query("dataset_id==@STUDY").set_index("donor_id",verify_integrity=True)
    old_loo=read(OLD/"tables/primary_leave_one_donor_out.csv").query("dataset_id==@STUDY and target=='registered' and denominator_rule=='fixed_full_control_bank'").set_index("omitted_donor")
    crc=old[old.dataset_id.eq(STUDY)].iloc[0]
    assert np.isclose(true.true_effect.mean(),crc.real_original_mean,rtol=0,atol=1e-14)
    assert (true.fit_S.sum(),true.fit_R.sum())==(crc.real_fit_S,crc.real_fit_R)
    assert np.allclose(true.true_effect.sort_index(),orig_donor.true_effect.sort_index(),atol=1e-14,rtol=0)
    control=[]; donor=[]; bankrows=[]; omission=[]
    for bank in ("A","B"):
        bt=tab[tab.bank.eq(bank)]
        id_table=identities[identities.bank.eq("crc_donor_detection_"+bank)].set_index("set_id")
        for sid,g in bt.groupby("source_id",sort=True):
            identity=id_table.loc[sid]
            control.append(version_row(bank=bank,source_id=sid,set_id=bank+"_"+sid,
                full_list_sha256=identity.full_signed_sha256,mapped_list_sha256=identity.mapped_signed_sha256,
                source_bank_file=(bank_dir(bank)/"all_sets.json").relative_to(REPAIR).as_posix(),
                n_registered_donors=9,n_registered_nuclei=int(g.n_registered.sum()),match_pass=True,
                n_finite_donors=int(g.any_both_finite.sum()),n_groupable_donors=int(g.both_methods_groupable.sum()),
                n_technical_donors=int(g.depth_design_pass.sum()),n_finite_nuclei=int(g.both_finite.sum()),
                n_joint_high=int(g.joint_high.sum()),n_joint_low=int(g.joint_low.sum()),
                n_supported_high=int(g.supported_high.sum()),n_supported_low=int(g.supported_low.sum()),
                technical_failures="|".join(g.loc[~g.depth_design_pass,"unit_id"]+":"+g.loc[~g.depth_design_pass,"technical_reason"].fillna("")),
                outcome_status=STATUS))
        ct=pd.DataFrame([r for r in control if r["bank"]==bank])
        full=ct.loc[ct.n_technical_donors.eq(9),"set_id"]
        bankrows.append(version_row(bank=bank,reference_definition="mean_expression_detection_plus_9_equal_donor_detection_deviations",
            method_pair="UCell_2.8.0_AND_Beyondcell_2.2.2",fixed_outcome_key="cycle_program__common_raw4_remove_all11",
            outcome_n_genes=164,depth_model="M1: group + ns(log1p(total_UMI),3)",rank_denominator_rule="all_9_same_eligible_units",
            weighting="equal_units_within_donor_then_equal_donors",scientific_gate=GATE,
            seed_decimal=str(load(BANKS/"protocol.json")["seeds"][bank]),source_bank_sha256=sha(bank_dir(bank)/"all_sets.json"),
            n_planned=199,n_match_pass=int(ct.match_pass.sum()),n_lists_any_finite_all9=int(ct.n_finite_donors.eq(9).sum()),
            n_lists_groupable_any=int(ct.n_groupable_donors.gt(0).sum()),n_lists_groupable_all9=int(ct.n_groupable_donors.eq(9).sum()),
            n_technical_full9=len(full),n_technical_partial=int(ct.n_technical_donors.between(1,8).sum()),
            n_technical_zero=int(ct.n_technical_donors.eq(0).sum()),registered_donors=9,observed_donors=int(bt[bt.depth_design_pass].donor_id.nunique()),
            registered_nuclei=48827,n_donor_list_pairs=len(bt),n_technical_donor_list_pairs=int(bt.depth_design_pass.sum()),
            native_nucleus_list_pairs=int(bt.n_registered.sum()),both_finite_nucleus_list_pairs=int(bt.both_finite.sum()),
            min_supported_high=int(bt.supported_high.min()),min_supported_low=int(bt.supported_low.min()),
            technical_upper_bound_for_m=len(full),archived_real_mean=crc.real_original_mean,
            source_archive_version=ARCH,rank_status=STATUS,source_protocol="protocol.json"))
        for d,g in bt.groupby("donor_id",sort=True):
            tr=true.loc[d]; ord_d=orig_donor.loc[d]; info=units.set_index("donor_id").loc[d]
            mb=match[(match.bank=="crc_donor_detection_"+bank)&(match.donor_id==d)].iloc[0]
            old_mb=match[(match.bank=="study_GSE294559")&(match.donor_id==d)].iloc[0]
            stats={}
            for col in ("both_finite","joint_high","joint_low","supported_high","supported_low"):
                vals=g[col];stats.update({col+"_min":int(vals.min()),col+"_median":float(vals.median()),col+"_max":int(vals.max())})
            donor.append(version_row(bank=bank,donor_id=d,unit_id=tr.unit_id,GEX_gsm=info.GEX_gsm,GEX_library=info.GEX_library,
                n_registered=int(tr.n_registered),n_planned_lists=199,n_dual_groupable=int(g.both_methods_groupable.sum()),
                n_technical=int(g.depth_design_pass.sum()),**stats,archived_true_effect=tr.true_effect,
                archived_true_high=int(tr.fit_S),archived_true_low=int(tr.fit_R),archive_k=int(ord_d.k),archive_m=int(ord_d.m),
                archived_source_version=ARCH,down_detect_gap_median_pp=100*mb.median_signed_gap,
                n_down_detect_gap_above3pp=int(mb.n_local_abs_gap_above_limit),
                original_down_detect_gap_median_pp=100*old_mb.median_signed_gap,
                original_n_down_detect_gap_above3pp=int(old_mb.n_local_abs_gap_above_limit),
                balance_source=(BANKS/"tables/all_bank_donor_summary.csv").relative_to(REPAIR).as_posix(),rank_status=STATUS))
            other=bt[bt.donor_id.ne(d)].groupby("set_id").depth_design_pass.sum()
            reference=true.loc[true.index!=d,"true_effect"].mean()
            assert np.isclose(reference,old_loo.loc[d].real_all_remaining,atol=2e-14,rtol=0)
            omission.append(version_row(bank=bank,omitted_donor_id=d,remaining_donors=8,
                full9_technical_lists_supporting_remaining8=int(other.loc[full].eq(8).sum()),
                all_technical_lists_supporting_remaining8=int(other.eq(8).sum()),archived_real_mean_remaining8=reference,
                archive_version=ARCH,rank_status=STATUS))
    controls=nulls(pd.DataFrame(control),("n_outcome_donors",),("control_effect_mean9","same_unit_real_mean9"))
    banks=nulls(pd.DataFrame(bankrows),RANK_NULL_I,RANK_NULL_F)
    donors=nulls(pd.DataFrame(donor),RANK_NULL_I,("new_control_median","new_control_p025","new_control_p975"))
    leave=nulls(pd.DataFrame(omission),("fixed_rank_k","fixed_rank_m","all_remaining_rank_k","all_remaining_rank_m"))
    srcs=[("release",REPAIR/"current_repair_release.json"),("active_errata",REPAIR/"cohort/eligibility_errata_20261104.json"),
          ("roster",IDENTITY),("local_freeze",ROOT/"protocol.json"),("frozen_preflight",SIX/"protocol.json"),("verification",ROOT/"checks/verification.json"),
          ("original_rank",OLD/"tables/primary_study_ranking.csv"),("archived_true",OLD/"tables/primary_real_replay.csv"),
          ("original_donor",OLD/"tables/primary_donor_summary.csv"),("original_omission",OLD/"tables/primary_leave_one_donor_out.csv"),
          ("matching_donor",BANKS/"tables/all_bank_donor_summary.csv"),("control_identity",BANKS/"tables/new_list_identity.csv")]
    srcs += [("fixed_readout_gene_names",EXP/"cross_cancer_state_refinement_20261110/metadata/fixed_program_gene_sets.json"),
             ("grouping_gene_names",EXP/"cross_cancer_independent_validation_20261110/assets/drug_signatures.json"),
             ("eleven_signature_gene_lists",EXP/"cross_cancer_state_pilot_20261109/assets/drug_signatures.json"),
             ("scoring_code",OLD/"scripts/score.py"),("M1_support_code",M1)]
    srcs += [(f"bank_{b}",bank_dir(b)/"all_sets.json") for b in ("A","B")]
    sources=pd.DataFrame([dict(source_id=k,**record(v)) for k,v in srcs])
    return dict(bank_summary=banks,donor_summary=donors,control_summary=controls,donor_controls=tab,
        method_counts=methods,depth_bins=bins,leave_one_donor=leave,archive_original=old,source_manifest=sources)

def database(tables):
    DB.mkdir(exist_ok=True)
    target=DB/"r3_crc_donor_detection.sqlite"
    tmp=target.with_name(target.name+".building")
    if tmp.exists(): tmp.unlink()
    full_dict=[]
    with closing(sqlite3.connect(tmp)) as con, con:
        con.execute("PRAGMA foreign_keys=ON")
        for name,frame in tables.items():
            keys=KEYS[name]
            assert not frame.duplicated(keys).any() and not frame[keys].isna().any().any()
            coldefs=[]
            for col in frame.columns:
                dtype=frame[col].dtype
                kind="INTEGER" if types.is_integer_dtype(dtype) or types.is_bool_dtype(dtype) else "REAL" if types.is_float_dtype(dtype) else "TEXT"
                coldefs.append('"'+col+'" '+kind+(" NOT NULL" if col in keys else ""))
                full_dict.append(dict(table_name=name,column_name=col,sqlite_type=kind,primary_key=col in keys,
                                      missing_rows=int(frame[col].isna().sum())))
            constraints=["PRIMARY KEY ("+",".join(keys)+")"]
            for parent,cols in FOREIGN.get(name,[]):
                cols=",".join(cols); constraints.append(f"FOREIGN KEY ({cols}) REFERENCES {parent}({cols})")
            con.execute(f"CREATE TABLE {name} ("+",".join(coldefs+constraints)+")")
            frame.to_sql(name,con,if_exists="append",index=False)
        assert con.execute("PRAGMA integrity_check").fetchone()==("ok",)
        assert con.execute("PRAGMA foreign_key_check").fetchall()==[]
        assert con.execute("SELECT count(*),count(rank_k),count(rank_m) FROM bank_summary").fetchone()==(2,0,0)
        assert con.execute("SELECT count(*),count(control_cycle_effect) FROM donor_controls").fetchone()==(3582,0)
    tmp.replace(target)
    write(DB/"field_dictionary.csv",full_dict)

def main():
    tab=assemble()
    for name,frame in tab.items():
        write(T/(name+".csv"),frame)
    database(tab)
    print(tab["bank_summary"].to_string(index=False))
    print(tab["donor_summary"].loc[lambda t:t.donor_id.str.endswith(("P003","P005","P007")),["bank","donor_id","n_registered","supported_high_min","supported_high_max","supported_low_min","supported_low_max","archived_true_effect","down_detect_gap_median_pp"]].to_string(index=False))

if __name__=="__main__":
    main()
