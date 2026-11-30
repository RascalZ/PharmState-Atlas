"""Compare the official API scores and verify endpoint-free native support denominators."""

import sys
import numpy as np
import pandas as pd

import score_preflight as p


def matrix(path, dtype, m, n):
    assert path.stat().st_size == m*n*np.dtype(dtype).itemsize, path
    return np.memmap(path, mode="r", dtype=dtype, shape=(m,n))


def max_delta(a,b):
    take = np.isfinite(a) & np.isfinite(b)
    return float(np.max(np.abs(a[take]-b[take]))) if take.any() else np.nan


def unpack_unit(u, sets):
    folder = p.TASK / "scores/controls" / u.unit_id
    assert (folder / "set_ids.txt").read_text(encoding="utf-8").splitlines() == sets
    shape = (len(sets), u.n_registered)
    return {name: matrix(folder / f"{name}.bin", dtype, *shape) for name,dtype in (
        ("ucell","<f8"),("bcs","<f8"),("ucell_labels","u1"),("bcs_labels","u1"),("joint","u1"))}


def classify_independent(values):
    finite = np.isfinite(values)
    v = values[finite]
    lab = np.zeros(len(values),np.uint8)
    if len(v)<400 or len(np.unique(v))<4:
        lab[finite]=5
        return lab
    lo,hi=np.quantile(v,[.25,.75],method="linear")
    if lo>=hi or min(np.sum(v<lo),np.sum(v>hi))<100:
        lab[finite]=5
        return lab
    lab[finite]=1
    lab[finite & ((values==lo)|(values==hi))]=2
    lab[finite & (values<lo)]=3
    lab[finite & (values>hi)]=4
    return lab


def compare():
    plan = p.load(p.PROTOCOL)
    p.check_files(p.load(p.CHK / "score_complete.json")["score_receipts"])
    sets = plan["sets"]
    stats, discrepancies, methods = [], [], []
    for u in p.read(p.IN / "units.csv").itertuples(index=False):
        project = p.TASK / "scores/controls" / u.unit_id
        official = p.TASK / "official" / u.unit_id
        source = p.load(official / "receipt.json")
        for file in source["files"]:
            assert p.sha(official / file["name"]) == file["sha256"]
        assert source["selection_sha256"]==p.sha(p.SELECTED) and source["script_sha256"]==p.sha(p.TASK/"scripts/official.R")
        assert source["gene_sha256"]==u.native_gene_sha256 and source["cell_sha256"]==u.native_cell_sha256
        assert (source["n_native"],source["n_sets"],source["native_matrix_features"],source["UMI_sum"])==(
            u.n_registered,len(sets),u.n_features,u.total_UMI)
        arm_names=[f"{s}__{arm}" for s in sets for arm in ("up","down")]
        assert source["arm_order"] == arm_names and source["names_by_set"] == sets
        n = u.n_registered
        result = unpack_unit(u,sets)
        raw_arm = matrix(project/"ucell_raw_arms.bin","<f8",12,n)
        ref_arm = matrix(official/"ucell_unrounded_arms.bin","<f8",12,n)
        author = matrix(official/"beyondcell_author.bin","<f8",6,n)
        detected = matrix(official/"detected_gene_count.bin","<i2",6,n)
        official_csv = p.read(official/"ucell_arms_R.csv.gz")
        cells=(p.CRC/u.unit_id/"cells.txt").read_text(encoding="utf-8-sig").splitlines()
        assert list(official_csv.columns)==["cell_id",*arm_names] and official_csv.cell_id.tolist()==cells
        assert np.isfinite(ref_arm).all() and np.isfinite(raw_arm).all()
        assert np.all((detected>=0)&(detected<=490))
        handed = official_csv[arm_names].to_numpy(dtype=float).T
        signed = handed[::2]-handed[1::2]
        signed[detected<50]=np.nan
        signed.astype("<f8").tofile(official/"ucell_reference_signed.bin")
        assert np.array_equal(np.isfinite(signed).sum(axis=1),np.asarray(source["n_eligible_by_set"]))
        group_audit = p.read(project/"group_audit.csv")
        group_audit["bank"]=group_audit.set_id.str[0]
        group_audit["finite_fraction"]=group_audit.n_finite/group_audit.n_registered
        methods.append(group_audit)
        for j, name in enumerate(sets):
            u0,b0=result["ucell"][j],result["bcs"][j]
            ok = detected[j]>=50
            uf = np.isfinite(u0); bf = np.isfinite(b0)
            ur=signed[j]; br=author[j]
            arm_error=np.max(np.abs(raw_arm[2*j:2*j+2]-ref_arm[2*j:2*j+2]),axis=0)
            bad_arm=arm_error>1e-12
            bad_u=(uf!=np.isfinite(ur))|(uf!=ok)|(uf & np.isfinite(ur) & (abs(u0-ur)>1e-12))
            bad_b=(bf!=np.isfinite(br))|(bf!=ok)|(bf & np.isfinite(br) & (abs(b0-br)>.0051))
            for ix in np.flatnonzero(bad_u | bad_b | bad_arm):
                discrepancies.append({"unit_id":u.unit_id,"set_id":name,"native_index_1based":ix+1,"cell_id":cells[ix],
                    "n_detected":int(detected[j,ix]),"max_raw_arm_delta":arm_error[ix],"ucell_project":u0[ix],
                    "ucell_official":ur[ix],"bcs_project":b0[ix],"bcs_author":br[ix]})
            stats.append({"unit_id":u.unit_id,"donor_id":u.donor_id,"set_id":name,"bank":name[0],
                "n_native":n,"n_gene_gate_pass":int(ok.sum()),"native_axis_equal":True,
                "n_numeric_or_mask_mismatches":int((bad_u|bad_b|bad_arm).sum()),
                "ucell_raw_arm_max_abs":float(arm_error.max()),
                "ucell_signed_max_abs":max_delta(u0,ur),"beyondcell_max_abs":max_delta(b0,br),
                "ucell_finite_disagreement":int((uf!=np.isfinite(ur)).sum()),
                "bcs_finite_disagreement":int((bf!=np.isfinite(br)).sum()),
                "ucell_labels_python_official_different":int((classify_independent(ur)!=result["ucell_labels"][j]).sum()),
                "bcs_labels_python_official_different":int((classify_independent(br)!=result["bcs_labels"][j]).sum()),
                "score_parity_pass":not (bad_u|bad_b|bad_arm).any()})
    p.write(p.CHK/"official_score_comparison.csv",stats)
    p.write(p.CHK/"official_score_disagreements.csv",pd.DataFrame(discrepancies,columns=[
        "unit_id","set_id","native_index_1based","cell_id","n_detected","max_raw_arm_delta",
        "ucell_project","ucell_official","bcs_project","bcs_author"]))
    p.write(p.TAB/"method_group_denominators.csv",pd.concat(methods,ignore_index=True))
    print("OFFICIAL_COMPARISON",sum(s["n_native"] for s in stats),
          "cell-control comparisons,",len(discrepancies),"numeric/missingness disagreements",flush=True)


def check_depth(u,j,r,values,rels,basis,bins):
    D, U, B, group = values
    high,low = group==2,group==1
    valid = np.isfinite(D) & np.isfinite(U) & np.isfinite(B)
    high0,low0 = high & valid, low & valid
    assert (int(high.sum()),int(low.sum()),int(high0.sum()),int(low0.sum())) == (
        r.joint_high,r.joint_low,r.finite_depth_high,r.finite_depth_low)
    keep = high0 | low0
    if high0.any() and low0.any():
        hq = np.quantile(D[high0],[.05,.95],method="linear")
        lq = np.quantile(D[low0],[.05,.95],method="linear")
        lo,hi=max(hq[0],lq[0]),min(hq[1],lq[1])
        assert np.allclose([*hq,*lq,lo,hi],[r.D_high_q05,r.D_high_q95,r.D_low_q05,
            r.D_low_q95,r.common_D_lower,r.common_D_upper],rtol=0,atol=3e-13)
        keep &= (lo<hi)&(D>=lo)&(D<=hi)
    expected=np.where(keep,group,0)
    assert np.array_equal(expected,rels[j]),(u.unit_id,r.set_id,"native RNA support membership")
    g=high[keep].astype(float)
    assert sum(g)==r.supported_high and len(g)-sum(g)==r.supported_low
    assert len(np.unique(D[keep]))==r.distinct_supported_depths
    mix_high=mix_low=0
    if keep.any() and r.distinct_supported_depths>=4:
        cuts=np.unique(np.quantile(D[keep],np.linspace(0,1,6),method="linear"))
        labels=np.searchsorted(cuts[1:-1],D[keep],side="left")+1
        counts=bins.loc[(bins.unit_id==u.unit_id)&(bins.set_id==r.set_id)]
        assert len(counts)==len(np.unique(labels))
        for row in counts.itertuples():
            part=g[labels==row.bin]
            nh,nl=int(part.sum()),int(len(part)-part.sum())
            assert (nh,nl)==(row.n_high,row.n_low) and bool(row.mixed)==bool(nh and nl)
            if nh and nl:
                mix_high+=nh;mix_low+=nl
        assert mix_high==r.mixed_high and mix_low==r.mixed_low
    calculated=not np.isnan(basis[j]).all()
    if calculated:
        assert np.array_equal(np.all(np.isfinite(basis[j]),axis=0),keep)
        curves=basis[j][:,keep].T
        X=np.column_stack([np.ones(len(g)),g,curves])
        scaled=X.copy()
        scaled[:,1:]=(X[:,1:]-X[:,1:].mean(axis=0))/X[:,1:].std(axis=0,ddof=1)
        cond=np.linalg.cond(scaled)
        cov=X[:,[0,2,3,4]]
        modeled_group=cov@np.linalg.lstsq(cov,g,rcond=None)[0]
        g_fraction=np.sum((g-modeled_group)**2)/np.sum((g-g.mean())**2)
        assert np.isclose(cond,r.scaled_condition_number,rtol=1e-9) and np.isclose(g_fraction,r.group_residual_fraction,atol=1e-11)
        assert np.linalg.matrix_rank(X)==r.design_rank and X.shape[1]==r.design_columns
    passes = (r.ucell_status=="groupable" and r.bcs_status=="groupable" and r.ucell_finite>=400
        and min(r.joint_high,r.joint_low,r.finite_depth_high,r.finite_depth_low,r.supported_high,r.supported_low,
                mix_high,mix_low)>=100 and r.common_D_lower<r.common_D_upper and r.distinct_supported_depths>=4
        and min(mix_high/r.supported_high,mix_low/r.supported_low)>=.5 and calculated
        and r.design_rank==r.design_columns==5 and r.scaled_condition_number<=1e8 and r.group_residual_fraction>=.05)
    assert bool(passes)==bool(r.depth_design_pass)
    return bool(calculated)


def verify():
    plan=p.load(p.PROTOCOL)
    p.check_files(plan["frozen_external_inputs"]+plan["data_and_protocol_inputs"])
    p.check_files(p.load(p.CHK/"score_complete.json")["score_receipts"])
    entries=p.read(p.TAB/"technical_support_by_donor_and_control.csv")
    bins=p.read(p.TAB/"depth_bins.csv")
    refs=p.read(p.CHK/"official_score_comparison.csv")
    method_rows=p.read(p.TAB/"method_group_denominators.csv").set_index(["unit_id","set_id","method"],verify_integrity=True)
    native_disputes=p.read(p.CHK/"official_label_disagreements.csv")
    sets=plan["sets"]
    assert len(entries)==len(refs)==54 and not entries.duplicated(["set_id","donor_id"]).any()
    assert entries.outcome_eligibility.eq("NOT_EVALUATED").all()
    checked_designs=0
    native_files=[]
    for u in p.read(p.IN/"units.csv").itertuples(index=False):
        block=entries.loc[entries.unit_id==u.unit_id].set_index("set_id",verify_integrity=True)
        assert list(block.index)==sets
        ordinary=unpack_unit(u,sets)
        project_receipt=p.TASK/"scores/controls"/u.unit_id/"score.json"
        p.check_files(p.load(project_receipt)["files"])
        n=u.n_registered
        ref=p.TASK/"official"/u.unit_id
        official_receipt=p.load(ref/"receipt.json")
        for file in official_receipt["files"]:
            assert p.sha(ref/file["name"])==file["sha256"]
        uofficial=matrix(ref/"ucell_reference_signed.bin","<f8",6,n)
        bofficial=matrix(ref/"beyondcell_author.bin","<f8",6,n)
        raw_text=p.read(ref/"ucell_arms_R.csv.gz")
        ref_arms=raw_text.iloc[:,1:].to_numpy(dtype=float).T
        expected_signed=ref_arms[::2]-ref_arms[1::2]
        expected_signed[matrix(ref/"detected_gene_count.bin","<i2",6,n)<50]=np.nan
        assert np.array_equal(uofficial,expected_signed,equal_nan=True)
        depth=p.read(p.depth_file(u.unit_id))
        assert raw_text.cell_id.tolist()==depth.cell_id.tolist()
        D=depth.D.to_numpy()
        assert np.allclose(D,np.log1p(depth.n_counts),rtol=0,atol=1e-14)
        native=p.TASK/"support"/u.unit_id
        rels=matrix(native/"range_membership.bin","u1",6,n)
        basis=matrix(native/"depth_basis.bin","<f8",18,n).reshape(6,3,n)
        native_files.extend([p.receipt(path) for path in (project_receipt,ref/"receipt.json",
                            ref/"ucell_reference_signed.bin",native/"range_membership.bin",native/"depth_basis.bin")])
        for j,name in enumerate(sets):
            row=entries.loc[entries.unit_id.eq(u.unit_id)&entries.set_id.eq(name)].iloc[0]
            U,B=ordinary["ucell"][j],ordinary["bcs"][j]
            assert row.ucell_finite==np.isfinite(U).sum() and row.bcs_finite==np.isfinite(B).sum()
            assert row.both_finite==np.sum(np.isfinite(U)&np.isfinite(B)) and row.n_registered==n
            ul,bl=classify_independent(U),classify_independent(B)
            assert np.array_equal(ul,ordinary["ucell_labels"][j]) and np.array_equal(bl,ordinary["bcs_labels"][j])
            for method,labels,scores in (("ucell_signed",ul,U),("bcs",bl,B)):
                group=method_rows.loc[(u.unit_id,name,method)]
                assert (int(group.n_not_scored),int(group.n_middle),int(group.n_boundary),
                        int(group.n_R),int(group.n_S),int(group.n_unclassifiable))==tuple(
                            np.bincount(labels,minlength=6).tolist())
                assert group.n_zero==np.sum(scores==0) and group.n_distinct==len(np.unique(scores[np.isfinite(scores)]))
            joint=np.where((ul==4)&(bl==4),2,np.where((ul==3)&(bl==3),1,0))
            assert np.array_equal(joint,ordinary["joint"][j])
            assert (np.sum(ul==4),np.sum(ul==3),np.sum(bl==4),np.sum(bl==3))==(
                row.ucell_high,row.ucell_low,row.bcs_high,row.bcs_low)
            ru,rb=classify_independent(uofficial[j]),classify_independent(bofficial[j])
            independently_unequal=(ru!=ul)|(rb!=bl)
            # R's independently assigned labels were checked at every nucleus, including ties.
            reported=native_disputes.loc[native_disputes.unit_id.eq(u.unit_id)&native_disputes.set_id.eq(name)]
            if len(reported) or independently_unequal.any():
                assert set(reported.cell_id)==set(depth.cell_id[independently_unequal])
            checked_designs+=check_depth(u,j,row,(D,U,B,joint),rels,basis,bins)
            source=refs.loc[refs.unit_id.eq(u.unit_id)&refs.set_id.eq(name)].iloc[0]
            valid=(row.depth_design_pass and source.score_parity_pass and not len(reported))
            assert (row.technical_status=="PASS_TECHNICAL_SUPPORT")==valid
            if not valid:
                assert isinstance(row.technical_reason,str) and row.technical_reason
    counts=entries.assign(passed=entries.technical_status.eq("PASS_TECHNICAL_SUPPORT"))
    sums=counts.groupby(["bank","source_id","set_id"],sort=False).agg(
        n_donors=("donor_id","nunique"),n_technically_supported=("passed","sum"),n_registered=("n_registered","sum"),
        both_finite=("both_finite","sum"),joint_high=("joint_high","sum"),joint_low=("joint_low","sum"),
        common_depth_high=("supported_high","sum"),common_depth_low=("supported_low","sum"),
        lowest_donor_supported_high=("supported_high","min"),lowest_donor_supported_low=("supported_low","min")).reset_index()
    per=counts.groupby(["donor_id","unit_id"],sort=False).agg(
        n_registered_once=("n_registered","first"),n_lists=("set_id","size"),n_technically_supported=("passed","sum"),
        finite_min=("both_finite","min"),finite_max=("both_finite","max"),joint_high_min=("joint_high","min"),
        joint_high_max=("joint_high","max"),joint_low_min=("joint_low","min"),joint_low_max=("joint_low","max"),
        common_high_min=("supported_high","min"),common_high_max=("supported_high","max"),
        common_low_min=("supported_low","min"),common_low_max=("supported_low","max")).reset_index()
    p.write(p.TAB/"by_control.csv",sums);p.write(p.TAB/"by_donor.csv",per)
    by_bank=counts.groupby("bank",sort=False).agg(n_selected_controls=("set_id","nunique"),
        n_unique_donors=("donor_id","nunique"),n_control_donor_pairs=("passed","size"),
        n_technically_supported=("passed","sum")).reset_index()
    by_bank["n_controls_covering_all_9"]=[int(sums.loc[sums.bank.eq(v),"n_technically_supported"].eq(9).sum())
                                         for v in by_bank.bank]
    p.write(p.TAB/"by_bank.csv",by_bank)
    tested = refs.n_native.sum()
    assert len(per)==9 and len(sums)==6 and int(tested)==plan["total_unique_nuclei"]*6
    output_paths=[p.TAB/name for name in ("technical_support_by_donor_and_control.csv","by_control.csv","by_donor.csv","by_bank.csv",
        "method_group_denominators.csv","depth_bins.csv")]
    output_paths += [p.CHK/name for name in ("official_score_comparison.csv","official_score_disagreements.csv",
        "official_label_disagreements.csv")]
    audit={
        "time_beijing":p.now(),"technical_integrity_status":"PASS_NATIVE_MEMBERSHIP_AND_DENOMINATOR_AUDIT",
        "sets":sets,"n_unique_donors":9,"n_unique_registered_nuclei":plan["total_unique_nuclei"],
        "n_nucleus_control_pairs":int(tested),"n_raw_UCell_arm_pairs":int(tested*2),
        "n_donor_control_rows":54,"n_supported_donor_control_rows":int(counts.passed.sum()),
        "n_lists_with_all_9_donors":int(sums.n_technically_supported.eq(9).sum()),
        "n_checked_designs":checked_designs,
        "n_official_numeric_or_finite_disagreements":int(refs.n_numeric_or_mask_mismatches.sum()),
        "n_official_label_or_joint_disagreement_cells":len(native_disputes),
        "max_author_bcs_difference":float(refs.beyondcell_max_abs.max()),
        "max_official_UCell_raw_arm_difference":float(refs.ucell_raw_arm_max_abs.max()),
        "max_official_UCell_signed_difference":float(refs.ucell_signed_max_abs.max()),
        "all_native_common_depth_masks_reconstructed":True,"older_source_hashes_unchanged":True,
        "outcome_finiteness_variance_and_effect":"NOT_EVALUATED",
        "code":[p.receipt(path) for path in [*sorted((p.TASK/"scripts").glob("*.py")),
                 *sorted((p.TASK/"scripts").glob("*.R")),p.TASK/"run.ps1"]],
        "evidence":[p.receipt(path) for path in output_paths],
        "native_membership_and_reference_receipts":native_files,
        "external_reads":sorted(path.relative_to(p.PROJECT).as_posix() for path in p.ACCESSED)}
    p.save(p.CHK/"verification.json",audit)
    print(audit["technical_integrity_status"],audit["n_supported_donor_control_rows"],"/54;",int(tested),"cell-list pairs")
    print(sums.to_string(index=False))


if __name__=="__main__":
    stage=sys.argv[1]
    try:
        {"compare":compare,"verify":verify}[stage]()
    except Exception as err:
        p.save(p.CHK/f"{stage}_error_{p.now().replace(':','-')}.json",{"stage":stage,"time":p.now(),"error":repr(err)})
        raise
