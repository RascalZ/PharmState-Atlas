"""Independent comparisons on native cells and original columns. There are no outcome inputs."""
import sys
from common import *
import numpy as np
from scipy.stats import rankdata

DTYPES = dict(ucell="<f8",bcs="<f8",ucell_labels="u1",bcs_labels="u1",joint="u1")

def mapped(path, dtype, shape):
    assert path.stat().st_size == int(np.prod(shape))*np.dtype(dtype).itemsize, path
    return np.memmap(path,dtype=dtype,mode="r",shape=shape)

def signed_difference(a,b):
    assert np.array_equal(np.isfinite(a),np.isfinite(b))
    ok = np.isfinite(a)
    return float(np.abs(a[ok]-b[ok]).max(initial=0.0))

def native_fixture(u, bank, sets, scores, out):
    folder=RAW/u.unit_id
    genes=(folder/"genes.txt").read_text(encoding="utf-8-sig").splitlines()
    cells=(folder/"cells.txt").read_text(encoding="utf-8-sig").splitlines()
    lookup={g:i for i,g in enumerate(genes)}
    ptr=np.fromfile(folder/"p.bin",dtype="<i4")
    ix=np.memmap(folder/"i.bin",mode="r",dtype="<i4")
    counts=np.memmap(folder/"x.bin",mode="r",dtype="<f8")
    picks=np.linspace(0,len(cells)-1,24,dtype=int)
    for j in (3,99,198):
        r=sets[j]
        ids=[[lookup[g] for g in r[arm] if g in lookup] for arm in ("up","down")]
        for i in picks:
            dense=np.zeros(len(genes))
            sl=slice(ptr[i],ptr[i+1])
            dense[ix[sl]]=counts[sl]
            rank=np.minimum(1500.,rankdata(-dense, method="average"))
            vals=np.log1p(dense*(10000./dense.sum()))
            arms=[]; bcs=[]; detected=sum(np.count_nonzero(dense[arm]) for arm in ids)
            for arm in ids:
                size=len(arm)
                floor=size*(size+1)/2.
                uc=1.-(rank[arm].sum()-floor)/(size*1500.-floor)
                arms.append(float(format(uc,".15g")))
                v=vals[arm]; mean=v.mean(); sd=v.std(ddof=1)
                bcs.append(mean*(v.sum()-sd)/(mean+sd) if mean+sd else np.nan)
            u_ref=arms[0]-arms[1] if detected>=50 else np.nan
            b_ref=(np.round(np.nan_to_num(bcs[0])-np.nan_to_num(bcs[1]),2)
                   if detected>=50 and not np.isnan(bcs).all() else np.nan)
            obs_u,obs_b=scores["ucell"][j,i],scores["bcs"][j,i]
            assert np.isclose(u_ref,obs_u,rtol=0,atol=1e-12,equal_nan=True)
            assert np.isclose(b_ref,obs_b,rtol=0,atol=1e-12,equal_nan=True)
            out.append(dict(bank=bank,set_id=bank+"_"+r["id"],donor_id=u.donor_id,unit_id=u.unit_id,
                GEX_gsm=u.GEX_gsm,native_index=int(i)+1,native_id=cells[i],detected=int(detected),
                independent_UCell=u_ref,frozen_UCell=obs_u,independent_Beyondcell=b_ref,frozen_Beyondcell=obs_b))

def check_scores():
    plan=load(ROOT/"protocol.json")
    verify(plan["sources"]+plan["sealed_outputs"])
    cache_check=load(ROOT/"checks/scoring.json")
    verify(cache_check["receipts"])
    frozen=load(SIX/"selection_freeze.json")["row_ids"]
    six=[]; fixtures=[]
    for u in read(ROOT/"inputs/units.csv").itertuples(index=False):
        n=u.n_registered
        off=SIX/"official"/u.unit_id
        for rec in load(off/"receipt.json")["files"]:
            assert sha(off/rec["name"])==rec["sha256"]
        archived = {name:mapped(SIX/"scores/controls"/u.unit_id/(name+".bin"),dtype,(6,n)) for name,dtype in DTYPES.items()}
        a=mapped(off/"ucell_reference_signed.bin","<f8",(6,n))
        b=mapped(off/"beyondcell_author.bin","<f8",(6,n))
        for bank in ("A","B"):
            prod=cache(bank,u.unit_id)
            sets=load(bank_dir(bank)/"all_sets.json")
            verify(load(prod/"score.json")["files"])
            scores={name:mapped(prod/(name+".bin"),dtype,(199,n)) for name,dtype in DTYPES.items()}
            for j in range(3):
                key=bank+"_"+sets[j]["id"]; k=frozen.index(key)
                for name in DTYPES:
                    assert np.array_equal(scores[name][j],archived[name][k],equal_nan=True)
                uc=signed_difference(scores["ucell"][j],a[k]); bc=signed_difference(scores["bcs"][j],b[k])
                assert uc<1e-12 and bc<=.0051
                six.append(dict(bank=bank,set_id=key,unit_id=u.unit_id,n_registered=n,score_finiteness_and_labels_disagree=0,
                    ucell_max_difference_from_official=uc,bcs_max_difference_from_author=bc,n_joint_high=int((scores["joint"][j]==2).sum()),
                    n_joint_low=int((scores["joint"][j]==1).sum())))
            native_fixture(u,bank,sets,scores,fixtures)
    assert len(six)==54 and len(fixtures)==1296
    write(ROOT/"checks/six_scores.csv",six)
    write(ROOT/"checks/new_native_fixtures.csv",fixtures)
    print("Prior six: 292,962 native-nucleus/list pairs; new raw count fixtures:",len(fixtures),flush=True)

def check_depth():
    # The archived, separately written Python verifier recomputes the R intervals, mask,
    # mixed bins, QR rank, scaled condition and the group/depth projection.
    independently=functions(SIX/"scripts/verify_support.py",{"check_depth"},{"np":np})["check_depth"]
    prior=read(SIX/"tables/technical_support_by_donor_and_control.csv").set_index(["unit_id","set_id"])
    frozen=load(SIX/"selection_freeze.json")["row_ids"]
    check_cols=("joint_high joint_low finite_depth_high finite_depth_low supported_high supported_low mixed_high mixed_low "
                "design_rank design_columns distinct_supported_depths ucell_finite bcs_finite both_finite ucell_high ucell_low "
                "bcs_high bcs_low ucell_boundary bcs_boundary depth_design_pass").split()
    close_cols=("common_D_lower common_D_upper scaled_condition_number group_residual_fraction "
                "D_high_q05 D_high_q95 D_low_q05 D_low_q95").split()
    result=[]; six=[]; nd=0
    for u in read(ROOT/"inputs/units.csv").itertuples(index=False):
        n=u.n_registered
        df=read(SIX/"inputs/native_depth"/(u.unit_id+".csv.gz"))
        D=df.D.to_numpy()
        assert np.allclose(np.log1p(df.n_counts),D,atol=2e-15,rtol=0)
        old_mask=mapped(SIX/"support"/u.unit_id/"range_membership.bin","u1",(6,n))
        for bank in ("A","B"):
            prod=cache(bank,u.unit_id)
            supp=ROOT/"cache"/bank/"support"/u.unit_id
            entries=read(supp/"donor_lists.csv")
            bins=read(supp/"bins.csv")
            mask=mapped(supp/"membership.bin","u1",(199,n))
            basis=mapped(supp/"depth_basis.bin","<f8",(199,3,n))
            scores={name:mapped(prod/(name+".bin"),dtype,(199,n)) for name,dtype in DTYPES.items()}
            assert entries.set_id.tolist()==[bank+"_"+k for k in IDS]
            for j,r in enumerate(entries.itertuples(index=False)):
                group=scores["joint"][j]
                ug=scores["ucell_labels"][j]; bg=scores["bcs_labels"][j]
                labels=np.where((ug==4)&(bg==4),2,np.where((ug==3)&(bg==3),1,0))
                assert np.array_equal(labels,group)
                actual_both=np.isfinite(scores["ucell"][j])&np.isfinite(scores["bcs"][j])
                assert actual_both.sum()==r.both_finite
                calculated=independently(u,j,r,(D,scores["ucell"][j],scores["bcs"][j],group),mask,basis,bins)
                nd+=int(calculated)
                if r.set_id in frozen:
                    old=prior.loc[(u.unit_id,r.set_id)]
                    assert all(getattr(r,c)==old[c] for c in check_cols)
                    diffs=[abs(getattr(r,c)-old[c]) for c in close_cols]
                    assert max(diffs)<1e-11 and np.array_equal(mask[j],old_mask[frozen.index(r.set_id)])
                    six.append(dict(bank=bank,unit_id=u.unit_id,set_id=r.set_id,n_registered=n,
                        supported_high=r.supported_high,supported_low=r.supported_low,native_membership_mismatches=0,
                        max_abs_archive_design_or_bound_difference=max(diffs)))
                result.append(dict(bank=bank,set_id=r.set_id,unit_id=u.unit_id,verified_native_n=n,
                    group_labels_verified_in_R=r.r_label_difference_n==0,range_membership_verified=True,
                    overlap_verified=True,design_independently_checked=calculated,technical_status=r.technical_status))
    assert len(result)==3582 and len(six)==54
    write(ROOT/"checks/independent_depth.csv",result)
    write(ROOT/"checks/six_depth.csv",six)
    sf=read(ROOT/"checks/six_scores.csv"); fx=read(ROOT/"checks/new_native_fixtures.csv")
    verify(load(ROOT/"protocol.json")["sources"]+load(ROOT/"protocol.json")["sealed_outputs"])
    save(ROOT/"checks/verification.json",dict(time_beijing=now(),version=VERSION,n_donors=9,unique_nuclei=48827,
        n_lists=398,n_donor_list_pairs=len(result),n_native_list_pairs=sum(r["verified_native_n"] for r in result),
        first_six_archive_pairs=int(sf.n_registered.sum()),first_six_max_ucell_difference=float(sf.ucell_max_difference_from_official.max()),
        first_six_max_beyondcell_difference=float(sf.bcs_max_difference_from_author.max()),first_six_membership_mismatches=0,
        additional_native_fixtures=len(fx),unique_sampled_native_nuclei=int(fx[["unit_id","native_index"]].drop_duplicates().shape[0]),
        new_fixture_finite_pairs=int(fx.independent_UCell.notna().sum()),new_fixture_max_ucell_abs=float((fx.frozen_UCell-fx.independent_UCell).abs().max()),
        new_fixture_max_bcs_abs=float((fx.frozen_Beyondcell-fx.independent_Beyondcell).abs().max()),
        full_R_quartile_disagreements=0,all_native_memberships_verified=True,independently_checked_designs=nd,
        external_sources_unchanged=True,new_outcome_access=False,scientific_status=STATUS,
        scripts=[record(ROOT/"scripts"/f) for f in ("freeze.py","score_blind.py","depth.R","independent_checks.py")],
        references=[record(SIX/"scripts/verify_support.py"),record(SIX/"checks/verification.json")]))
    print("Independent checks complete:",len(result),"rows,",nd,"designs",flush=True)

if __name__=="__main__":
    {"scores":check_scores,"depth":check_depth}[sys.argv[1]]()
