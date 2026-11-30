"""Summarize across donors, preserving common rosters and independently flagged HOLDs."""
from common import *

SEED=208982026
NBOOT=20000
METRICS=("original_B_164_M1","original_B_312_M1","same_nuclei_M1","own_proportions_delta",
         "common_proportions_delta","composition_contribution_own_minus_common",
         "selection_same_nuclei_minus_original_M1","estimand_own_minus_same_nuclei",
         "reweighting_common_minus_own","total_common_minus_original")

def summarize(f, dimension, metric, n_pos, stats, loo):
    for scope in ("method_qualified","common_to_both_methods"):
        # Only common donor identities are copied between methods.  No cell pooling.
        pooled=f[f[metric].notna()]
        common=set.intersection(*(set(pooled.loc[pooled.method.eq(m),"donor"]) for m in METHODS))
        for method in METHODS:
            rows=pooled[pooled.method.eq(method)]
            if scope=="common_to_both_methods":
                rows=rows[rows.donor.isin(common)]
            rows=rows.sort_values("donor")
            ids=rows.donor.tolist()
            n=len(rows)
            y=rows[metric].to_numpy(dtype=float)
            label=dimension|{"method":method,"scope":scope,"metric":metric}
            assert len(set(ids))==n and n<=n_pos and np.isfinite(y).all()
            v=label|{"registered_donors":n_pos,"n_donors":n,"donors":"|".join(ids),
                "n_positive":int((y>0).sum()),"n_negative":int((y<0).sum()),"n_zero":int((y==0).sum()),
                "n_near_zero":int(((np.abs(y)<0.01)&(y!=0)).sum()),
                "mean":float(y.mean()) if n else None,
                "min":float(y.min()) if n else None,"max":float(y.max()) if n else None,
                "median":float(np.median(y)) if n else None,
                "bootstrap_reps":NBOOT if n>=6 else 0,"CI95_low":None,"CI95_high":None,
                "LOO_min":None,"LOO_max":None,"largest_influence_donor":None}
            if n>=6:
                if metric in ("original_B_164_M1","original_B_312_M1"):
                    parent_version=VERSIONS[0] if metric=="original_B_164_M1" else VERSIONS[1]
                    parent_scope="own" if scope=="method_qualified" else "both_methods"
                    key="/".join(["B",parent_version,parent_scope,*ids])
                else:
                    key="/".join([dimension["tissue"],dimension["endpoint"],scope,*ids])
                digest=hashlib.sha256(key.encode("ascii")).digest()[:8]
                rng=np.random.default_rng(np.random.SeedSequence([SEED,int.from_bytes(digest,"little")]))
                samples=rng.integers(0,n,size=(NBOOT,n))
                v["CI95_low"],v["CI95_high"]=np.quantile(y[samples].mean(axis=1),[.025,.975])
            if n>=3:
                means=(y.sum()-y)/(n-1)
                v["LOO_min"]=means.min()
                v["LOO_max"]=means.max()
                v["largest_influence_donor"]=ids[np.abs(means-y.mean()).argmax()]
                loo.extend(label|{"omitted_donor":d,"n_original":n,"n_remaining":n-1,
                                 "mean_without_donor":w,"mean_change_from_all":w-y.mean()} for d,w in zip(ids,means))
            stats.append(v)

def paired(pos,types):
    roster=pos[["donor","method"]].drop_duplicates()
    rows=[]
    for r in roster.sort_values(["donor","method"]).itertuples(index=False):
        z=pos[pos.donor.eq(r.donor)&pos.method.eq(r.method)].set_index("tissue",verify_integrity=True)
        assert set(z.index)=={"normal","tumor"}
        v=types[types.donor.eq(r.donor)&types.method.eq(r.method)&types.status_within.eq("estimated")]
        normals=v[v.tissue.eq("normal")].lineage.tolist()
        tumors=v[v.tissue.eq("tumor")].lineage.tolist()
        assert not tumors  # This release has no qualified tumour annotation source.
        rows.append({"donor":r.donor,"method":r.method,"normal_type":"|".join(normals),
             "tumor_type":"|".join(tumors),"S_normal_type_support":int(z.at["normal","final_S"]),
             "R_normal_type_support":int(z.at["normal","final_R"]),"S_tumor_type_support":int(z.at["tumor","final_S"]),
             "R_tumor_type_support":int(z.at["tumor","final_R"]),
             "old_pooled_deltaT":z.at["tumor","original_B_164_M1"],"old_pooled_deltaN":z.at["normal","original_B_164_M1"],
             "old_pooled_deltaT_minus_deltaN":z.at["tumor","original_B_164_M1"]-z.at["normal","original_B_164_M1"],
             "within_comparable_type_delta_T_minus_N":None,
             "composition_comparable_delta_T_minus_N":None,"pair_status":"HOLD",
             "hold_reason":"no_eligible_tumor_type" if normals else "neither_side_has_a_qualified_type_estimate"})
    return pd.DataFrame(rows)

def overlaps(units):
    summaries=[]
    for u in units.itertuples(index=False):
        for scope,fn in (("original_B_164","original_B"),("retained_same_type","final_models")):
            s=read(SUPPORT/fn/(u.unit_id+".csv.gz"))
            s=s[s.version.eq(VERSIONS[0])]
            k=[s[s.method.eq(m)].set_index("cell_id",verify_integrity=True)["G"] for m in METHODS]
            shared=k[0].index.intersection(k[1].index)
            a,b=(v.loc[shared] for v in k)
            union=k[0].index.union(k[1].index)
            summaries.append({"unit_id":u.unit_id,"donor":u.donor,"tissue":u.tissue,"scope":scope,
                "UCell_n":len(k[0]),"Beyondcell_n":len(k[1]),"shared_n":len(shared),
                "same_S":int((a.eq(1)&b.eq(1)).sum()),"same_R":int((a.eq(0)&b.eq(0)).sum()),
                "opposite_assignment":int((a!=b).sum()),"union_n":len(union),
                "jaccard":len(shared)/len(union) if len(union) else None})
    return pd.DataFrame(summaries)

def main():
    pos=read(TAB/"donor_positions.csv")
    ty=read(TAB/"type_effects.csv")
    assert len(pos)==36 and len(ty)==90
    stats=[]
    loo=[]
    for origin,z in pos.groupby("tissue",sort=True):
        for m in METRICS:
            summarize(z,{"tissue":origin,"endpoint":"donor_position"},m,9,stats,loo)
    for (origin,k),z in ty.groupby(["tissue","lineage"],sort=True):
        summarize(z,{"tissue":origin,"endpoint":k},"within_type_delta",9,stats,loo)
    q=paired(pos,ty)
    for metric in ("within_comparable_type_delta_T_minus_N","composition_comparable_delta_T_minus_N"):
        summarize(q,{"tissue":"paired_T_minus_N","endpoint":"comparable_type_only"},metric,9,stats,loo)
    numbers=pd.DataFrame(stats)
    write(TAB/"donor_summary.csv",numbers)
    write(TAB/"leave_one_donor_out.csv",loo)
    write(TAB/"paired_tumor_normal_type_scope.csv",q)
    write(TAB/"method_support_overlap.csv",overlaps(read(IN/"units.csv")))
    print("DONOR_SUMMARY",len(numbers),"LOO",len(loo),"PAIRED_TYPE_FITS",sum(q.pair_status.eq("estimated")))

if __name__=="__main__":
    main()
