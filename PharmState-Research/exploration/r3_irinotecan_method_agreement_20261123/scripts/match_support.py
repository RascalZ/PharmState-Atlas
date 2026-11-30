"""Outcome-blind rank/depth comparison and exact cell sets on the shared culture units."""
from agreement import *
from itertools import product

def coords(x,cols):
    out={}
    for c in cols:
        for name,q in (("min",0),("q05",.05),("q25",.25),("median",.5),("q75",.75),("q95",.95),("max",1)):
            out[c+"_"+name]=x[c].quantile(q) if len(x) else np.nan
        out[c+"_mean"]=x[c].mean()
    return out

def imbalance(a,b):
    if min(len(a),len(b))<2:return np.nan
    sd=np.sqrt((a.var()+b.var())/2)
    return (a.mean()-b.mean())/sd if sd else (0. if a.mean()==b.mean() else np.inf)

def bins(v):
    cuts=np.unique(np.quantile(v,np.linspace(0,1,6)))
    if len(cuts)==1:return np.zeros(len(v),dtype=int)
    return np.searchsorted(cuts[1:-1],v,side="left")

def match_unit(d,choice,key):
    field="u_rank" if choice=="ucell_only" else "b_rank"
    rows=[];stats=[];pools=[]
    for ar in ("S","R"):
        pools.extend([d[d.comparison.eq(c)&d.arm.eq(ar)] for c in ("both",choice)])
    depth_lo=max(x.D.quantile(.05) for x in pools)
    depth_hi=min(x.D.quantile(.95) for x in pools)
    reasons=[]
    for i,ar in enumerate(("S","R")):
        a,b=pools[2*i:2*i+2]
        rank_lo=max(a[field].quantile(.05),b[field].quantile(.05))
        rank_hi=min(a[field].quantile(.95),b[field].quantile(.95))
        stat={**key,"pair":choice,"arm":ar,"anchor_rank":field,"rank_low":rank_lo,"rank_high":rank_hi,
              "D_low_all_four":depth_lo,"D_high_all_four":depth_hi,"before_both":len(a),"before_only":len(b),
              "before_rank_SMD":imbalance(a[field],b[field]),"before_D_SMD":imbalance(a.D,b.D)}
        z=pd.concat([a,b])
        z=z[z.D.between(depth_lo,depth_hi)&z[field].between(rank_lo,rank_hi)].copy()
        stat.update(rectangle_both=int(z.comparison.eq("both").sum()),rectangle_only=int(z.comparison.eq(choice).sum()))
        if rank_lo>=rank_hi or depth_lo>=depth_hi or z.empty:
            reasons.append(ar+"_empty_common_score_or_depth_range");matched=z.iloc[:0].copy()
        else:
            z["rank_bin"]=bins(z[field]);z["depth_bin"]=bins(z.D)
            z["pick"]=z.cell_id.map(lambda cell:hashlib.sha256("|".join([key["unit_id"],choice,ar,cell]).encode()).hexdigest())
            take=[]
            for _,part in z.groupby(["rank_bin","depth_bin"],sort=True):
                a1=part[part.comparison.eq("both")].sort_values("pick"); b1=part[part.comparison.eq(choice)].sort_values("pick")
                n=min(len(a1),len(b1))
                if n:take.extend([a1.iloc[:n],b1.iloc[:n]])
            matched=pd.concat(take) if take else z.iloc[:0].copy()
        k=matched[matched.comparison.eq("both")];v=matched[matched.comparison.eq(choice)]
        assert len(k)==len(v)
        stat["matched_each"]=len(k);stat["after_rank_SMD"]=imbalance(k[field],v[field]);stat["after_D_SMD"]=imbalance(k.D,v.D)
        if len(k)<100:reasons.append(ar+"_matched_tail_lt100")
        for metric in ("after_rank_SMD","after_D_SMD"):
            if not np.isfinite(stat[metric]) or abs(stat[metric])>.10: reasons.append(ar+"_"+metric+"_inadequate")
        if len(matched):
            for col,val in key.items(): matched[col]=val
            matched["pair"]=choice
            rows.append(matched[UKEY+["pair","arm","comparison","cell_id","D",field,"rank_bin","depth_bin"]].rename(columns={field:"anchor_percentile"}))
        stats.append(stat)
    why=";".join(dict.fromkeys(reasons))
    for stat in stats:stat["balance_status"]="HOLD" if why else "balance_pass";stat["reason"]=why
    return stats,rows

def main():
    ck=CHK/"support_freeze.json"
    if ck.exists(): require(load(ck)["artifacts"]);print("SUPPORT_SEAL_VERIFIED");return
    require(load(CHK/"membership_freeze.json")["artifacts"])
    m=read(TAB/"unit_membership.csv")
    gate=read(TAB/"support_gates.csv")
    gates=gate[gate.base_model.eq("M1")].set_index(["unit_id","comparison"],verify_integrity=True)
    sup=read(SUP/"depth_supported_cells.csv.gz")
    elig=sup[sup.model.eq("M1")&sup.used_in_fit].copy()
    distributions=[];matches=[];check=[]
    for u in m.itertuples(index=False):
        key={k:getattr(u,k) for k in UKEY}
        d=read(IN/"membership"/(u.unit_id+".csv.gz")) if u.input_present else None
        ids=elig[elig.unit_id.eq(u.unit_id)]
        if d is not None: retained=d[d.cell_id.isin(ids.cell_id)]
        for c,ar in product(COMPS,("S","R")):
            gg=gates.loc[(u.unit_id,c)]
            raw=d[d.comparison.eq(c)&d.arm.eq(ar)] if d is not None else None
            for stage in ("raw","supported_range","fitted"):
                ix=sup[(sup.model.eq("M1"))&sup.unit_id.eq(u.unit_id)&sup.arm.eq(ar)&sup.comparison.eq(c)]
                if stage=="fitted": ix=ix[ix.used_in_fit]
                z=raw if stage=="raw" or raw is None else raw[raw.cell_id.isin(ix.cell_id)]
                stat={**key,"comparison":c,"arm":ar,"stage":stage,"n_registered":u.n_registered,"n_raw":len(raw) if raw is not None else None,
                      "n":len(z) if z is not None else None,"retained_fraction":len(z)/len(raw) if raw is not None and len(raw) else None}
                if z is not None:stat.update(coords(z,["u_rank","b_rank","D","n_counts"]))
                distributions.append(stat)
        for c in COMPS[1:]:
            if all(gates.loc[(u.unit_id,k),"status"]=="eligible_support" for k in ("both",c)):
                stats,rows=match_unit(retained[retained.comparison.isin(["both",c])],c,key)
                matches.extend(rows);check.extend(stats)
            else:
                for ar in ("S","R"):
                    check.append({**key,"pair":c,"arm":ar,"balance_status":"HOLD","reason":
                        "first_stage_M1_unavailable: "+" | ".join(k+" "+str(gates.loc[(u.unit_id,k),"reason"]) for k in ("both",c) if gates.loc[(u.unit_id,k),"status"]!="eligible_support")})
    write(TAB/"score_depth_distributions.csv",distributions)
    write(TAB/"rank_depth_balance.csv",check)
    cols=UKEY+["pair","arm","comparison","cell_id","D","anchor_percentile","rank_bin","depth_bin"]
    write(SUP/"matched_rank_depth_cells.csv.gz",pd.concat(matches,ignore_index=True) if matches else pd.DataFrame(columns=cols),gz=True)
    paths=[ROOT/"protocol.json",TAB/"unit_membership.csv",TAB/"label_cross.csv",TAB/"support_gates.csv",TAB/"ATAC_retention.csv",
           TAB/"score_depth_distributions.csv",TAB/"rank_depth_balance.csv",SUP/"matched_rank_depth_cells.csv.gz",SUP/"depth_supported_cells.csv.gz",
           CHK/"original_coefficient_replay.csv",ROOT/"scripts/models.R",ROOT/"scripts/membership.py",ROOT/"scripts/match_support.py",*sorted(SUP.glob("*.rds"))]
    assert len(gate)==258 and len(gs:=gates)==249
    save(ck,{"frozen_at":now(),"sequence":"case intersections, support, ranks and matched IDs committed before new effect fits",
             "artifacts":[receipt(p) for p in paths]})
    event("support_counts_committed","Unit S/R support and joint score-depth matching frozen; no new outcome coefficients in this phase",["statistical-analysis"])
    print(gate.groupby(["base_model","comparison","status"]).size().to_string())
    print("MATCHED_BEFORE_EFFECT",pd.DataFrame(check).query("arm=='S'").groupby(["pair","balance_status"]).size().to_dict())
if __name__=="__main__":main()
