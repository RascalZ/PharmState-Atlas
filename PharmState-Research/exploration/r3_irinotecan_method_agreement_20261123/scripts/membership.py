"""Reconcile original cell identities, continuous scores and six frozen group labels before fitting."""
from agreement import *
from itertools import product
from collections import Counter

def proc(u,h,o):
    key={k:getattr(u,k) for k in UKEY}
    key.update(gsm=u.gsm,n_registered=int(u.n_registered))
    have=pd.notna(u.input_file)
    assert u.n_registered==h.registered_n
    flags={"input_present":have,"old_both_groupable":bool(h.both_groupable),"both_groupable":False,
           "original_hold":u.input_hold_reason if not have else "","old_both_finite":h.both_finite}
    cross=[]
    if have:
        path=CYCLE/u.input_file
        cols=["cell_id","n_counts","D",*[SIG+"__"+m+"__"+s for m in METHODS for s in ("label","score")]]
        d=read(path,usecols=lambda x:x in cols+["unit_id","donor_id"])
        assert len(d)==u.n_registered and d.cell_id.is_unique and d.cell_id.notna().all()
        for k in ("unit_id","donor_id"):
            if k in d: assert d[k].eq(getattr(u,k)).all()
        np.testing.assert_allclose(d.D,np.log1p(d.n_counts),rtol=0,atol=1e-12)
        source=CYCLE/u.labels_file
        other=None if source.resolve()==path.resolve() else read(source)
        out=d[["cell_id","n_counts","D"]].copy()
        gr=[]
        for m,p in zip(METHODS,("u","b")):
            v=d[SIG+"__"+m+"__score"]; lab=d[SIG+"__"+m+"__label"]
            assert set(lab.unique())<=set(LABS)
            if other is not None:
                z=other[other.signature_id.eq(SIG)]
                if u.dataset_id==STUDIES[0]:
                    z=z[z.method.eq(m)&z.tail_fraction.eq(.25)]
                    lcol,vcol="predicted_label","continuous_score"
                else: lcol,vcol=m+"_label",m
                z=z.set_index("cell_id",verify_integrity=True)
                assert set(z.index)==set(d.cell_id)
                z=z.loc[d.cell_id]
                assert np.array_equal(z[lcol].values,lab.values)
                np.testing.assert_allclose(z[vcol],v,atol=2e-12,rtol=2e-12,equal_nan=True)
            finite=np.isfinite(v)
            assert np.array_equal(~finite,lab.eq("not_scored")),(u.unit_id,m,"missing label")
            x=o[o.method.eq(m)].iloc[0]
            for k,k0,val in [("finite","orig_finite",finite.sum()),("S","orig_S",lab.eq("pred_S").sum()),("R","orig_R",lab.eq("pred_R").sum())]:
                flags[p+"_"+k]=int(val)
                assert int(x["reduced_"+k0])==val,(key,m,k,val,x["reduced_"+k0])
            group=finite.sum()>=400 and v[finite].nunique()>=4 and min(flags[p+"_S"],flags[p+"_R"])>=100
            gr.append(group);flags[p+"_groupable"]=bool(group)
            lo,hi=v[finite].quantile([.25,.75])
            mid=lab.eq("middle")
            assert ((v[mid]>lo)&(v[mid]<hi)).all(),(u.unit_id,m,"non-strict middle")
            flags.update({p+"_q25":lo,p+"_q75":hi,p+"_middle":int(mid.sum()),p+"_tie":int(lab.eq("boundary_tie").sum()),
                         p+"_unclassified":int(lab.eq("unclassifiable").sum()),p+"_not_scored":int(lab.eq("not_scored").sum())})
            out[p+"_label"]=lab
            out[p+"_score"]=v
            out[p+"_rank"]=v.rank(method="average",pct=True)
        flags["both_groupable"]=all(gr)
        assert flags["both_groupable"]==bool(h.both_groupable)
        if not all(gr): flags["original_hold"]="original_method_grouping_ineligible"
        finite=out.u_score.notna()&out.b_score.notna()
        flags["both_finite"]=int(finite.sum())
        assert flags["both_finite"]==h.both_finite
        for arm in ("S","R"):
            a=out.u_label.eq("pred_"+arm); b=out.b_label.eq("pred_"+arm)
            for k,z in [("union",a|b),("intersection",a&b)]:
                n=int((z&finite).sum())
                flags[arm+"_"+k]=n
                old=h[arm+"_"+k]
                assert n==old or n==0 and pd.isna(old)
            denom=flags[arm+"_union"]
            j=flags[arm+"_intersection"]/denom if denom else np.nan
            flags[arm+"_jaccard"]=j
            old=h[arm+"_jaccard"]
            assert np.isclose(j,old,atol=1e-12,equal_nan=True)
        flags["label_evidence"]="independent archived table and analyzed case" if other is not None else "accepted case; original counts/intersection cross-check"
        flags["labels_file"]=loc(source); flags["case_file"]=loc(path)
        # The registered culture key scopes every barcode. Preserve any native library suffix verbatim.
        out["library"]=str(u.gsm)
        out["native_id"]=out.cell_id
        if u.dataset_id==STUDIES[0]:
            split=out.cell_id.str.split(":",n=1,expand=True); out["library"]=split[0];out["native_id"]=split[1]
        if u.dataset_id=="GSE294559":
            split=out.cell_id.str.split("::",expand=True)
            assert split.shape[1]==3 and split[0].eq(u.gsm).all()
            out["library"]=split[1];out["native_id"]=split[2]
        assert not out[["library","native_id"]].duplicated().any()
        c=Counter(zip(out.u_label,out.b_label))
        out["comparison"]=""; out["arm"]=""
        for comp,labels in zip(COMPS,[(("pred_S","pred_S"),("pred_R","pred_R")),(("pred_S","middle"),("pred_R","middle")),(("middle","pred_S"),("middle","pred_R"))]):
            for arm,(ul,bl) in zip(("S","R"),labels):
                hit=out.u_label.eq(ul)&out.b_label.eq(bl)
                assert out.loc[hit,"comparison"].eq("").all()
                out.loc[hit,["comparison","arm"]]=[comp,arm]
        for k in UKEY:out[k]=key[k]
        write(IN/"membership"/(u.unit_id+".csv.gz"),out,gz=True)
        flags["uS_bR"]=c["pred_S","pred_R"];flags["uR_bS"]=c["pred_R","pred_S"]
        assert sum(c.values())==u.n_registered
    for ul,bl in product(LABS,repeat=2):
        cross.append(dict(**key,u_label=ul,b_label=bl,n=c[ul,bl] if have else None,input_present=have))
    return {**key,**flags},cross

def main():
    folders(); require(load(CHK/"protocol_freeze.json")["artifacts"])
    ck=CHK/"membership_freeze.json"
    if ck.exists():
        require(load(ck)["artifacts"]);print("MEMBERSHIP_VERIFIED");return
    require(load(CHK/"protocol_freeze.json")["core_and_cases"])
    r=read(ROSTER);h=selected(MEMB).set_index("unit_id",verify_integrity=True);o=selected(UNIT)
    pilot=r.donor_id.str.endswith("::JK152")|r.unit_id.eq("GSE294559_P001")
    rows=[];cross=[]
    for phase,rs in [("pilot",r[pilot]),("remaining",r[~pilot])]:
        for u in rs.itertuples(index=False):
            w,z=proc(u,h.loc[u.unit_id],o[o.unit_id.eq(u.unit_id)])
            rows.append(w);cross.extend(z)
        if phase=="pilot":
            assert len(rows)==5 and all(x["both_groupable"] for x in rows)
            write(CHK/"pilot_P001_JK152.csv",rows)
            event("pilot_identity","P001 and four original JK152 libraries: unique IDs, labels, two finite, intersections/unions agree",["statistical-analysis"])
    rows=pd.DataFrame(rows).sort_values(UKEY)
    assert len(rows)==83 and rows.input_present.sum()==57 and rows.both_groupable.sum()==55
    write(TAB/"unit_membership.csv",rows);write(TAB/"label_cross.csv",pd.DataFrame(cross).sort_values(UKEY+["u_label","b_label"]))
    paths=[TAB/"unit_membership.csv",TAB/"label_cross.csv",CHK/"pilot_P001_JK152.csv",*sorted((IN/"membership").glob("*.csv.gz"))]
    save(ck,{"frozen_at":now(),"stage":"labels only; prior to fitting","artifacts":[receipt(v) for v in paths]})
    event("membership_sealed","Complete six-by-six label tables in each of 83 units. Unmeasured counts remain NULL.",["statistical-analysis"])
    print("AXES_VERIFIED",len(rows),rows.input_present.sum(),rows.both_groupable.sum(),len(cross))
if __name__=="__main__": main()
