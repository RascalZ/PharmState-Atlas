"""Rebuild labels and support from native scores, then use an independent natural-spline basis and FWL."""
from context import *

def mapped(path,dtype,m,n):
    assert path.stat().st_size==m*n*np.dtype(dtype).itemsize
    return np.memmap(path,mode="r",dtype=dtype,shape=(m,n))

def tails(v):
    good=np.isfinite(v)
    x=v[good]
    if len(x)<400 or np.unique(x).size<4:
        return np.zeros(len(v),np.int8)
    lo,hi=np.quantile(x,[.25,.75],method="linear")
    lower=good & (v<lo); upper=good & (v>hi)
    if lo>=hi or min(lower.sum(),upper.sum())<100:
        return np.zeros(len(v),np.int8)
    return np.where(lower,1,np.where(upper,2,0))

def independent_effect(depth,group,y):
    # Four knots give the same natural cubic spline space as original ns(D, df=3).
    t=(depth-depth.min())/(depth.max()-depth.min())
    k1,k2=np.quantile(t,[1/3,2/3],method="linear")
    assert 0<k1<k2<1
    def d(k):
        return np.maximum(t-k,0.)**3/(1.-k)
    last=d(k2)
    support=np.column_stack((np.ones(len(t)),t,d(0.)-last,d(k1)-last))
    assert np.linalg.matrix_rank(support)==4
    g=group.astype(float)
    residual=g-support@np.linalg.lstsq(support,g,rcond=None)[0]
    return float(np.dot(residual,y)/np.dot(residual,residual))

def main():
    rows=[]
    for unit in read(ROOT/"inputs/units.csv").itertuples(index=False):
        u=unit.unit_id;n=unit.n_registered
        d=read(RAW/u/"cells.csv.gz",usecols=["cell_id","D","n_counts",Y])
        D=d.D.to_numpy();y=d[Y].to_numpy()
        assert np.allclose(D,np.log1p(d.n_counts),atol=2e-14,rtol=0)
        assert d.cell_id.tolist()==(RAW/u/"cells.txt").read_text(encoding="utf-8-sig").splitlines()
        for bank in ("REAL","A","B"):
            keys=ids(bank);m=len(keys);src=scores(bank,u); dest=ROOT/"fits"/bank/u
            rp=read(dest/"unit_effects.csv")
            assert rp.set_id.tolist()==keys
            U=mapped(src/"ucell.bin","<f8",m,n);B=mapped(src/"bcs.bin","<f8",m,n)
            joint=mapped(src/"joint.bin","u1",m,n);members=mapped(dest/"native_support.bin","u1",m,n)
            baseline=(mapped(V1/"cache"/bank/"support"/u/"membership.bin","u1",m,n) if bank!="REAL"
                      else mapped(OLD/"fits/real"/u/"support.bin","u1",m,n))
            for j,r in enumerate(rp.itertuples(index=False)):
                a=tails(U[j]);b=tails(B[j]);g=np.where(a==b,a,0)
                assert np.array_equal(joint[j],g)
                good=np.isfinite(y)&np.isfinite(D)&np.isfinite(U[j])&np.isfinite(B[j])
                high=(g==2)&good;low=(g==1)&good
                keep=high|low
                if high.any() and low.any():
                    hq=np.quantile(D[high],[.05,.95],method="linear");lq=np.quantile(D[low],[.05,.95],method="linear")
                    left=max(hq[0],lq[0]);right=min(hq[1],lq[1])
                    keep &= (left<right)&(D>=left)&(D<=right)
                ok=r.control_status=="eligible_support" if hasattr(r,"control_status") else r.status=="eligible_support"
                expected=np.where(keep,g+(2 if ok else 0),0)
                assert np.array_equal(expected,members[j]),(bank,u,r.set_id)
                count_high=int((high&keep).sum());count_low=int((low&keep).sum())
                assert (count_high,count_low)==(r.n_support_S,r.n_support_R)
                vhi=np.var(y[high&keep],ddof=1) if count_high>=2 else np.nan
                vlo=np.var(y[low&keep],ddof=1) if count_low>=2 else np.nan
                assert np.allclose([vhi,vlo],[r.var_high,r.var_low],rtol=1e-12,atol=1e-15,equal_nan=True)
                ev=np.nan
                if ok:
                    assert min(count_high,count_low)>=100 and min(vhi,vlo)>1e-12 and (r.fit_high,r.fit_low)==(count_high,count_low)
                    ev=independent_effect(D[keep],high[keep],y[keep])
                    assert abs(ev-r.effect)<1e-11,(u,r.set_id,ev,r.effect)
                else:
                    assert not np.isfinite(r.effect)
                compare=np.where(keep,g,0) if bank!="REAL" else expected
                rows.append(dict(bank=bank,unit_id=u,set_id=r.set_id,n_registered=n,native_mask_disagreements=int((expected!=members[j]).sum()),
                    differences_vs_blind_or_real_archive=int((compare!=baseline[j]).sum()),fit_high=r.fit_high,fit_low=r.fit_low,
                    var_high=vhi,var_low=vlo,r_coefficient=r.effect,independent_coefficient=ev,abs_error=abs(ev-r.effect)))
    t=pd.DataFrame(rows);write(CHECK/"independent_unit_models.csv",t)
    assert len(t)==3591
    save(CHECK/"numeric_verification.json",dict(time_beijing=now(),version=VERSION,n_native=48827,n_real=int(t.bank.eq("REAL").sum()),
        n_controls=int(t.bank.ne("REAL").sum()),eligible_models=int(t.independent_coefficient.notna().sum()),
        native_model_membership_disagreements=int(t.native_mask_disagreements.sum()),differences_from_blind_support_or_real_archive=int(t.differences_vs_blind_or_real_archive.sum()),
        max_FWL_minus_R=float(t.abs_error.max()),min_supported_y_var=float(t[["var_high","var_low"]].min().min()),
        script=record(Path(__file__)),fixed_gene_names=record(GENES)))
    print("Independent native membership and FWL fits:",len(t),"maximum error",t.abs_error.max(),flush=True)
if __name__=="__main__":main()
