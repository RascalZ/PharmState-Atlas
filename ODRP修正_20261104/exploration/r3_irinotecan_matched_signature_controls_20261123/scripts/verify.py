"""Audit native labels, independent spline fits, matched cultures, ranks and the published figure."""
from study import *
from trace import trace
import re
import subprocess
import shutil

def close(x,y,tol=2e-12):
    np.testing.assert_allclose(x,y,atol=tol,rtol=0,equal_nan=True)
def native_file(p,n,k,dtype):
    assert p.stat().st_size==n*k*np.dtype(dtype).itemsize,p
    return np.memmap(p,dtype=dtype,mode="r",shape=(k,n))
def nat_labels(v):
    valid=np.isfinite(v);x=v[valid];a=np.zeros(v.size,np.uint8)
    if x.size>=400 and len(np.unique(x))>=4:
        lo,hi=np.quantile(x,[.25,.75]);lower=valid&(v<lo);upper=valid&(v>hi)
        if lo<hi and min(lower.sum(),upper.sum())>=100:
            a[valid]=1;a[(v==lo)|(v==hi)]=2;a[lower]=3;a[upper]=4
            return a
    a[valid]=5;return a

def independent_effect(x,y,g):
    # Cubic truncated-power representation of a natural spline with the same type-7 interior knots.
    scaled=(x-x.min())/(x.max()-x.min())
    q1,q2=np.quantile(scaled,[1/3,2/3])
    def basis(k):
        return np.maximum(scaled-k,0)**3-(1-k)/(1-q2)*np.maximum(scaled-q2,0)**3
    xx=np.column_stack([np.ones(x.size),g,scaled,basis(0),basis(q1)])
    fit,_,rank,_=np.linalg.lstsq(xx,y,rcond=None)
    if rank!=5:raise ValueError("independent natural-spline design is not full rank")
    return fit[1]

def native(u,mode):
    sp=ROOT/"scores"/mode/u.unit_id;fp=FIT/mode/u.unit_id
    fit=read(fp/"unit_effects.csv");expected=["REAL"] if mode=="real" else load(CHK/(u.dataset_id+"_bank.json"))["accepted_ids"]
    assert fit.set_id.tolist()==expected
    if not u.input_present:
        assert fit.effect.isna().all() and fit.n_original_S.isna().all() and fit.n_original_R.isna().all()
        return
    rec=load(sp/"score.json");verify(rec["files"])
    ids=(sp/"set_ids.txt").read_text().splitlines()
    assert ids==expected
    n=int(u.n_registered);num=len(ids)
    scores=[native_file(sp/(p+".bin"),n,num,"<f8") for p in ("ucell","bcs")]
    labs=[native_file(sp/(p+"_labels.bin"),n,num,"uint8") for p in ("ucell","bcs")]
    joint=native_file(sp/"joint.bin",n,num,"uint8")
    support=native_file(fp/"support.bin",n,num,"uint8")
    group=read(sp/"group_audit.csv").set_index(["set_id","method"])
    d=case(u);depth=np.log1p(d.n_counts.to_numpy());y=d[Y].to_numpy()
    close(depth,d.D.to_numpy(),1e-12)
    maxerr=0.;fit_n=0;positions=0;hi_all=0;lo_all=0
    for k,row in enumerate(fit.itertuples()):
        for method_ix,m in enumerate(("ucell_signed","bcs")):
            recorded=group.loc[(row.set_id,m)]
            lab=nat_labels(scores[method_ix][k]);assert np.array_equal(lab,labs[method_ix][k]),(u.unit_id,row.set_id,m)
            actual=np.bincount(lab,minlength=6)
            assert np.array_equal(actual,recorded[["n_not_scored","n_middle","n_boundary","n_R","n_S","n_unclassifiable"]].to_numpy(int))
            assert n==actual.sum()==recorded.n_registered and actual[0]+recorded.n_finite==n
        z=np.where((labs[0][k]==4)&(labs[1][k]==4),2,np.where((labs[0][k]==3)&(labs[1][k]==3),1,0))
        assert np.array_equal(z,joint[k])
        hi=z==2;lo=z==1
        assert (hi.sum(),lo.sum())==(row.n_original_S,row.n_original_R)
        valid=(hi|lo)&np.isfinite(depth)&np.isfinite(y)&np.isfinite(scores[0][k])
        if (valid&hi).any() and (valid&lo).any():
            a,b=np.quantile(depth[valid&hi],[.05,.95]);c,e=np.quantile(depth[valid&lo],[.05,.95])
            low=max(a,c);high=min(b,e);valid=valid&(low<high)&(depth>=low)&(depth<=high)
        assert np.array_equal(valid,support[k]>0)
        assert ((valid&hi).sum(),(valid&lo).sum())==(row.n_support_S,row.n_support_R)
        eligible=np.isfinite(row.effect)
        assert eligible==(row.status=="eligible_support")
        if eligible:
            assert min(row.fit_S,row.fit_R,row.n_mixed_S,row.n_mixed_R)>=100
            assert min(row.fraction_mixed_S,row.fraction_mixed_R)>=.5 and row.design_rank==row.design_columns==5
            assert row.scaled_kappa<=1e8 and row.G_residual_fraction>=.05
            effect=independent_effect(depth[valid],y[valid],hi[valid].astype(int))
            err=abs(effect-row.effect);assert err<3e-10,(u.unit_id,row.set_id,err)
            maxerr=max(err,maxerr);fit_n+=1
        tag=z*np.asarray(valid,dtype=int)+np.asarray(valid,dtype=int)*(2 if eligible else 0)
        assert np.array_equal(tag,support[k])
        assert ((support[k]==4).sum(),(support[k]==3).sum())==(row.fit_S,row.fit_R)
        hi_all+=row.fit_S;lo_all+=row.fit_R;positions+=n
    return dict(dataset_id=u.dataset_id,unit_id=u.unit_id,mode=mode,n_input=n,n_signatures=num,n_native_set_cells=positions,n_fit=fit_n,
                fitted_high_across_sets=hi_all,fitted_low_across_sets=lo_all,max_independent_natural_spline_error=maxerr,
                raw_and_support_memberships_equal=True)

def matching(bname,ro):
    where=ROOT/"controls"/bname
    receipt=load(where/"bank_receipt.json");verify(receipt["files"])
    units=read(where/"mask_unit_order.csv").sort_values("bit_position")
    r=ro.set_index("unit_id")
    sets=load(where/"all_sets.json");attempts=read(where/"attempts.csv")
    realset=real();banned=set(realset["up"]+realset["down"]+list(outcomes()))
    G=read(where/"slot_mapping.csv.gz");seen=set();masks={}
    for q in units.itertuples():
        for g in (folder(r.loc[q.unit_id])/"genes.txt").read_text(encoding="utf-8-sig").splitlines():
            masks[g]=masks.get(g,0)|(1<<q.bit_position)
    assert len(sets)==receipt["generated"] and attempts.groupby("dataset_id").size().eq(199).all()
    gt=G.groupby(["set_id","arm"],sort=False)
    for obj in sets:
        pair=obj["up"]+obj["down"];assert len(set(pair))==500 and not set(pair)&banned
        assert not set(re.sub(r"\.\d+$","",g) for g in pair)&banned
        uniq=(tuple(sorted(obj["up"])),tuple(sorted(obj["down"])));assert uniq not in seen;seen.add(uniq)
        for arm in ("up","down"):
            rows=gt.get_group((obj["id"],arm));c=obj[arm];t=realset[arm]
            assert len(c)==len(t)==250 and list(rows.control_gene)==c and list(rows.template_gene)==t
            assert np.array_equal(rows.slot.to_numpy(),np.arange(1,251))
            assert all(masks.get(x,0)==masks.get(y,0)==v for x,y,v in zip(c,t,rows.coverage_mask))
    qa=read(where/"arm_quality.csv")
    calc=qa.SMD.abs().le(.10)&qa.KS.le(.12)&qa.unit_p95_abs_gap.le(np.where(qa.feature.eq("detection"),.03,.05))&qa.max_same_unit_mapped_count_difference.eq(0)
    assert (calc==qa.qualified).all()
    qc=qa.assign(independent=calc).groupby(["set_id","dataset_id"]).independent.all()
    for z in attempts.itertuples():
        assert bool(z.match_pass)==bool(z.generated and qc.get((z.set_id,z.dataset_id),False))
    return dict(bank=bname,n_generated=len(sets),n_gene_slots=len(G),platforms="|".join(receipt["studies"]),seed=receipt["seed"])

def aggregates(s,phase,ro,full,ds,loo):
    unit=read(TAB/(s+"_unit_controls.csv.gz"));d=ds[ds.dataset_id.eq(s)].copy();v=full[full.dataset_id.eq(s)].copy()
    assert len(v)==199 and len(unit)==199*len(ro) and len(d)==199*ro.donor_id.nunique()
    assert not unit.duplicated(["unit_id","set_id"]).any()
    assert unit.loc[~unit.match_pass,"effect"].isna().all()
    assert unit.loc[~unit.match_pass|~unit.input_present,"n_original_R"].isna().all()
    bnk=load(CHK/(s+"_bank.json"));assert set(v[v.match_pass].set_id)==set(bnk["accepted_ids"])
    paired=unit[unit.effect.notna()&unit.real_effect.notna()]
    dm=paired.groupby(["set_id","donor_id"]).agg(control=("effect","mean"),real=("real_effect","mean"),cs=("fit_S","sum"),cr=("fit_R","sum"),
             rs=("real_fit_S","sum"),rr=("real_fit_R","sum"),n=("unit_id","size"))
    sd=d.set_index(["set_id","donor_id"]).reindex(dm.index)
    assert len(dm)==d.control.notna().sum()
    for name,field in (("control","control"),("real","real_same"),("cs","control_same_S"),("cr","control_same_R"),("rs","real_same_S"),("rr","real_same_R"),("n","paired_units")):
        close(dm[name],sd[field])
    av=dm.groupby("set_id").agg(c=("control","mean"),r=("real","mean"),n=("control","size"))
    vs=v.set_index("set_id").reindex(av.index)
    close(av.c,vs.control_mean);close(av.r,vs.real_same_mean);close(av.n,vs.n_paired_donors)
    assert (v.n_paired_donors==0).equals(v.control_mean.isna())
    lo=loo[(loo.dataset_id==s)&(loo.target=="registered")]
    q=v[v.all_registered&v.match_pass];info=read(TAB/(phase+"_study_ranking.csv"))
    a=info[info.scope.eq("registered_full")&info.dataset_id.eq(s)].iloc[0]
    assert len(q)==a.m and int((q.control_mean>=q.real_same_mean).sum())==a.k
    if len(q):
        close([a.smoothed_upper,a.control_median,a.control_p025,a.control_p975],[(a.k+1)/(a.m+1),*np.quantile(q.control_mean,[.5,.025,.975])])
    for ll in lo.itertuples():
        mm=dm.reset_index();mm=mm[mm.donor_id!=ll.omitted_donor]
        if ll.denominator_rule=="fixed_full_control_bank":mm=mm[mm.set_id.isin(q.set_id)]
        sm=mm.groupby("set_id").agg(c=("control","mean"),r=("real","mean"),n=("control","size"))
        comparable=sm[sm.n.eq(ll.remaining_donors)]
        assert len(comparable)==ll.m and (comparable.c>=comparable.r).sum()==ll.k
    return a
def page(pdfloc):
    cmd=shutil.which("pdfinfo");assert cmd
    ans=subprocess.run([cmd,str(pdfloc)],capture_output=True,check=True)
    match=re.search(rb"Pages:\s+(\d+)",ans.stdout);assert match and int(match[1])==1,pdfloc
def main():
    dirs();freeze_check();dec=load(CHK/"expansion_decision.json");scopes=PRIMARY+(EXTRA if dec["expand"] else ());phases=["primary"]+(["extension"] if dec["expand"] else [])
    from bank_replay import main as check_generator
    check_generator()
    from database import queries,DB,QDIR
    queries()
    ro=pd.concat([roster(ph) for ph in phases],ignore_index=True)
    banks={"shared_primary"}|{load(CHK/(s+"_bank.json"))["selected_bank"] for s in scopes}
    bq=[matching(b,ro) for b in sorted(banks)]
    obs=ro[ro.input_present];ng=0
    for u in obs.itertuples():
        rx=load(CACHE/u.unit_id/"profile.json");verify(rx["source_files"]);verify(rx["files"])
        assert rx["max_164_error"]<1e-11;ng+=1
    audited=[];official=[];ind=[]
    for ph in phases:
        seal=load(CHK/(ph+"_pre_effect_seal.json"));verify(seal["files"])
        rr=load(CHK/(ph+"_real_replay.json"));assert rr["status"]=="PASS" and rr["max_abs_error"]<1e-12;verify(rr["files"])
        qa=read(CHK/(ph+"_official_fixtures.csv"));ia=read(CHK/(ph+"_independent_M1.csv"))
        nt=len(roster(ph).query("input_present"))
        assert len(qa)==len(ia)==3*nt and qa.n_native.eq(24).all() and qa.n_BCS_eligible.gt(0).all()
        assert qa.max_official_UCell_arm_difference.max()<1e-12 and qa.max_author_BCS_difference.max()<.0051
        assert ia.IDs_equal.all() and ia.abs_error.dropna().max()<1e-12
        official.extend(qa.to_dict("records"));ind.extend(ia.to_dict("records"))
        for u in roster(ph).itertuples():
            for mode in ("real","controls"):
                summary=native(u,mode)
                if summary:audited.append(summary)
        print("NATIVE_VALIDATED",ph,len(audited),flush=True)
    write(CHK/"native_membership_and_spline_audit.csv",audited)
    tested=[];traces=[]
    for phase in phases:
        full=read(TAB/(phase+"_study_by_control.csv"));ds=read(TAB/(phase+"_donor_by_control.csv.gz"));loo=read(TAB/(phase+"_leave_one_donor_out.csv"))
        for s in (PRIMARY if phase=="primary" else EXTRA):
            z=aggregates(s,phase,ro[ro.dataset_id.eq(s)],full,ds,loo)
            tested.append({"study":s,"m":int(z.m),"k":int(z.k),"match_pass":int(z.match_pass),"expand_qualified":bool(z.match_pass>=190 and z.m>=100 and z.smoothed_upper<=.05)})
            if s in PRIMARY:
                methods=full[full.dataset_id.eq(s)&full.match_pass&full.n_paired_donors.gt(0)].sort_values(["all_registered","set_id"],ascending=[False,True])
                sources=methods.head(1)
                if methods.all_registered.any():sources=pd.concat([sources,methods[~methods.all_registered].head(1)])
                for item in sources.itertuples():
                    a,d,uu=trace(s,item.set_id);key=f"trace_{s}_{item.set_id}"
                    write(CHK/(key+"_units.csv"),uu);write(CHK/(key+"_donors.csv"),d)
                    traces.append({"study":s,"set_id":item.set_id,"donors":int(item.n_paired_donors),"control":item.control_mean,"real":item.real_same_mean,
                                   "high":int(d.control_same_S.sum()),"low":int(d.control_same_R.sum()),"units_file":key+"_units.csv"})
    assert dec["expand"]==all(v["expand_qualified"] for v in tested if v["study"] in PRIMARY)
    fs=read(FIG/"study_points.csv");fd=read(FIG/"donor_points.csv");data=read(TAB/"primary_study_by_control.csv")
    for s in PRIMARY:
        t=fs[fs.dataset_id.eq(s)];assert len(t)==200
        assert len(fd[fd.dataset_id.eq(s)])==ro[ro.dataset_id.eq(s)].donor_id.nunique()
        a=t[t.kind=="control"].sort_values("set_id");b=data[data.dataset_id.eq(s)].sort_values("set_id")
        close(a.plotted_value,b.control_mean.where(b.all_registered&b.match_pass));close(a.real_same_mean,b.real_same_mean)
        close(t[t.kind.eq("real")].plotted_value.iloc[0],fd[fd.dataset_id.eq(s)].true_effect.mean())
    page(ROOT/"一页结论.pdf");page(FIG/"matched_grouping_signatures.pdf")
    ngc=sum(q["n_native_set_cells"] for q in audited if q["mode"]=="controls")
    nf=sum(q["n_fit"] for q in audited if q["mode"]=="controls")
    er=max(q["max_independent_natural_spline_error"] for q in audited)
    report={"time_beijing":now(),"status":"PASS","primary_gate":tested,"extension":dec["expand"],"banks":bq,"profiled_units":ng,
         "sampler_replay":load(CHK/"generator_replay.json")["comparisons"],
         "audited_native_cell_control_pairs":ngc,"control_unit_fits":nf,"max_spline_error_all_fits":er,
         "official_fixture_rows":len(official),"official_native_cell_signature_checks":int(sum(q["n_native"] for q in official)),
         "max_ungrouped_official_UCell_error":max(q["max_official_UCell_arm_difference"] for q in official),
         "max_author_BCS_error":max(q["max_author_BCS_difference"] for q in official),
         "independent_R_QA_rows":len(ind),"traces":traces}
    tech(report);checks=[]
    for path in [ROOT/"一页结论.md",ROOT/"README.md",ROOT/"技术核验与复跑.md",*MS.glob("*.md")]:
        links=re.findall(r"\[[^\]]+\]\(([^)\n]+)\)",path.read_text(encoding="utf-8"))
        for link in links:
            resolved=(path.parent/link).resolve()
            if "://" not in link and resolved!=CHK/"delivery_verification.json" and not resolved.is_file():raise AssertionError((path,link))
        checks.append({"document":rel(path),"resolved_links":len(links)})
    report["document_checks"]=checks
    artifacts=[]
    for base in (TAB,FIG,MS,ROOT/"scripts",QDIR):
        artifacts.extend(f for f in base.iterdir() if f.is_file())
    artifacts.extend([ROOT/x for x in ("一页结论.pdf","一页结论.md","README.md","技术核验与复跑.md","run.ps1","protocol.json")]+[DB])
    artifacts.extend(f for f in CHK.glob("*") if f.is_file() and f.name not in ("activity.jsonl","delivery_verification.json"))
    report["deliverables"]=[ack(f) for f in sorted(artifacts)]
    save(CHK/"delivery_verification.json",report)
    assert (CHK/"delivery_verification.json").is_file()
    event("delivery_verified","Verified all native labels, native M1 supports, independent spline coefficients, same-donor and same-unit rankings, actual trace examples, publication sources and one-page PDFs.")
    print("DELIVERY_VERIFIED",ngc,nf,er)

def tech(q):
    lines=[]
    for t in q["traces"]:
        lines.append(f"- {t['study']} 的 {t['set_id']} 在 {t['donors']} 位供者上可评。高/低 {t['high']:,}/{t['low']:,}，对照差 {t['control']:+.6f}，同人真实差 {t['real']:+.6f}。[培养物与原生分母](checks/{t['units_file']})")
    pubs="\n".join(lines);entry=(ROOT/"run.ps1").as_posix()
    text=f"""# 技术核验与复跑

2026-11-23。先冻结真实基准、抽取与模型，再保存匹配名单及选库决定，随后拟合对照效应。固定随机种子为 {SEED}，共用库和各平台独立库的种子保存在各自的 bank_receipt.json。已有 199 套读数基因对照使用固定原始分组，本次每个对照重做分组。[冻结方案](protocol.json) · [原文件 SHA-256](checks/plan.json) · [对照效应前的签名、代码、库校验](checks/primary_pre_effect_seal.json)

[输入登记册](inputs/roster.csv) 给出供者、培养物、平台、计数和细胞文件路径。每个已用培养物的 cache 子目录保存 feature_profiles.csv.gz、原始稀疏计数、逐核输入与基因/细胞轴的 SHA-256、读数复核和官方秩来源。缓存中秩差值的单位为半秩，与 UCell 2.8.0 平均并列秩一致。原始 UMI 与 164 基因读数按原生细胞顺序逐个核对。真实签名在 {q['profiled_units']} 份实际输入上复现。[真实逐单位核验](tables/primary_real_replay.csv) · [上轮原表](../r3_irinotecan_method_agreement_20261123/tables/unit_effects.csv)

冻结文本中使用了“每套独立种子”的表述。实际抽取代码为每个库设一个 PCG64 种子，在该随机流上依次产生 199 套，不同名单的起点可单独还原。复核时从头重建每个库，三库的逐套基因、逐位置可测情况、匹配统计和失败记录均逐一相符。每套开始时完整的生成器状态已经保存。[种子和连续抽样复核](checks/generator_replay.json) · [逐套随机状态](checks/replicate_random_states.csv.gz)

从原始连续分数独立重新取严格上下四分位，复核共 {q['audited_native_cell_control_pairs']:,} 个细胞或核与对照名单的组合。全部两法同高/同低成员和共同深度支持逐一相符。独立用自然三次样条的截断幂基，在各组的相同核上重算全部 {q['control_unit_fits']:,} 个合格对照模型及真实模型。与原 R M1 的最大绝对差为 {q['max_spline_error_all_fits']:.3g}。另外在每份培养物取 24 个均匀间隔的原生细胞或核，对真实及前两份合格对照直接调用 UCell 和作者 Beyondcell。共 {q['official_native_cell_signature_checks']:,} 个细胞与名单组合，UCell 单臂最大绝对误差 {q['max_ungrouped_official_UCell_error']:.3g}，Beyondcell 在项目可评分细胞中的最大误差 {q['max_author_BCS_error']:.3g}。[所有模型的原生身份与独立复算](checks/native_membership_and_spline_audit.csv) · [原软件评分核验](checks/primary_official_fixtures.csv) · [独立 R 复算](checks/primary_independent_M1.csv)

名单及匹配四个特征行按 study × set × arm × feature 留存于 controls 的相应库。逐套 500 个位置逐一对照原生基因轴，核对两臂互异、排除名录及准确的可测向量。两个独立平台库中相同的 C 编号指各平台各自的名单。逐单位表保留尾数、共同深度数、支持区间、可估状态、系数及受阻原因。未进入合格名单的行没有观测到的模型分母。数据库式回查直接在本任务表和原生字节记录上只读运行。

## 复跑

在本机 PowerShell 运行。Replay 从冻结输入进入，按培养物复用已核验的合法断点。Prepare 准备真实基准和候选库。Refit 强制从现存逐细胞分数重拟所有相关单位并检查成员身份。Report 重建图、稿件和核验记录，Verify 独立核验现有结果。

~~~powershell
& '{entry}' -Stage Replay
& '{entry}' -Stage Refit
& '{entry}' -Stage Verify
~~~

原生分数和组别位于 scores/controls/培养物。set_ids.txt 决定行，输入登记册中原稀疏矩阵的 cells.txt 决定列。ucell.bin 和 bcs.bin 为小端 float64。两法标签为 uint8，0 未评分、1 中间、2 阈值并列、3 低、4 高、5 不可分组。joint.bin 的 1/2 对应两法都低/都高。fits/controls/培养物/support.bin 的 1/2 是未通过门槛的深度范围内低/高，3/4 是实际入模低/高。真实签名在对应的 real 子目录。每个单元的 score.json 和 model.json 保存尺寸、口径和来源。

## 两条实际回查

任务内的 [SQLite 图源库](database/figure_sources.sqlite) 含每个已计划对照的供者、培养物、原分组、支持及实际入模分母。第一条 SQL 从同一培养物的真实与对照差重算研究排名，第二条从编号找回原生名单的字节起点，并可核对实际高低组。[研究内排名 SQL](queries/01_study_rank.sql) · [逐套分母 SQL](queries/02_trace_plotted_set.sql) · [排名的实际输出](checks/01_study_rank.csv) · [两项研究 C001 的实际输出](checks/02_trace_plotted_set.csv)

{pubs}

~~~powershell
& '{entry}' -Stage Query
& '{entry}' -Stage Trace -Study {q['traces'][0]['study']} -Set {q['traces'][0]['set_id']}
& '{entry}' -Stage Trace -Study {q['traces'][-1]['study']} -Set {q['traces'][-1]['set_id']}
~~~

[复跑入口](run.ps1) · [回查实现](scripts/trace.py) · [范围判定](checks/expansion_decision.json) · [交付及哈希核验记录](checks/delivery_verification.json)
"""
    (ROOT/"技术核验与复跑.md").write_text(text,encoding="utf-8")
if __name__=="__main__":main()
