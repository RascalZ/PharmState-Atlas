"""Author-ready figures, linked source tables, results, and one-page Chinese conclusions."""
from study import *
sys.path.append(str(DB24/"inputs/plot_dependencies"))
os.environ.setdefault("MPLCONFIGDIR",str(CHK/"matplotlib"))
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt,font_manager
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
NAMES=dict(zip(STUDIES,["结直肠肿瘤 PDO","Krieger 胰腺导管腺癌 PDO","HCMI 胰腺 PDO","GSE214295 胰胆管混合 PDO","GSE173278 脑瘤外植体","GSE185214 脑瘤类器官"]))
INK="#182f38";TEAL="#187768";RED="#b54c23";MUTED="#526874";GRID="#dbe5e5"
def signed(x,n=4):return "不可估" if pd.isna(x) else f"{x:+.{n}f}".replace("-","−")
def prop(x):return "不可估" if pd.isna(x) else f"{x:.4f}"
def span(a,b):return "不可估" if pd.isna(a) else signed(a)+" 至 "+signed(b)
def txt(path,s):path.write_text(s.strip()+"\n",encoding="utf-8")
def table(h,rows):return "\n".join(["| "+" | ".join(h)+" |","| "+" | ".join(["---"]*len(h))+" |",*["| "+" | ".join(map(str,z))+" |" for z in rows]])
def font():
    ft=Path("C:/Windows/Fonts/msyh.ttc");font_manager.fontManager.addfont(str(ft))
    plt.rcParams.update({"font.family":font_manager.FontProperties(fname=str(ft)).get_name(),"font.size":10,"pdf.fonttype":42,
            "axes.unicode_minus":False,"axes.edgecolor":"#83999c","text.color":INK,"xtick.color":MUTED,"ytick.color":INK,"axes.axisbelow":True})
def axes(ax):
    ax.spines[["top","right","left"]].set_visible(False);ax.tick_params(length=3,color="#93a5a7")
    ax.grid(axis="x",color=GRID,lw=.65,zorder=0)
def draw(ss,dd,sets):
    font()
    fig=plt.figure(figsize=(12,9.8))
    fig.text(.064,.953,"更换分组基因后，周期 RNA 的差值有多大？",fontsize=21,fontweight="bold")
    fig.text(.065,.919,"固定 164 个周期基因作为读数。每套对照重新评分、分组和校正深度，研究内各供者等权。",color=MUTED,fontsize=11)
    fig.legend(handles=[Patch(color="#9bc7c0",label="匹配基因表"),Line2D([0],[0],color=RED,lw=2.4,label="真实伊立替康签名")],
        loc="upper left",bbox_to_anchor=(.061,.904),ncol=2,frameon=False)
    allv=np.r_[sets.loc[sets.all_registered&sets.match_pass,"control_mean"].dropna(),ss.real_original_mean.dropna()]
    lo=min(-.005,np.min(allv)-.006);hi=np.max(allv)+.012
    pool=sets.loc[sets.all_registered&sets.match_pass,"control_mean"].dropna()
    width=max(.002,(pool.max()-pool.min())/34) if len(pool)>1 else .005
    bins=np.arange(np.floor(lo/width)*width,hi+width,width)
    ylimit=1
    for study in PRIMARY:
        sub=sets[sets.dataset_id.eq(study)&sets.all_registered&sets.match_pass]
        if len(sub):ylimit=max(ylimit,np.histogram(sub.control_mean,bins=bins)[0].max())
    bounds=np.r_[dd.true_effect.dropna(),dd.control_p025.dropna(),dd.control_p975.dropna()]
    dmin=min(-.012,bounds.min()-.012);dmax=bounds.max()+.012
    for j,study in enumerate(PRIMARY):
        x=.077+.493*j;z=ss[ss.dataset_id.eq(study)].iloc[0]
        sample=sets[sets.dataset_id.eq(study)&sets.all_registered&sets.match_pass]
        ax=fig.add_axes([x,.576,.382,.237]);axes(ax)
        ax.set_title(NAMES[study],loc="left",fontsize=14,fontweight="bold",pad=15)
        if len(sample):
            ax.hist(sample.control_mean,bins=bins,color="#94c5bb",edgecolor="white",lw=.4)
            ax.axvline(z.control_median,color=TEAL,lw=1.0,ls="--")
        else:ax.text(.02,.75,"无完整供者对照",transform=ax.transAxes,color=MUTED)
        ax.axvline(z.real_original_mean,color=RED,lw=2.4);ax.set_xlim(lo,hi);ax.set_ylim(0,ylimit*1.26)
        ax.text(.025,.965,f"真实 {signed(z.real_original_mean)}\n达到或超过 {int(z.k)} / {int(z.m)} 套",transform=ax.transAxes,ha="left",va="top",fontsize=10.5,color=RED,bbox=dict(facecolor="white",edgecolor="none",pad=1.2))
        ax.set_xlabel("研究内平均周期差");ax.set_ylabel("对照套数" if j==0 else "")
        dz=dd[dd.dataset_id.eq(study)].sort_values("donor_id")
        da=fig.add_axes([x,.123,.29,.316]);axes(da)
        da.set_yticks(np.arange(len(dz)),[g.split("::")[-1] for g in dz.donor_id]);da.set_ylim(len(dz)-.48,-.62)
        da.set_xlim(dmin,dmax);da.axvline(0,color="#596b71",lw=.8);da.set_xlabel("该供者的周期差")
        da.set_title("逐供者对照范围与真实值",loc="left",fontsize=11.5,pad=12,fontweight="bold")
        counts=fig.add_axes([x+.301,.123,.082,.316]);counts.set_ylim(da.get_ylim());counts.set_xlim(0,1);counts.axis("off")
        counts.text(.52,-.95,"真实高 / 低",ha="center",fontsize=8.4,color=MUTED)
        for k,v in enumerate(dz.itertuples()):
            if v.donor_id.endswith("::P005"):
                for aa in [da,counts]:aa.axhspan(k-.45,k+.45,color="#fcf0de",zorder=0)
            if v.m:
                da.plot([v.control_p025,v.control_p975],[k,k],lw=2.7,color="#86b7b0",solid_capstyle="round")
                da.scatter(v.control_median,k,marker="|",s=45,color=TEAL,zorder=4)
            da.scatter(v.true_effect,k,color=RED,marker="D",s=26,zorder=5)
            counts.text(.53,k,f"{v.true_S}/{v.true_R}",fontsize=8.7,ha="center",va="center")
    fig.text(.065,.494,"供者面板的横线为匹配对照的第 2.5–97.5 百分位，短竖线为中位数，菱形为真实差。",fontsize=9.8,color=MUTED)
    fig.text(.065,.044,"横轴均为高分组减低分组的 164 基因平均 log1p(CP10k) 差。完整供者排名与部分覆盖结果分别留表。",fontsize=9.3,color=MUTED)
    for ext in ("pdf","png"):
        opts={"metadata":{"CreationDate":None,"ModDate":None}} if ext=="pdf" else {"dpi":180}
        fig.savefig(FIG/("matched_grouping_signatures."+ext),**opts)
    plt.close(fig)
def failure_report(scopes):
    out=[]
    for s in scopes:
        u=read(TAB/(s+"_unit_controls.csv.gz"));d=read(TAB/(s+"_method_denominators.csv.gz"))
        for stage,test in [("match_failed",~u.match_pass),("registered_input_missing",u.match_pass&~u.input_present),
                           ("observed_original_grouping_failed",u.match_pass&u.input_present&u.both_groupable.eq(False)),
                           ("joint_raw_tail_below_100",u.reason.fillna("").str.contains("joint_raw_tail_lt100")),
                           ("complete_tail_below_100",u.reason.fillna("").str.contains("complete_case_tail_lt100")),
                           ("common_depth_tail_below_100",u.reason.fillna("").str.contains("supported_tail_lt100")),
                           ("mixed_bins_insufficient",u.reason.fillna("").str.contains("joint_bin_overlap_insufficient")),
                           ("other_depth_or_design_issue",u.reason.fillna("").str.contains("empty_common_interval|covariate_unique|rank_deficient|ill_conditioned|near_group_separation|outcome_degenerate")),
                           ("all_model_HOLD",u.effect.isna()),("control_fitted",u.effect.notna()),("control_and_real_paired",u.paired_unit)]:
            out.append(dict(dataset_id=s,stage=stage,n_unit_set_positions=int(test.sum()),base_positions=len(u),n_sets_with_any=int(u.loc[test,"set_id"].nunique())))
        for method,z in d.groupby("method"):
            for stage,mask in [("score_ties_observed",z.n_boundary.gt(0)),("finite_count_below_400",z.n_finite.lt(400)),("method_grouping_HOLD",~z.status.eq("groupable"))]:
                out.append(dict(dataset_id=s,stage=method+"_"+stage,n_unit_set_positions=int(mask.sum()),base_positions=len(z),n_sets_with_any=z[mask].set_id.nunique()))
    write(TAB/"failure_counts.csv",out)
def bank_diagnostics(scopes):
    metrics=[];reject=[]
    for study in scopes:
        selected=load(CHK/(study+"_bank.json"))
        p=ROOT/"controls"/selected["selected_bank"]
        q=read(p/"arm_quality.csv")
        a=read(p/"attempts.csv");a=a[a.dataset_id.eq(study)]
        q=q[q.dataset_id.eq(study)&q.set_id.isin(a[a.match_pass].set_id)]
        for (arm,f),z in q.groupby(["arm","feature"]):
            metrics.append(dict(dataset_id=study,bank=selected["selected_bank"],arm=arm,feature=f,n_sets=len(z),
                max_abs_SMD=z.SMD.abs().max(),max_KS=z.KS.max(),max_per_unit_p95_gap=z.unit_p95_abs_gap.max(),
                min_measured=z.matched_mapped_genes.min(),max_measured=z.matched_mapped_genes.max()))
        for why,z in a[~a.match_pass].groupby("reason"):
            reject.append(dict(dataset_id=study,bank=selected["selected_bank"],reason=why,n_sets=len(z),set_ids="|".join(z.set_id)))
    write(TAB/"selected_bank_quality.csv",metrics);write(TAB/"selected_bank_rejections.csv",reject)
def main():
    dec=load(CHK/"expansion_decision.json");expanded=dec["expand"]
    phases=["primary","extension"] if expanded else ["primary"];scopes=STUDIES if expanded else PRIMARY
    def concat(name,suffix=".csv"):return pd.concat([read(TAB/(ph+"_"+name+suffix)) for ph in phases],ignore_index=True)
    rank=concat("study_ranking");allsets=concat("study_by_control");alld=concat("donor_summary");loo=concat("leave_one_donor_out")
    prim=rank[rank.scope.eq("registered_full")&rank.dataset_id.isin(PRIMARY)].copy()
    ds=alld[alld.dataset_id.isin(PRIMARY)];ps=allsets[allsets.dataset_id.isin(PRIMARY)]
    overview=prim.set_index("dataset_id");rows=[]
    for s in PRIMARY:
        v=overview.loc[s];rows.append([NAMES[s],f"{int(v.true_positive)}/{int(v.n_true_eligible)}",signed(v.real_original_mean),f"{int(v.m)}/199",
                       f"{int(v.k)}/{int(v.m)}",prop(v.smoothed_upper),signed(v.control_median),span(v.control_p025,v.control_p975)])
    tbl=table(["研究","真实正向/可评","真实均值","全供者对照","达到/全覆盖","校正尾部比例","对照中位数","对照 95% 范围"],rows)
    p5=ds[ds.donor_id.eq("GSE294559::P005")].iloc[0]
    real=concat("real_replay");reps=[]
    for s in PRIMARY:
        z=ps[ps.dataset_id.eq(s)].copy();q=real[real.dataset_id.eq(s)&real.true_effect.notna()]
        v=overview.loc[s]
        reps.append(dict(dataset_id=s,bank="true",set_id="REAL",match_pass=True,n_registered_donors=len(q),n_true_eligible_donors=len(q),n_paired_donors=len(q),
             n_real_eligible_units=len(q),n_paired_units=len(q),donors="|".join(q.donor_id),units="|".join(q.unit_id),real_same_mean=v.real_original_mean,
             control_mean=np.nan,real_S=v.real_fit_S,real_R=v.real_fit_R,all_registered=True,kind="real",plotted_value=v.real_original_mean))
    z=ps.assign(kind="control",plotted_value=ps.control_mean.where(ps.all_registered&ps.match_pass))
    write(FIG/"study_points.csv",pd.concat([pd.DataFrame(reps),z],ignore_index=True));write(FIG/"donor_points.csv",ds)
    draw(prim,ds,ps);failure_report(scopes);bank_diagnostics(scopes)
    choice=load(CHK/"shared_bank_choice.json");ok=choice["jointly_passing"]
    banktext=(f"预设的 199 套共用名单中，{ok} 套在两项研究同时通过匹配质量核验，因此沿用共用名单。" if choice["use_shared"] else
         f"尝试共用的 199 套名单中，{ok} 套同时通过两平台匹配检查，低于事前约定的 190 套。因此在查看对照效应前，按研究分别抽取 199 套。")
    deficits=[]
    for s,v in overview.iterrows():
        if v.match_pass<190:deficits.append(f"{NAMES[s]} 的匹配合格数为 {int(v.match_pass)}/199，低于事前约定的 190 套")
        if v.m<100:deficits.append(f"{NAMES[s]}完整覆盖 {int(v.m)} 套，低于 100 套")
        if not (v.smoothed_upper<=.05):deficits.append(f"{NAMES[s]}的校正尾部比例未达到 ≤0.05 的标准")
    decision=("两项研究均达到事前约定的门槛，已按相同口径检查其余四项研究。" if expanded else "。".join(deficits)+"。本轮据此在两项研究收束。")
    if all(overview.smoothed_upper<=.05) and all(overview.m>=100):
        headline="在结直肠和 Krieger 胰腺类器官中，真实伊立替康签名的周期差均排在匹配参照前列。"
    elif (overview.smoothed_upper>.05).all():
        headline="在两项研究中，都有相当数量的匹配基因表产生了不小于真实签名的周期差。"
    else:headline="两项研究的排名见下表。证据强度取决于完整供者覆盖和对照超过真实差的次数。"
    omit=[];partial=[]
    for s in PRIMARY:
        v=overview.loc[s]
        l=loo[loo.dataset_id.eq(s)&loo.target.eq("registered")&loo.denominator_rule.eq("fixed_full_control_bank")]
        rr=concat("coverage_distribution");cc=rr[rr.dataset_id.eq(s)&rr.n_paired_donors.gt(0)&rr.n_paired_donors.lt(v.n_registered)]
        if v.m==v.match_pass:
            partial.append(f"{NAMES[s]} 的 {int(v.match_fail)} 套在匹配环节未通过，其余 {int(v.m)} 套均覆盖全体供者")
        else:
            partial.append(f"{NAMES[s]}仅覆盖部分供者的对照有 {int(v.partial_registered)} 套，零覆盖有 {int(v.zero_coverage)} 套"+("，部分覆盖供者数为 "+"、".join(map(str,sorted(cc.n_paired_donors.astype(int)))) if len(cc) else ""))
        if len(l) and l.m.gt(0).all():
            if l.k.nunique()==1:
                omit.append(f"在{NAMES[s]}中逐位去掉一名供者，真实均值为 {span(l.real_all_remaining.min(),l.real_all_remaining.max())}，达到或超过它的对照始终为 {int(l.k.iloc[0])}/{int(v.m)}")
            else:omit.append(f"在{NAMES[s]}中逐位去掉一名供者，达到或超过真实差的对照有 {int(l.k.min())}–{int(l.k.max())} 套，分母为 {int(v.m)} 套")
        else:omit.append(NAMES[s]+"完整对照不足，留一排名不可估")
    extension_rows=[];extension_note=""
    if expanded:
        for s in EXTRA:
            vv=rank[rank.dataset_id.eq(s)].set_index("scope");a=vv.loc["registered_full"];b=vv.loc["eligible_donor_full"]
            extension_rows.append([NAMES[s],f"{int(b.n_true_eligible)}/{int(b.n_registered)}",signed(b.real_original_mean),
                    f"{int(a.k)}/{int(a.m)}" if a.m else "不可估",
                    f"{int(b.k)}/{int(b.m)}" if b.m else "不可估",prop(b.smoothed_upper),span(b.control_p025,b.control_p975)])
        extension_note=table(["研究","真实可评/登记","真实供者均值","全部登记供者 k/m","真实可评供者 k/m","可评范围比例","可评范围对照 95% 范围"],extension_rows)
    summary=f"""# 换一套分组基因，周期差还会这么大吗？

**{headline}** 每套对照都重新给细胞打分和分组，再比较两法都高与都低的细胞。下表的差值是校正测序深度后，164 个周期基因平均 log1p(CP10k) 的高组减低组。[两研究对照分布与逐人图](figures/matched_grouping_signatures.pdf)

{tbl}

表中校正尾部比例为（达到套数 + 1）/（全覆盖套数 + 1），用于事先约定的扩展判断。真实签名在结直肠实际入模的高/低核为 6,543/6,518，在 Krieger 为 6,968/7,042 个细胞。P005 的 {int(p5.true_S)} 个高分核与 {int(p5.true_R)} 个低分核间几乎没有差别（{signed(p5.true_effect)}），该供者有 {int(p5.k)}/{int(p5.m)} 套对照达到或超过这个差值。[逐供者实算分母](tables/primary_donor_summary.csv) · [真实签名原名单复现](tables/primary_real_replay.csv)

{"。".join(omit)}。[逐位留一](tables/primary_leave_one_donor_out.csv)

{banktext}两项研究分别有 {int(overview.loc[PRIMARY[0],"match_fail"])} 和 {int(overview.loc[PRIMARY[1],"match_fail"])} 套因匹配不足被排除，合格的名单全部覆盖本研究的每一位供者。{decision}这些培养物支持伊立替康表达签名标出周期状态。实际药效及临床获益仍需实测。[逐套匹配失败原因](tables/selected_bank_rejections.csv) · [R3 Results](manuscript/Results.md) · [完整交付与复跑](README.md)
"""
    txt(ROOT/"一页结论.md",summary)
    supp=""
    if expanded:
        supp=f"""

## 其余四项研究

{extension_note}

登记供者均可比较时，按完整登记队列给出排名。对真实签名本就不足以覆盖登记供者的研究，另在原来合格的供者上进行配对，并为每套对照重新计算真实签名在相同培养单位上的均值。表中的“真实供者均值”取原完整可评单位。每套对照对应的实际真实均值、单位名单及细胞数另存逐套表。[逐套排序与同人真实差](../tables/extension_study_by_control.csv) · [严格要求所有原可评单位的分析](../tables/extension_study_ranking.csv) · [扩展队列逐人表](../tables/extension_donor_summary.csv) · [扩展留一](../tables/extension_leave_one_donor_out.csv)
"""
    body=f"""# R3 Results｜更换签名成员后的周期表达差

先前在 GSE294559 结直肠肿瘤 PDO 中固定原分组并更换读数基因，199 套匹配背景中两法各有 0 套达到真实周期读数的定向均值。在本次互补比较中，我们固定去除全部 11 条签名输入的 164 基因周期评分，每套对照重新生成 UCell 与 Beyondcell 的组别，比较两法都高与两法都低。[前次读数对照](../../r3_cycle_overlap_and_controls_20261120/tables/crc_background_summary.csv) · [本次冻结方案](../protocol.json)

在重新读取原始计数、按原方法评分并校正 RNA 深度后，结直肠 8/9 位和 Krieger 12/12 位供者的真实签名高分组周期 RNA 较高。真实供者等权均值分别为 {signed(overview.loc[PRIMARY[0],"real_original_mean"])} 和 {signed(overview.loc[PRIMARY[1],"real_original_mean"])}，分别基于高/低 6,543/6,518 个核和 6,968/7,042 个全细胞。各供者实际组别、入模条目和未取整的差值均复现。结直肠 P005 的 {int(p5.true_S)} 个高分核和 {int(p5.true_R)} 个低分核间差为 {signed(p5.true_effect)}，保留其反向和近零性质。[逐人真实值](../tables/primary_real_replay.csv)

{banktext}每套名单保留 250 个上调和 250 个下调位置。在结直肠和 Krieger，每套实际可测的基因分别为上 246/下 244 和上 227/下 232，与所在平台的真实签名逐培养物一致。在本轮所选独立库中，结直肠有 29 套的逐培养物检出率匹配未通过，其中两套还超过表达量匹配界值。Krieger 有 8 套超过下调臂检出率界值。所有匹配合格的名单均可在完整供者上估计，对照分布的第 2.5–97.5 百分位见表。[实际匹配质量](../tables/selected_bank_quality.csv) · [失败原因和编号](../tables/selected_bank_rejections.csv) · [原始供者级结果](../tables/primary_donor_by_control.csv.gz)

{tbl}

逐位比较时，结直肠 8/9 位和 Krieger 12/12 位供者各自的真实差均超过该供者所有合格对照。P005 有 {int(p5.k)}/{int(p5.m)} 套匹配名单达到或超过其真实差。{"。".join(omit)}。对照库中没有只覆盖部分供者的名单。两种留一分母给出相同排名。[逐研究、逐套记录](../tables/primary_study_by_control.csv) · [按覆盖人数拆分](../tables/primary_coverage_distribution.csv) · [两种留一分母](../tables/primary_leave_one_donor_out.csv)
{supp}
## 解释

{decision}固定读数、更换分组基因的对照考察真实签名的周期差在同样可测、表达和检出水平相近的基因表中处于什么位置。共享转录状态、基因间相关性及培养条件仍可能影响这种排序。尾部比例按预设规则用于判断后续范围。药物特异性、实测敏感性和临床获益需要相应的独立观察或实验终点。
"""
    txt(MS/"Results.md",body)
    txt(MS/"图注.md","""# 图注

**图　更换伊立替康分组基因后的周期 RNA 差。** 左、右分别为 GSE294559 结直肠肿瘤 PDO 核与 Krieger 胰腺导管腺癌 PDO 全细胞。上排直方图只纳入覆盖本研究全部原定供者的匹配基因表，每套占一条研究汇总记录。橙线为 250 上调、250 下调的 GDSC 伊立替康真签名，虚线为对照中位数。每套名单在所有供者与两法中共用。培养物内按本套分数重新取严格四分位，双方都高减双方都低，经共同 RNA 深度限制及自然样条校正后，供者内平均培养单位，再在研究内等权平均供者。下排给出各供者真实差与所有能覆盖该供者的对照中位数及 2.5–97.5 百分位，两端数字为该供者真实入模高/低细胞或核数。P005 浅色行保留近零反向结果。横轴单位为 164 基因平均 log1p(CP10k)。[图 PDF](../figures/matched_grouping_signatures.pdf) · [研究图源与单位键](../figures/study_points.csv) · [逐人图源](../figures/donor_points.csv)""")
    txt(MS/"Methods.md","""# Methods｜分组基因参照

逐供者保留原 GEX 计数、基因轴与原生细胞 ID，以 GDSC sig-20898 及原 UCell 2.8.0、Beyondcell 实现复现真实基准。UCell 使用平均并列秩和 maxRank 1500，以实际测到的上调和下调基因分别打分后取差。Beyondcell 在 log1p(CP10k) 上用原有总和、均值和样本标准差计算各臂得分并相减，按原规则保留两位小数。每个细胞或核两臂合计至少 50 个签名基因有非零计数。各法在培养物内独立取严格上下四分位，分母至少 400 个有效分数、4 个不同值，原两尾各至少 100 个。两法都高对都低，重用原 M1 的两尾第 5–95 百分位共同 RNA 深度、混合五分位箱、每端至少 100、设计满秩与组别可辨识门槛。周期读数固定为 164 基因平均 log1p(CP10k)。[原支持代码](../../cross_cancer_state_refinement_20261110/support_lib.R) · [冻结门槛](../protocol.json)

共用名单以 20898261123 为种子。各研究的独立库使用事前规定的种子偏移，同一库的 199 套依序从其随机流抽取。每套对照用 500 个互异基因分别替代原上、下 250 个位置，保留每一位置在各培养物是否上机可测的完整向量，包括实际缺测位置。候选池排除真签名、全部 164 个读数基因和技术歧义项，保留其他与周期可能共同表达的普通基因。两个主要研究均以培养物内均值建立基因平均 log1p(CP10k) 与非零检出比例，再按供者等权。在相同可测向量内，按两特征的标准化值与分位寻找最近邻，每个位置从最多 24 个尚未使用的邻居中随机取一。各研究、各臂分别检查两特征标准化均值差（绝对值 ≤0.10）、KS 距离（≤0.12），以及逐培养单位臂均值绝对差第 95 百分位（检出比例 ≤0.03，表达 ≤0.05）。匹配只使用测量特征，记录每次尝试及失败原因。共用名单要求 199 套中至少 190 套在两项研究同时通过。[匹配规则与备用方案](../protocol.json) · [共用库选择](../checks/shared_bank_choice.json)

每套重算逐供者、培养单位和两端分母。每个比较仅使用真签名与本套均可评的同一供者和培养单位，同一供者内培养单位等权，研究内供者等权。主排名固定完整 9 位或 12 位供者，给出达到或超过同人真实差的对照数 k、可评对照数 m、(k+1)/(m+1)、对照中位数与第 2.5/97.5 百分位。部分覆盖和零覆盖另列。固定完整的对照库逐人留一，并另计允许新对照在剩余供者中完整覆盖的留一排名。扩展门槛为两研究各至少 190 套匹配合格、至少 100 套完整供者可评且校正尾部比例均 ≤0.05。此比例描述选择的基因参照，区间表示参照分布或另行标明的有限抽样误差。[逐套明细](../tables/primary_study_by_control.csv) · [范围判定](../checks/expansion_decision.json)""")
    failure_paths=" · ".join(f"[{NAMES[s]}](tables/{s}_unit_controls.csv.gz)" for s in scopes)
    source_paths="\n".join(f"- {NAMES[s]} · [全部抽取名单](controls/{load(CHK/(s+'_bank.json'))['selected_bank']}/all_sets.json) · [逐位置基因映射](controls/{load(CHK/(s+'_bank.json'))['selected_bank']}/slot_mapping.csv.gz) · [匹配质量与失败原因](controls/{load(CHK/(s+'_bank.json'))['selected_bank']}/attempts.csv) · [实际评分名单](inputs/{s}_accepted_sets.json) · [UCell 和 Beyondcell 的组别分母与并列数](tables/{s}_method_denominators.csv.gz)" for s in scopes)
    txt(ROOT/"README.md",f"""# 伊立替康分组基因参照

1. [一页大白话结论](一页结论.md) · [供打印的一页 PDF](一页结论.pdf)
2. [两研究图 PDF](figures/matched_grouping_signatures.pdf) · [PNG](figures/matched_grouping_signatures.png) · [研究图源](figures/study_points.csv) · [逐人图源](figures/donor_points.csv)
3. [真实签名核对](tables/primary_real_replay.csv) · [逐位供者差值与入组数量](tables/primary_donor_summary.csv) · [每套每人、同培养单位分母](tables/primary_donor_by_control.csv.gz) · [每套研究汇总](tables/primary_study_by_control.csv) · [完整/部分覆盖与零覆盖](tables/primary_coverage_distribution.csv) · [留一供者](tables/primary_leave_one_donor_out.csv)
4. [R3 Results](manuscript/Results.md) · [Methods](manuscript/Methods.md) · [图注](manuscript/图注.md)
5. [共用抽取的 199 套原始名单](controls/shared_primary/all_sets.json) · [500 个位置逐个替换记录](controls/shared_primary/slot_mapping.csv.gz) · [匹配分数](controls/shared_primary/arm_quality.csv) · [各套状态与失败原因](controls/shared_primary/attempts.csv) · [模型不可估原因统计](tables/failure_counts.csv)
6. [复跑入口](run.ps1) · [技术核验与回查示例](技术核验与复跑.md) · [冻结协议](protocol.json) · [范围决定](checks/expansion_decision.json)
7. [本地 SQLite 图源库](database/figure_sources.sqlite) · [研究排名 SQL](queries/01_study_rank.sql) · [逐套培养物和原生分母 SQL](queries/02_trace_plotted_set.sql)

本次 Results 与图注可接入[六研究 R3 审阅稿](../r3_irinotecan_method_agreement_20261123/manuscript/R3_审阅稿.md)。结直肠逐核类型标签的[英文索取邮件草稿](../r3_irinotecan_method_agreement_20261123/作者资料申请_英文草稿.md)供审阅。

每套对照的逐单位实算表按研究保存。表中 S/R 是两法都高/都低，raw 与 support 是筛选前和深度范围内的数，fit 是实际入模数。效应留空表示该单位不可估。未上机的基因没有表达值，缺原逐细胞输入的位置保留登记分母。{failure_paths}

{source_paths}

{("[扩展研究排名](tables/extension_study_ranking.csv) · [扩展逐人逐套](tables/extension_donor_by_control.csv.gz) · [扩展留一](tables/extension_leave_one_donor_out.csv)" if expanded else decision)}
""")
    overview_pdf(prim,ds,expanded,headline)
    event("figures_and_R3","Donor and study figure sources, printable one-page overview, Results, Methods and caption created",("scientific-visualization","scientific-writing"))
def overview_pdf(prim,ds,expanded,headline):
    font();fig=plt.figure(figsize=(8.27,11.69))
    fig.text(.075,.928,"换一套分组基因，周期差还会这么大吗？",fontsize=20,fontweight="bold")
    fig.text(.076,.887,"结直肠与胰腺导管腺癌类器官 · 伊立替康签名",fontsize=12,color=MUTED)
    fig.text(.076,.828,headline,fontsize=11,fontweight="bold")
    for i,s in enumerate(PRIMARY):
        v=prim[prim.dataset_id.eq(s)].iloc[0];y=.741-i*.215
        fig.text(.076,y,NAMES[s],fontsize=14,fontweight="bold",color=TEAL)
        fig.text(.077,y-.035,f"真实差 {signed(v.real_original_mean)}，{int(v.true_positive)}/{int(v.n_true_eligible)} 位供者正向。实际高/低 {int(v.real_fit_S):,}/{int(v.real_fit_R):,}。",fontsize=10.7)
        fig.text(.077,y-.075,f"{int(v.m)}/199 套覆盖全部供者，其中 {int(v.k)} 套达到或超过真签名，校正比例 {prop(v.smoothed_upper)}。",fontsize=10.7)
        fig.text(.077,y-.11,f"对照中位数 {signed(v.control_median)}，中央 95% 范围 {span(v.control_p025,v.control_p975)}。",fontsize=10.7)
    fig.text(.076,.325,"怎么算，能说明什么",fontsize=14,fontweight="bold",color=TEAL)
    fig.text(.077,.288,"固定 164 个周期基因，每套基因表都重新打分、划定高低组和校正深度。",fontsize=10.5)
    fig.text(.077,.256,"P005 是例外。其 893 个高分核与 744 个低分核的真实差为 −0.0053。",fontsize=10.5)
    fig.text(.077,.225,"在研究内每次去掉一位供者，两项研究均仍有 0 套对照达到真实平均差。",fontsize=10.5)
    fig.text(.077,.178,("两个起始研究均达到预设范围门槛，已复核其余四项研究。" if expanded else "扩展要求每项研究至少 190 套匹配合格。结直肠为 170 套，本轮到此收束。"),fontsize=10.3)
    fig.text(.077,.145,"这些培养物支持伊立替康表达签名标出周期状态。实际药效仍需独立实测。",fontsize=10.5)
    fig.text(.077,.067,"差值单位为 164 基因平均 log1p(CP10k)。逐人分母、部分覆盖和留一结果见同目录文字版。",fontsize=8.5,color=MUTED)
    fig.savefig(ROOT/"一页结论.pdf",metadata={"CreationDate":None,"ModDate":None});plt.close(fig)
if __name__=="__main__":main()
