"""One-page review copy of the versioned outcome and donor omission tables."""
from pathlib import Path
from context import ROOT,TAB,VERSION,read
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D

def export():
    bank=read(TAB/"bank_summary.csv").set_index("bank")
    donors=read(TAB/"donor_summary.csv").set_index(["bank","donor_id"])
    loo=read(TAB/"leave_one_donor.csv").query("denominator_rule=='fixed_full_nine'").set_index(["bank","omitted_donor"])
    ink="#223940"; muted="#4B636E"; gray="#D9E1E4"
    def fmt(x,n):return f"{x:+.{n}f}".replace("-","−")
    def text(y,value,size=10.2,weight="normal",color=ink):
        fig.text(.077,y,value,va="top",fontsize=size,weight=weight,color=color,linespacing=1.47)
    def table(box,headers,rows,widths,size=9.2):
        ax=fig.add_axes(box);ax.set_axis_off()
        t=ax.table(cellText=rows,colLabels=headers,colWidths=widths,cellLoc="center",bbox=(0,0,1,1))
        t.auto_set_font_size(False);t.set_fontsize(size)
        for (r,c),cell in t.get_celld().items():
            cell.set_edgecolor(gray);cell.set_linewidth(.5)
            cell.set_facecolor("#E8EFF0" if r==0 else "white")
            cell.get_text().set_color(ink)
    fig=plt.figure(figsize=(8.27,11.69))
    text(.944,"R3 补充检验    /    GSE294559",10.5,color="#195C78")
    text(.910,"两个逐供者匹配的对照库均为 0/199",19,"bold")
    text(.859,"9 位结直肠肿瘤 PDO 供者各贡献一份培养物，共 48,827 个核。真实签名的九人等权\n周期 RNA 差为 "+fmt(bank.loc["A","real_mean"],6)+"，同高组和同低组实入模 6,543 / 6,518 核。")
    rows=[]
    for k,row in bank.iterrows():
        rows.append([k,f"{int(row.rank_k)}/{int(row.rank_m)}",fmt(row.control_median,6),
                     f"{fmt(row.control_p025,6)} 至 {fmt(row.control_p975,6)}",fmt(row.control_max,6)])
    table([.077,.691,.846,.098],["库","达到 / 全九人合格","对照中位数","对照 2.5% 至 97.5% 分位","对照最大值"],
          rows,[.07,.21,.18,.35,.19])
    text(.671,"每套对照按同九人等权计算。差值为经 M1 调整的同高减同低，单位为平均 log1p(CP10k)。",8.6,color=muted)
    text(.626,"逐位留出后，余下八人的真实均值仍超过两库的全部对照",12.5,"bold")
    rows=[]
    for i in range(1,10):
        who=f"P{i:03d}";d="GSE294559::"+who
        a=loo.loc[("A",d)];bb=loo.loc[("B",d)]
        rows.append([who,fmt(a.real_remaining,5),fmt(a.control_max,5),
                    f"{int(a.rank_k)}/{int(a.rank_m)}",fmt(bb.control_max,5),f"{int(bb.rank_k)}/{int(bb.rank_m)}"])
    table([.077,.324,.846,.267],["留出的供者","八人真实均值","A 最大值","A 达到 / 合格","B 最大值","B 达到 / 合格"],
          rows,[.16,.20,.15,.18,.15,.16],8.95)
    p=donors.loc[("A","GSE294559::P005")];q=donors.loc[("B","GSE294559::P005")]
    p7=donors.loc[("A","GSE294559::P007")]
    text(.300,"供者例外",12.1,"bold")
    text(.269,f"P005 的真实差为 {fmt(p.real_effect,6)}（893 / 744 核），A、B 分别有 {int(p.rank_k)}/199、{int(q.rank_k)}/199 套达到该值。\nP007 的真实差为 {fmt(p7.real_effect,6)}（896 / 816 核），两库均为 0/199。其下调臂检出率的中位差\n由原库的 −3.27 个百分点缩至 A 的 −0.73、B 的 −0.71 个百分点。",9.9)
    fig.add_artist(Line2D([.077,.923],[.186,.186],color=gray,lw=.9,transform=fig.transFigure))
    text(.169,"图 1B 保留原版结直肠 0/170 与 Krieger 胰腺 0/191。图注写明原匹配变量，正文另引\n本次结直肠补图（候选 R3-S6）。两库共享同一批供者。结局为周期 RNA 的表达差。",10)
    text(.065,VERSION+"     ·     2026-11-24     ·     研究内探索性比较",8.5,color=muted)
    fig.savefig(ROOT/"一页结论.pdf")
    plt.close(fig)
