"""Draw Figure 6 using browser captures and the Atlas' read-only data endpoints."""
import csv
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.ticker import FixedLocator, FormatStrFormatter
from PIL import Image

TASK = Path(__file__).resolve().parents[1]
OUT = TASK / "figures"
BASE = "http://127.0.0.1:4177"


def api(route):
    with urlopen(BASE+route, timeout=20) as handle:
        return json.load(handle)


def write_table(path, data):
    with path.open("w",encoding="utf-8-sig",newline="") as handle:
        writer=csv.DictWriter(handle,fieldnames=list(data[0]))
        writer.writeheader()
        writer.writerows(data)


def main():
    captures=json.loads((OUT/"capture.json").read_text("utf-8"))
    records=api("/api/search")
    facets={row["value"]:row["count"] for row in records["facets"]["type"]}
    groups={"Comparison and control records": ["matched-control","signature-reference","cycle-rna","rna-atac","joint-low"],
            "Culture-level signature scores":["signature-score"],"Drug response measurements":["drug-response"]}
    bars=[dict(record_class=label,search_type=key,records=facets[key]) for label,keys in groups.items() for key in keys]
    assert {r["search_type"] for r in bars}==set(facets) and sum(r["records"] for r in bars)==records["total"]
    write_table(OUT/"C_search_records.csv",bars)
    response=api("/api/tools/paired-response")
    series=next(s for s in response["series"] if (s["study"],s["signature"],s["drug"],s["predictor"],s["endpoint"])==
                ("krieger","sig-20898","irinotecan","repair_depth_cycle","proliferation_inhibition_AUC"))
    dots=[dict(culture=x["line"],donor=x["donor"],dna_repair_contrast=x["x"],proliferation_inhibition_auc=x["y"],
               expression_file=x["scoreSource"],expression_row=x["scoreRow"],measurement_file=x["source"],
               measurement_row=x["sourceRow"]) for x in series["points"]]
    assert len({r["donor"] for r in dots})==len(dots)==5 and series["registered"]==12
    write_table(OUT/"D_culture_pairs.csv",dots)
    palette=captures["style_tokens"]
    plt.rcParams.update({"font.family":"Segoe UI","font.size":9,"pdf.fonttype":42,"axes.spines.top":False,
                         "axes.spines.right":False,"axes.edgecolor":palette["plot-axis"],"axes.labelcolor":palette["ink"],
                         "text.color":palette["ink"],"xtick.color":palette["muted"],"ytick.color":palette["muted"]})
    fig=plt.figure(figsize=(8.2,8.45),facecolor="white")
    def title(letter,label,x,y):
        fig.text(x,y,letter,fontsize=12,fontweight="bold",color=palette["accent"],va="center")
        fig.text(x+.032,y,label,fontsize=12.2,fontfamily="Palatino Linotype",fontweight="bold",color=palette["ink"],va="center")
    images=[]
    for c in captures["captures"]:
        f=OUT/c["file"]; assert hashlib.sha256(f.read_bytes()).hexdigest()==c["sha256"]
        images.append(Image.open(f).convert("RGB"))
    # Preserve the crop's native aspect ratio in each panel.
    y=.976
    for letter,label,img in zip("AB",["Search by study and drug","Examine a donor-level pathway contrast"],images):
        title(letter,label,.035,y)
        available=.945
        height=min(.34,available*8.2/(img.width/img.height)/8.45)
        axis=fig.add_axes([.035,y-.021-height,available,height])
        axis.imshow(img,interpolation="lanczos",aspect="equal")
        axis.set_anchor("W");axis.axis("off")
        y-=height+.057
    title("C","Searchable evidence records",.035,y)
    title("D","Irinotecan in pancreatic organoids",.537,y)
    bottom=.075
    left=fig.add_axes([.06,bottom,.40,max(.11,y-.062-bottom)])
    right=fig.add_axes([.614,bottom,.345,max(.11,y-.062-bottom)])
    counts=[sum(facets[k] for k in v) for v in groups.values()]
    labels=["Comparisons and controls","Culture signature scores","Drug response records"]
    for i,(label,n) in enumerate(zip(labels,counts)):
        position=2-i
        left.barh(position,n,height=.22,color=[palette["accent"],palette["plot-sage"],palette["plot-blue"]][i])
        left.text(3,position+.17,label,va="bottom",fontsize=8.6)
        left.text(n+10,position,f"{n}",va="center",fontsize=8.5)
    left.set(xlim=(0,max(counts)*1.17),ylim=(-.50,2.6),yticks=[],xlabel="Number of searchable records")
    left.set_xticks([0,100,200,300,400,500]); left.spines["left"].set_visible(False)
    right.axvline(0,linestyle="--",linewidth=.8,color=palette["plot-axis"])
    for dot in dots:
        x,yv=dot["dna_repair_contrast"],dot["proliferation_inhibition_auc"]
        right.scatter(x,yv,s=29,c=palette["accent"],zorder=3)
        dx,dy=(-4,5) if dot["culture"]=="p100" else (4,4)
        right.annotate(dot["culture"],(x,yv),xytext=(dx,dy),textcoords="offset points",ha="right" if dx<0 else "left",fontsize=8.0)
    right.set(xlim=(-.011,.017),ylim=(.082,.39),xlabel="Adjusted DNA repair expression contrast",ylabel="72 h proliferation inhibition AUC")
    right.xaxis.set_major_locator(FixedLocator([-.01,0,.01]));right.xaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    right.set_yticks([.1,.2,.3]);right.yaxis.set_major_formatter(FormatStrFormatter("%.1f"))
    fig.savefig(OUT/"Fig6_PharmState_Atlas.pdf",facecolor="white")
    fig.savefig(OUT/"Fig6_PharmState_Atlas.png",dpi=350,facecolor="white")
    plt.close(fig)
    print(records["total"],counts,[x["culture"] for x in dots],response["version"])


if __name__=="__main__":
    main()
