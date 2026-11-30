"""Join frozen expression contrasts to original 72-hour oxaliplatin AUCs by PDO."""
import hashlib
import json
import os
import platform
import re
from datetime import datetime, timedelta, timezone
from decimal import Decimal
from pathlib import Path

OUT = Path(__file__).resolve().parent
EXP = OUT.parent
REPAIR = EXP.parent
PROJECT = REPAIR.parent
NEW = PROJECT / "NEW"
R4 = EXP / "database_research_6h_20261120"
PREVIOUS = EXP / "branch_pdac_icm_oxaliplatin_20261123" / "followup_programs_and_support_20261123"
SOURCE = NEW / "evidence/benchmark/data/PDAC_Krieger2021"

os.environ.update({v:"1" for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS")})
os.environ.setdefault("MPLCONFIGDIR", str(OUT/"cache/matplotlib"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import psutil
import scipy
from scipy.stats import rankdata, spearmanr

MEASURED = NEW / "data/benchmark_candidates/PDAC_Krieger2021/derived_v2/measured_responses_pilot12.csv"
IDENTITY = NEW / "manifests/benchmark_PDAC_Krieger2021_pilot12.csv"
STATE = R4 / "tables/colow_baseline.csv"
VERSION = "apoptosis_remove_GPX1_158"
METHODS = {"ucell_signed":"UCell", "bcs":"Beyondcell"}
ENDPOINTS = {"proliferation_inhibition_AUC":"Proliferation inhibition AUC", "death_AUC":"Cell death AUC"}
N_BOOT = 20_000
SEED = 20261123
SCOPE = "common_11"
SENS = "Beyondcell_12_sensitivity"


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def jread(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def read(path, **kwargs):
    return pd.read_csv(path, encoding="utf-8-sig", float_precision="round_trip", **kwargs)


def csv(name, data):
    path = OUT / "tables" / (name+".csv")
    temporary = path.with_suffix(".csv.part")
    pd.DataFrame(data).to_csv(temporary, index=False, encoding="utf-8-sig")
    os.replace(temporary,path)


def audit_supplement(assay):
    pattern = re.compile(r"^\s*(p\d{3})\s+(Oxaliplatin)\s+(\S+)\s+(\S+)\s+(\S+)\s*$")
    records = {}
    pins = {}
    page12 = SOURCE/"supplement_page_12.txt"
    lines = page12.read_text(encoding="utf-8-sig").splitlines()
    assert "Supplementary Table 6" in lines[0] and re.search(r"LD50.*AUC\s+AUCpi"," ".join(lines[:6]))
    for page in sorted(assay.source_pdf_page.unique()):
        f = SOURCE/f"supplement_page_{page:02d}.txt"
        pins[str(f)] = sha(f)
        for line_no, line in enumerate(f.read_text(encoding="utf-8-sig").splitlines(),1):
            match = pattern.fullmatch(line)
            if match:
                key = (page,match[1])
                assert key not in records
                records[key] = (line_no, Decimal(match[4]), Decimal(match[5]))
    verification = []
    for row in assay.itertuples(index=False):
        line, death, proliferation = records[row.source_pdf_page,row.pdo_id]
        assert death == Decimal(str(row.death_AUC)) and proliferation == Decimal(str(row.proliferation_inhibition_AUC)), row.pdo_id
        verification.append({
            "pdo_id":row.pdo_id,"physical_pdf_page":row.source_pdf_page,"local_text_line":line,
            "death_AUC":str(death),"proliferation_inhibition_AUC":str(proliferation),
            "expected_table":"Supplementary Table 6", "matched_exactly":True
        })
    return verification,pins


def validate_identity_and_states(protocol):
    previous = PREVIOUS/"checks/krieger_assay_coverage.json"
    handoff = jread(previous)
    assert handoff["measured_lines"]==12 and handoff["both_expression_methods"]==11
    source_sha = {str(Path(file)):hex_ for file,hex_ in handoff["source_sha256"].items()}
    pins={str(path):sha(path) for path in (STATE, MEASURED, IDENTITY, previous, SOURCE/"Krieger2021_supplement.pdf",
        R4/"tables/colow_version_pairs.csv",R4/"checks/r4_baseline_qa.json",R4/"protocol.json",
        SOURCE/"v2/p039_technical_replicate_evidence.json", NEW/"releases/pilot_pdac_v2.json",
        REPAIR/"current_repair_release.json",REPAIR/"cohort/eligibility_errata_20261104.json")}
    for file, hex_ in pins.items():
        if file in source_sha:
            assert hex_==source_sha[file], file
    release=jread(REPAIR/"current_repair_release.json")
    assert jread(R4/"checks/r4_baseline_qa.json")["status"]=="PASS"
    assay=read(MEASURED).query("drug=='oxaliplatin'").copy()
    assert len(assay)==12 and assay.pdo_id.is_unique and assay.exposure_hours.eq(72).all()
    assert assay.drug_name_source.eq("Oxaliplatin").all() and assay.source_table.eq("Supplementary Table 6").all()
    assert np.isfinite(assay[list(ENDPOINTS)]).all().all()
    verified, extracts=audit_supplement(assay)
    pins.update(extracts)

    identity=read(IDENTITY)
    assert len(identity)==12 and identity.pdo_id.is_unique and identity.donor_id.is_unique
    assert identity.source_file.is_unique and set(identity.pdo_id)==set(assay.pdo_id)
    assert identity.donor_id.eq(identity.pdo_id).all()
    assert identity.model_type.eq("patient-derived tumor organoid").all()
    assert identity.chemotherapy_source_table.eq("NO").all()
    assert identity.passage_match.eq("unknown").all() and identity.aliquot_match.eq("unknown").all()
    assert set(identity.pdo_id).isdisjoint({"p039b","p080","p081","p083","p084","p085"})
    replicate_note=jread(SOURCE/"v2/p039_technical_replicate_evidence.json")
    assert "p039b not separate donor" in replicate_note["selection"]
    assert identity.loc[identity.pdo_id.eq("p039"),"source_file"].iloc[0]=="pdac39_counts_full.csv"

    branch=read(STATE).query("dataset_id=='Krieger2021_PDAC' and signature_id=='sig-21426' and version==@VERSION").copy()
    assert len(branch)==24 and not branch.duplicated(["unit_id","method"]).any()
    assert set(branch.method)==set(METHODS) and set(branch.unit_id)==set(assay.pdo_id)
    assert branch.donor_id.eq("Krieger2021_PDAC::"+branch.unit_id).all()
    assert branch.signature_source.eq("CTRP").all()
    assert branch[["EMT_genes","hypoxia_genes","apoptosis_genes"]].eq([194,190,158]).all().all()
    assert set(branch.status)=={"ESTIMABLE_ACTUAL","HOLD"}
    has=branch[branch.status.eq("ESTIMABLE_ACTUAL")].copy()
    assert len(has)==23 and has.parent_support_same.eq(True).all()
    count_fields=["events_S","n_S","events_R","n_R"]
    counts=has[count_fields].to_numpy()
    assert np.isfinite(counts).all() and np.equal(counts,counts.astype("int64")).all()
    for g in ("S","R"):
        assert (has[f"n_{g}"]>=100).all() and has[f"events_{g}"].between(0,has[f"n_{g}"]).all()
        np.testing.assert_allclose(has[f"{g}_fraction"],has[f"events_{g}"]/has[f"n_{g}"],rtol=0,atol=1e-12)
    gap=100*(has.events_S/has.n_S - has.events_R/has.n_R)
    np.testing.assert_allclose(has.difference_pp,gap,rtol=0,atol=1e-12)
    branch.loc[has.index,"difference_pp"]=gap
    actual = read(R4/"tables/colow_version_pairs.csv").query("dataset_id=='Krieger2021_PDAC' and status=='ESTIMABLE_PAIRED'")
    audit=has.merge(actual,on=["unit_id","method"],validate="one_to_one",suffixes=("","_paired"))
    assert len(audit)==23
    for g in ("S","R"):
        np.testing.assert_array_equal(audit[f"n_{g}"],audit[f"n_{g}_paired"])
        np.testing.assert_array_equal(audit[f"events_{g}"],audit[f"new_events_{g}"])
        np.testing.assert_array_equal(audit[f"events_{g}"],audit[f"old_events_{g}"]+audit[f"gain_{g}"]-audit[f"loss_{g}"])
    np.testing.assert_allclose(audit.difference_pp,audit.new_difference_pp,rtol=0,atol=1e-12)
    hold=branch[branch.status.eq("HOLD")]
    assert len(hold)==1 and (hold.unit_id.iloc[0],hold.method.iloc[0])==("p003","ucell_signed")
    assert tuple(hold[["candidate_n_S","candidate_n_R"]].iloc[0])==(60,91)
    assert hold[[*count_fields,"difference_pp"]].isna().all().all()
    assert "supported_tail_lt100" in hold.reason.iloc[0] and "joint_bin_overlap_insufficient" in hold.reason.iloc[0]
    both=sorted(has.unit_id.value_counts().loc[lambda s:s.eq(2)].index)
    assert both==sorted(protocol["primary_roster"])
    for name in ("candidate_n_S","candidate_n_R","n_S","n_R","events_S","events_R"):
        branch[name]=branch[name].astype("Int64")
    branch=branch.rename(columns={"S_fraction":"high_fraction","R_fraction":"low_fraction",
                                  "unit_id":"pdo_id","events_S":"high_events","n_S":"high_n",
                                  "events_R":"low_events","n_R":"low_n",
                                  "candidate_n_S":"candidate_high_n","candidate_n_R":"candidate_low_n"})
    return assay,identity,branch,both,verified,pins,release["scientific_method_gate"]


def join_and_write(assay, identity, state, both):
    targets=assay[["pdo_id","death_AUC","proliferation_inhibition_AUC","exposure_hours","source_pdf_page","source_table"]]
    meta=identity[["pdo_id","donor_id","source_id","source_file","passage_match","aliquot_match"]]
    all_roster=meta.merge(targets,on="pdo_id",validate="one_to_one")
    all_roster["assay_match_level"]="same PDO line"
    all_roster["primary_common_11"]=all_roster.pdo_id.isin(both)
    all_roster["selection_note"]=np.where(all_roster.pdo_id.eq("p039"),
        "p039 entry only; p039b is the same line at a different passage", "one frozen profile")
    csv("passage_aliquot_coverage",all_roster[["pdo_id","donor_id","source_id","source_file","source_pdf_page",
        "assay_match_level","passage_match","aliquot_match","primary_common_11","selection_note"]])
    columns=["status","candidate_high_n","candidate_low_n","high_events","high_n","low_events","low_n",
             "high_fraction","low_fraction","difference_pp","q25_EMT","q25_hypoxia","q25_apoptosis","reason"]
    value=state.pivot(index="pdo_id",columns="method",values=columns)
    value.columns=[f"{m}_{col}" for col,m in value.columns]
    value=value.reset_index()
    for col in value.columns:
        if col.endswith("_n") or col.endswith("_events"):
            value[col]=value[col].astype("Int64")
    value=value.merge(all_roster,on="pdo_id",validate="one_to_one")
    keep=["pdo_id","donor_id","source_id","exposure_hours","proliferation_inhibition_AUC","death_AUC","source_pdf_page",
          "assay_match_level","passage_match","aliquot_match"]
    method_fields=[f"{method}_{field}" for method in METHODS for field in columns[3:-1]]
    prim=value[value.primary_common_11][keep+method_fields].sort_values("pdo_id")
    only=state[~state.pdo_id.isin(both)][["pdo_id","method"]+columns].merge(
        targets,on="pdo_id",validate="many_to_one")
    only["primary_status"]="EXCLUDED_SINGLE_METHOD"
    only["assay_match_level"]="same PDO line"
    only["passage_match"]="unknown"
    only["aliquot_match"]="unknown"
    csv("donor_comparison",prim)
    csv("single_method_coverage",only)
    assert len(prim)==11 and len(only)==2 and set(only.pdo_id)=={"p003"}
    return value.sort_values("pdo_id"),prim


def paired_rho(x,y):
    return float(spearmanr(x,y).statistic)


def bootstrap_rho(x,y,draw):
    xc=rankdata(x[draw],axis=1,method="average")
    yc=rankdata(y[draw],axis=1,method="average")
    xc-=xc.mean(axis=1,keepdims=True)
    yc-=yc.mean(axis=1,keepdims=True)
    denom=np.sqrt((xc*xc).sum(axis=1)*(yc*yc).sum(axis=1))
    usable=denom>0
    vals=(xc[usable]*yc[usable]).sum(axis=1)/denom[usable]
    bounds=np.quantile(vals,[.025,.975],method="linear")
    return float(bounds[0]),float(bounds[1]),int(usable.sum())


def summarize(full, main):
    results, dropped = [], []
    generator=np.random.default_rng(SEED)
    for name, f, methods in ((SCOPE,main,METHODS),(SENS,full,("bcs",))):
        draws=generator.integers(0,len(f),size=(N_BOOT,len(f)))
        for method in methods:
            x=f[f"{method}_difference_pp"].to_numpy(dtype=float)
            assert np.isfinite(x).all()
            for endpoint in ENDPOINTS:
                y=f[endpoint].to_numpy(dtype=float)
                rho=paired_rho(x,y)
                recheck=np.corrcoef(rankdata(x),rankdata(y))[0,1]
                assert abs(recheck-rho)<1e-13
                ci=bootstrap_rho(x,y,draws)
                ref={"analysis_set":name,"method":method,"endpoint":endpoint}
                values=[]
                for j,pdo in enumerate(f.pdo_id):
                    mask=np.arange(len(f))!=j
                    v=paired_rho(x[mask],y[mask])
                    values.append(v)
                    dropped.append(ref|{"excluded_pdo":pdo,"n":len(f)-1,"rho":v})
                vals=np.array(values)
                sign_change=int((np.sign(np.round(vals,12))!=np.sign(round(rho,12))).sum())
                max_i=int(np.argmax(np.abs(vals-rho)))
                results.append(ref|{"n_donors":len(f),"rho":rho,"bootstrap_95_lower":ci[0],"bootstrap_95_upper":ci[1],
                    "bootstrap_valid":ci[2],"bootstrap_requested":N_BOOT,"bootstrap_seed":SEED,
                    "n_distinct_x":len(set(x)),"n_distinct_y":len(set(y)),
                    "loo_min_rho":float(vals.min()),"loo_max_rho":float(vals.max()),
                    "loo_sign_changes":sign_change,"largest_leave_one_change_pdo":f.pdo_id.iloc[max_i],
                    "rho_without_largest_change_pdo":values[max_i]})
    assert len(results)==6 and len(dropped)==68
    csv("associations",results)
    csv("leave_one_donor",dropped)
    return pd.DataFrame(results)


def plot(main, stats):
    style={"font.family":"DejaVu Sans","font.size":10,"pdf.fonttype":42,
           "axes.spines.top":False,"axes.spines.right":False,"axes.edgecolor":"#8DA1AA",
           "text.color":"#15313D","xtick.color":"#3C5967","ytick.color":"#3C5967"}
    all_x=main[[f"{m}_difference_pp" for m in METHODS]].to_numpy(dtype=float)
    lo=min(0,all_x.min())
    hi=max(0,all_x.max())
    spread=max(1,hi-lo)
    x_lim=(lo-.13*spread,hi+.14*spread)
    labels=["#087A82","#9A3B69"]
    label_offsets = {
        (0, 0): {"p026": (-6, 7), "p048": (6, 6)},
        (0, 1): {"p026": (-6, 7), "p048": (6, 6)},
        (1, 0): {"p022": (-6, 6), "p048": (6, 5), "p019": (8, 5), "p032": (-8, -8)},
        (1, 1): {"p022": (-6, 6), "p026": (6, -8), "p048": (6, 5), "p019": (-11, 11), "p032": (11, -8)},
    }
    leader={"arrowstyle":"-", "color":"#8196A0", "lw":.65, "shrinkA":2, "shrinkB":2}
    with matplotlib.rc_context(style):
        fig,axes=plt.subplots(2,2,figsize=(11.4,8.4),sharex=True,sharey="row")
        fig.subplots_adjust(left=.112,right=.966,top=.795,bottom=.138,hspace=.44,wspace=.19)
        fig.text(.112,.944,"Oxaliplatin RNA contrast and measured PDO response",weight="bold",fontsize=17)
        fig.text(.112,.904,"Krieger PDAC  |  same 11 donors per method  |  72 h single-drug assay",color="#435F6B",fontsize=11)
        for i,(endpoint,ylabel) in enumerate(ENDPOINTS.items()):
            y=main[endpoint].to_numpy(dtype=float)
            ymin,ymax=min(0,y.min()),max(0,y.max())
            dy=ymax-ymin
            for j,(method,title) in enumerate(METHODS.items()):
                ax=axes[i,j]
                x=main[f"{method}_difference_pp"].to_numpy(dtype=float)
                s=stats[(stats.analysis_set==SCOPE)&(stats.method==method)&(stats.endpoint==endpoint)].iloc[0]
                panel = "ABCD"[i * len(METHODS) + j]
                rho = f"{s.rho:+.2f}".replace("-", "−")
                ax.set_title(f"{panel}   {title}   ·   Spearman ρ {rho}",loc="left",fontweight="bold",fontsize=11.5,color="#15313D",pad=8)
                ax.set(xlim=x_lim,ylim=(ymin-.12*dy,ymax+.15*dy))
                ax.set_axisbelow(True)
                ax.grid(color="#E3EAEE",lw=.65)
                ax.axhline(0,color="#8297A3",ls="--",lw=.75)
                ax.axvline(0,color="#8297A3",ls="--",lw=.75)
                color=labels[j]
                ax.scatter(x,y,s=35,marker="o" if j==0 else "s",color=color,edgecolor="white",linewidth=.65,zorder=4)
                for idx, name in enumerate(main.pdo_id):
                    text_direction=-1 if x[idx]>hi-.09*spread else 1
                    dy_text=7 if y[idx]<ymax-.04*dy else -4
                    offset = label_offsets[i, j].get(name, (5 * text_direction, dy_text))
                    arrow = leader if i == 1 and name in {"p019", "p032"} else None
                    ax.annotate(name,(x[idx],y[idx]),xytext=offset,textcoords="offset points",
                                ha="left" if offset[0] > 0 else "right",va="center",color="#344F5D",
                                fontsize=8.4,arrowprops=arrow,zorder=5)
                if j==0:
                    ax.set_ylabel(ylabel,fontsize=10.2)
                if i==1:
                    ax.set_xlabel("Triple-low cells, high minus low (pp)",fontsize=10.5)
        fig.text(.112,.064,"Each point is a PDO line. Expression and assay are linked at line level.",color="#435F6B",fontsize=9.5)
        fig.text(.112,.032,"Passage and aliquot correspondence is unresolved. Beyondcell-only p003 is reported separately.",color="#435F6B",fontsize=9.5)
        for ext in ("pdf","png"):
            fig.savefig(OUT/"figures"/f"krieger_oxaliplatin_auc.{ext}",dpi=300,facecolor="white")
        plt.close(fig)


def main():
    psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    for name in ("tables","figures","checks"):
        (OUT/name).mkdir(exist_ok=True)
    protocol=jread(OUT/"protocol.json")
    assay,ids,state,roster,verified,pins,gate=validate_identity_and_states(protocol)
    full,primary=join_and_write(assay,ids,state,roster)
    results=summarize(full,primary)
    plot(primary,results)
    evidence={
        "status":"PASS_NUMERICAL_AND_SOURCE_AUDIT",
        "time":datetime.now(timezone(timedelta(hours=8))).isoformat(timespec="seconds"),
        "analysis_kind":"exploratory donor-level association, same line source linkage",
        "scientific_method_gate":gate,
        "protocol_sha256":sha(OUT/"protocol.json"),
        "AUC_both_columns_checked_exactly":verified,"state_count_and_fraction_replays":23,
        "primary_roster":roster,"single_method_PDO":"p003","technical_replicate_outside_roster":"p039b",
        "passage_verified_n":0,"aliquot_verified_n":0,"sources_sha256":pins,
        "python":platform.python_version(),"pandas":pd.__version__,"scipy":scipy.__version__,
        "matplotlib":matplotlib.__version__
    }
    (OUT/"checks/verification.json").write_text(json.dumps(evidence,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    print(results[["analysis_set","method","endpoint","n_donors","rho","bootstrap_95_lower","bootstrap_95_upper",
                   "loo_min_rho","loo_max_rho","loo_sign_changes"]].round(4).to_string(index=False),flush=True)


if __name__=="__main__":
    main()
