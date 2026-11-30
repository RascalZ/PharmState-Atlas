"""Trace descriptive statements to numerators, culture IDs, source keys, and check for incoming author labels."""
from agreement import *
import re
import subprocess

def audit_author():
    gate=load(TYPES/"checks/author_gate.json")
    inventory=read(TYPES/"tables/source_inventory.csv")
    assert gate["n_unique_author_matches"]==0 and gate["18_author_axes_verified"]
    cmd=["rg","--files","-uu"]
    for s in (".git",".agents","venv",".venv","node_modules","plot_dependencies","__pycache__"):
        cmd.extend(["-g","!**/"+s+"/**"])
    paths=subprocess.check_output(cmd,cwd=PROJECT).decode("utf-8").splitlines()
    pat=re.compile(r"(GSE294559|CRC_multiome|r3_crc|[TN]O00[1-9]).*(annotat|cell[_-]?type|metadata|label|cluster|merged_rna|query\.rds|ref\.rds)|(annotat|metadata|celltype|cluster).*GSE294559|(^|/)(merged_rna|merged_atac|query|ref)\.rds$",re.I)
    new=[];known=[];eligible=[]
    for path in paths:
        fp=Path(path); p=fp.as_posix()
        if ROOT.name in p or not pat.search(p):continue
        qualified=PROJECT/fp
        if TYPES.name in p:
            if "inputs/author/" not in p:continue
            known.append(p)
            # Compare the previous inventory/author gate, allow genuinely incoming files to be reviewed.
            if qualified.stat().st_mtime<=(TYPES/"checks/delivery_verification.json").stat().st_mtime:continue
        if "gencode.v44.annotation.gtf.gz" in p or p.endswith("public_metadata_receipt.json") or p.endswith(".md"):continue
        new.append(p)
    # Also check recent tabular deliveries anywhere in the project for CRC-library IDs or target accession with actual subtype columns.
    last=(TYPES/"checks/author_gate.json").stat().st_mtime
    import gzip
    recent_objects=[]
    for path in paths:
        q=PROJECT/path;p=q.as_posix()
        if ROOT.name in p:continue
        if re.search(r"\.(rds|rda|rdata|h5ad|h5seurat|h5|hdf5|xlsx|zip|tar|tar.gz|parquet)(\.gz)?$",p,re.I) and q.stat().st_mtime>last:
            recent_objects.append(loc(q))
        if TYPES.name in p or not re.search(r"\.(csv|tsv|txt)(\.gz)?$",p,re.I) or q.stat().st_mtime<=last:continue
        op=gzip.open if p.endswith(".gz") else open
        with op(q,"rb") as f: sample=f.read(65536).decode("utf-8-sig",errors="replace")
        header=sample.splitlines()[0] if sample else ""
        if re.search("barcode|cell_id",header,re.I) and re.search("cell.?type|epithelial.?type|subtype|lineage|final.?cluster",header,re.I) and re.search(r"(?:[TN]O00[1-9]_snRNA|GSE294559|GSM89112[4-7]\d)",sample,re.I):
            eligible.append(loc(q))
    save(CHK/"author_materials.json",{"checked_at":now(),"prior_author_gate":receipt(TYPES/"checks/author_gate.json"),
       "public_source_inventory":receipt(TYPES/"tables/source_inventory.csv"),"public_sources":len(inventory),"known_target_author_paths":known,
       "project_files_screened":len(paths),"additional_name_candidates":new,"additional_header_key_candidates":eligible,
       "recent_binary_or_spreadsheet_objects":recent_objects,
       "prior_eligible_author_matches":0,"missing":"GEX library-native barcode-to-epithelial type, QC/unclassified or validated cluster mapping",
       "draft":"作者资料申请_英文草稿.md"})
    if new or eligible:
        raise ValueError("Review newly located candidate paths in checks/author_materials.json before author-label conclusion")

def main():
    audit_author()
    m=read(TAB/"unit_membership.csv")
    stats=[]
    groups=dict(tuple(m.groupby("dataset_id")));groups["six_total_counts_only"]=m
    for s,z in groups.items():
        row={"dataset_id":s,"registered_units":len(z),"registered_donors":z.donor_id.nunique(),"registered_cells":z.n_registered.sum(),
             "units_with_input":int(z.input_present.sum()),"units_without_input":int((~z.input_present).sum()),
             "cells_with_input":int(z.loc[z.input_present,"n_registered"].sum()),"both_groupable_units":int(z.both_groupable.sum())}
        for c in ["u_finite","b_finite","both_finite","u_S","u_R","b_S","b_R","u_middle","b_middle","u_tie","b_tie","u_unclassified","b_unclassified",
                  "u_not_scored","b_not_scored","S_intersection","S_union","R_intersection","R_union","uS_bR","uR_bS"]:
            row[c]=int(z[c].sum())
        stats.append(row)
    write(TAB/"study_membership.csv",stats)
    d=read(TAB/"score_depth_distributions.csv")
    fit=read(TAB/"unit_effects.csv")
    rows=[]
    for c,rank in zip(COMPS[1:],("u_rank","b_rank")):
        for s,z in fit.groupby("dataset_id"):
            ix=z[z.comparison.eq(c)&z.effect164.notna()].unit_id
            ix=set(ix)&set(z[z.comparison.eq("both")&z.effect164.notna()].unit_id)
            for ar in ("S","R"):
                for stage in ("raw","fitted"):
                    dd=d[d.unit_id.isin(ix)&d.comparison.isin([c,"both"])&d.arm.eq(ar)&d.stage.eq(stage)]
                    p=dd.pivot(index="unit_id",columns="comparison",values=rank+"_median")
                    diff=(p.both-p[c]) if len(p) else pd.Series(dtype=float)
                    rows.append(dict(dataset_id=s,pair=c,arm=ar,stage=stage,n_identical_units=len(p),units="|".join(sorted(ix)),
                                     both_more_extreme=int((diff>0 if ar=="S" else diff<0).sum()),
                                     both_rank_median_across_unit_medians=p.both.median() if len(p) else None,
                                     only_rank_median_across_unit_medians=p[c].median() if len(p) else None,
                                     median_paired_difference=diff.median()))
    write(TAB/"score_extremity_common_units.csv",rows)
    study=read(TAB/"study_summary.csv"); led=[]
    def add(claim,source,rowkeys,model,method,version,unit,den,val,S=None,R=None):
        led.append(dict(claim_id=claim,source_table=loc(source),source_row_key=rowkeys,culture_or_model=model,group=method,version=version,
                        measure=unit,denominator=den,value=val,S=S,R=R))
    for v in study[study.scope.isin(["own","three_groups"])&study.outcome.eq("effect164")].itertuples():
        for f in ("positive","n_donors","mean","ci_low","ci_high","loo_min","loo_max"):
            add(f"{v.scope}/{v.dataset_id}/{v.comparison}/{f}",TAB/"study_summary.csv",f"{v.scope}|{v.dataset_id}|{v.comparison}|effect164",
                DISP[v.dataset_id],v.comparison,164,f,v.registered_donors if f=="n_donors" else v.n_donors,getattr(v,f),v.S,v.R)
    for h in read(FIG/"donor_figure_source.csv").itertuples():
        add(h.point_id,FIG/"donor_figure_source.csv",h.point_id,h.culture_model,h.comparison,164,"donor mean of unit effects",h.n_registered_units,h.effect164,h.S,h.R)
    for v in read(FIG/"CRC_ATAC_source.csv").itertuples():
        for f in ("same_RNA_M2","same_ATAC_Z_M2"):
            add(f"{v.unit_id}/{v.comparison}/{f}",FIG/"CRC_ATAC_source.csv",f"{v.donor}|{v.comparison}",
                "CRC tumor PDO",v.comparison,"164 or MA0024.3",f,1,getattr(v,f),v.S,v.R)
    for v in read(TAB/"rank_depth_matched_studies.csv").itertuples():
        add(v.scope+"/"+v.dataset_id+"/"+v.comparison,TAB/"rank_depth_matched_studies.csv",f"{v.dataset_id}|{v.pair}|{v.phase}|{v.comparison}",DISP[v.dataset_id],v.comparison,164,v.phase+" common-unit mean",v.n_donors,v.mean,v.S,v.R)
    for v in stats:
        for f in ("registered_units","units_with_input","both_groupable_units","registered_cells","cells_with_input","both_finite","S_intersection","S_union","R_intersection","R_union","uS_bR","uR_bS"):
            add(v["dataset_id"]+"/"+f,TAB/"study_membership.csv",v["dataset_id"],v["dataset_id"],"joint","original labels",f,v["registered_units"],v[f])
    f=read(FIG/"donor_figure_source.csv")
    for c in COMPS:
        z=f[f.comparison.eq(c)];e=z[z.effect164.notna()]
        for metric,num,den in [("positive",int(e.effect164.gt(0).sum()),len(e)),("eligible donors",len(e),len(z)),
                ("eligible units",int(e.n_fit_units.sum()),83),("312/164 sign flips",int((e.effect312*e.effect164<0).sum()),len(e))]:
            add("six/"+c+"/"+metric,FIG/"donor_figure_source.csv",f"{c}, valid effect164, 42 registered rows","six studies; descriptive counts",c,164,metric,den,num,e.S.sum(),e.R.sum())
    for v in read(TAB/"score_extremity_common_units.csv").itertuples():
        for field in ("both_more_extreme","both_rank_median_across_unit_medians","only_rank_median_across_unit_medians"):
            add("/".join([v.dataset_id,v.pair,v.stage,v.arm,field]),TAB/"score_extremity_common_units.csv",f"{v.dataset_id}|{v.pair}|{v.stage}|{v.arm}",DISP[v.dataset_id],v.pair,"original scores",field,v.n_identical_units,getattr(v,field))
    for v in read(TAB/"ATAC_study_summary.csv").itertuples():
        add("CRC_M2/"+v.comparison+"/"+v.outcome,TAB/"ATAC_study_summary.csv",f"GSE294559|{v.comparison}|{v.outcome}","tumor PDO",v.comparison,v.outcome,"equal-donor mean",v.n_donors,v.mean,v.S,v.R)
    av=read(FIG/"CRC_ATAC_source.csv");bv=selected(TBL_B);bv=bv[bv.version.eq(VERSION)]
    for c,q in av.groupby("comparison"):
        for fld in ("same_RNA_M2","same_ATAC_Z_M2","both_positive"):
            hit=(q.same_RNA_M2.gt(0)&q.same_ATAC_Z_M2.gt(0)) if fld=="both_positive" else q[fld].gt(0)
            add("CRC_same_nucleus_positive/"+c+"/"+fld,FIG/"CRC_ATAC_source.csv",c+"|P001-P009|"+fld,"tumor PDO",c,"164 and MA0024.3","positive donors",len(q),int(hit.sum()),q.S.sum(),q.R.sum())
    for m,q in bv.groupby("method"):
        add("paired_T_minus_N/"+m,TBL_B,f"sig-20898|{m}|{VERSION}|P001-P009","nine paired normal and tumor PDO",m,164,"equal-donor mean T-N",len(q),q.delta_tumor_minus_normal.mean(),
             f"T={q.tumor_support_S.sum()} N={q.normal_support_S.sum()}",f"T={q.tumor_support_R.sum()} N={q.normal_support_R.sum()}")
    t=read(TYPES/"tables/donor_positions.csv");q=t[t.n_types.gt(0)]
    for v in q.itertuples():
        for field in ("original_B_164_M1","same_nuclei_M1"):
            add("P006/"+v.method+"/"+field,TYPES/"tables/donor_positions.csv",f"{v.unit_id}|{v.method}","adjacent normal PDO",v.method,164,field,1,getattr(v,field),
                v.final_S if field=="same_nuclei_M1" else v.original_B_S,v.final_R if field=="same_nuclei_M1" else v.original_B_R)
    write(TAB/"new_evidence_keys.csv",led)
if __name__=="__main__":main()
