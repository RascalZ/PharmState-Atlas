"""Record exact public and derived assets retained for the label feasibility audit."""
from common import *

REF=IN/"reference"
REV="3c80f66552d9c3ea344ba02304eb588b717e9ed8"
GEO="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE313nnn/GSE313368"
GITHUB="https://github.com/Genentech/secretome_dictionary/tree/"+REV

def main():
    p=load(TASK/"reference_protocol.json")
    verify(p["frozen_inputs"])
    mic=load(CHECK/"reference_microwell_download.json")
    inj=load(CHECK/"reference_injury_download.json")
    rows=[]
    def add(id,f,url,version,decision,scope,columns,checked):
        r=attest(REF/f)
        rows.append({"source_id":id,"source_url":url,"version":version,"retrieved_or_checked_beijing":checked,
            "sample_scope":scope,"available_fields":columns,"use":decision,"local_file":r["path"],
            "bytes":r["size"],"sha256":r["sha256"]})
    for use,x,roles,fields in [
        ("microwell",mic,"selected for reference fit and donor-blocked validation",
         "Experiment 1 No_Cytomix HTO singlet 3264 from DNW9/DNW14/DNW15; RNA counts; final_annotations"),
        ("injury",inj,"metadata feasibility check, before choosing any classifier input",
         "Exact Control 1644 from DNW9/DNW14/DNW15/DNW16; assignment, final_annotations; goblet 4–31 per donor")
    ]:
        target=Path(x["local"]).name
        assert x["status"]=="PASS" and x["sha256"]==sha(REF/target)
        ver="GSM9367085" if use=="microwell" else "GSE313368"
        add(use,target,x["source"],ver,roles,"source object with multiple conditions",fields,x["time_beijing"])
        add(use+"_metadata","extracted/"+target+"_metadata.csv.gz",x["source"],ver,
            "read directly from exact Seurat object, before reference fit","complete object cell metadata",
            "ref_cell, donor assignment, experimental condition, author epithelial annotations",p["date_and_time_beijing"])
    add("capeling_geo","GSE313368_family.soft.gz",GEO+"/soft/GSE313368_family.soft.gz","GSE313368",
        "series and sample identity verification","independent international study",
        "colon organoid, public author RNA objects, methods, accession and library",p["date_and_time_beijing"])
    add("capeling_code_tree","Capeling_code_tree.json",GITHUB,REV,"public version and label provenance",
        "independent reference study","article figure code, annotation processing and study descriptions",p["date_and_time_beijing"])
    add("capeling_reference_readme","Capeling_README.md",GITHUB+"/README.md",REV,
        "source manifest and GEO crosslink","independent reference study","data and code availability",p["date_and_time_beijing"])
    add("capeling_reference_figure1","Capeling_Capeling_Figure_1_Code.Rmd",GITHUB+"/Capeling_Figure_1_Code.Rmd",REV,
        "document lineage vocabulary and object metadata fields","injury samples",
        "final_annotations, injury controls, epithelial lineages",p["date_and_time_beijing"])
    add("capeling_reference_label_method","Capeling_Injured_Organoid_Processing.rmd",
        GITHUB+"/Injured_Organoid_Processing.rmd",REV,"verify project author workflow and check candidate control",
        "injury samples","demultiplex, untreated controls, transfer anchors and curated cluster calls",
        p["date_and_time_beijing"])
    add("qualifying_reference_keys","qualified_control_cells.csv",p["reference"]["archive_url"],"derived",
        "only cells used by frozen normal reference","3264 eligible cells from three donors",
        "ref_cell, library source, author donor, singlet, final_annotations and coarse class",p["date_and_time_beijing"])
    add("reference_raw_counts_panel","extracted/control_panel.csv.gz",p["reference"]["archive_url"],"derived",
        "integer RNA counts extracted from frozen reference","same 3264 control cells",
        "ref_cell plus retained candidate RNA gene rows for typing",now())
    write(TAB/"reference_source_receipts.csv",rows)
    print("REFERENCE_SOURCES",len(rows))

if __name__=="__main__":
    main()
