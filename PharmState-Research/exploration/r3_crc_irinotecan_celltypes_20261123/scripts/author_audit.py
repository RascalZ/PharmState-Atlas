"""Audit public author deposits and deliver the original author-match denominators."""
from collections import Counter
import gzip
import re
import xml.etree.ElementTree as ET
import zipfile

from common import *

AUTHOR=IN/"author"
REF=IN/"reference"
PW="https://pmc-oa-opendata.s3.amazonaws.com"
YU="https://pmc.ncbi.nlm.nih.gov/articles/PMC12541563/"
GEO="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE294559"
FTP="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE294nnn/GSE294559"
REV="185b35adee82c3582cef1b6246aeaf9c79637ff3"
GIT="https://github.com/zhijunyuu/CRC/tree/"+REV
WANG="https://doi.org/10.1186/s13059-022-02673-3"
UHL="https://doi.org/10.15252/emmm.202114123"
CAP="https://doi.org/10.1038/s41467-025-68247-6"

def soft(path):
    fields={}
    item=None
    with gzip.open(path,"rt",encoding="utf-8") as f:
        for line in f:
            key,mid,value=line.rstrip().partition(" = ")
            if not mid:
                continue
            if key.startswith("^"):
                item=fields.setdefault((key,value),{})
            elif item is not None and key.startswith("!"):
                item.setdefault(key,[]).append(value)
    return fields

def package(path):
    return [(x.findtext("{*}Key"),int(x.findtext("{*}Size"))) for x in ET.parse(path).getroot().findall("{*}Contents")]

def xlsx_cells(path):
    n="{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    with zipfile.ZipFile(path) as z:
        shared=["".join(t.text or "" for t in e.iter(n+"t")) for e in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        rows=[]
        for row in ET.fromstring(z.read("xl/worksheets/sheet1.xml")).iter(n+"row"):
            vals={}
            for cell in row:
                pos=cell.get("r")
                v=cell.findtext(n+"v")
                if pos and v is not None:
                    vals[re.match(r"[A-Z]+",pos)[0]]=shared[int(v)] if cell.get("t")=="s" else v
            rows.append(vals)
    return pd.DataFrame(rows[1:]).rename(columns=rows[0])

def main():
    fixed()
    native=read(TAB/"native_axes.csv").set_index("unit_id",verify_integrity=True)
    cases=read(TAB/"baseline_replay.csv")
    cases=cases[cases.version.eq(VERSIONS[0])].copy()
    assert len(cases)==36 and cases.exact_archived_ids.all()
    assert cases.signed_error.abs().max()<1e-10

    scope=[]
    def add(scope_id,name,path,url,sample,cols,decision,reason,version):
        info=attest(path)
        scope.append({"source_id":scope_id,"name":name,"source_url":url,"version":version,
            "retrieved_or_checked_beijing":now(),"sample_scope":sample,"available_fields":cols,
            "decision":decision,"reason":reason,"local_file":info["path"],
            "file_bytes":info["size"],"sha256":info["sha256"]})
    newsoft=AUTHOR/"GSE294559_family_current.soft.gz"
    old=soft(SOFT)
    geodata=soft(newsoft)
    assert geodata==old
    geo=geodata["^SERIES","GSE294559"]
    part=geo["!Series_supplementary_file"]
    gsm={"gsm":k[1] for k in geodata if k[0]=="^SAMPLE"}
    assert len([k for k in geodata if k[0]=="^SAMPLE"])==72 and len(part)==37
    assert sum(p.endswith(".h5") for p in part)==36 and sum(p.endswith("_RAW.tar") for p in part)==1
    files=read(AUTHOR/"GSE294559_RAW_filelist.txt",sep="\t")
    assert len(files)==73 and Counter(files["Type"])==Counter({"TSV":36,"TBI":36,"TAR":1})
    add("geo_series","GSE294559 public SOFT",newsoft,FTP+"/soft/GSE294559_family.soft.gz",
        "72 GSM, 36 H5 matrices, all 4 sources","sample/GSM, tissue, assay, donor, public matrix and fragment paths",
        "no subtype membership", "series H5 verifies sample and barcode; depot supplies no annotation table","GSE294559")
    add("geo_tar_index","Official GSE294559_RAW.tar member inventory",AUTHOR/"GSE294559_RAW_filelist.txt",
        FTP+"/suppl/filelist.txt","36 paired ATAC libraries from all four origins",
        "72 entries: 36 fragment tables and 36 indexes","no subtype membership",
        "TSV names are ATAC fragment records; TBI names are indices","GSE294559 GEO filelist")

    tree_file=AUTHOR/"github_latest_tree.json"
    z=load(tree_file)
    parts={r["path"]:r for r in z["tree"] if r["type"]=="blob"}
    assert z["sha"]==REV and not z["truncated"]
    assert set(Path(k).suffix.lower() for k in parts)<={".md",".sh",".r"}
    add("author_git","Pinned author code tree and current HEAD",tree_file,GIT,"all model sources",
        f"{len(parts)} shell/R/README files","no subtype membership","tree has no RDS, cluster membership or barcode label files",REV)
    for id,f,content,reason in [
        ("rna","05_single_rds_snRNA.r","per_barcode_metrics; corrected count matrix; Vireo donor_ids; library; writes per-library RDS",
         "no manual subtype assignments; paths require original QC and demultiplex outputs"),
        ("wnn","07_integrate_snRNA_snATAC.r","filtered merged_rna.rds, merged_atac.rds; writes wnn.rds",
         "depends on non-deposited filtered merged inputs and offers no final manual cluster→label mapping"),
        ("nmf","08_NMF_snRNA.r","NMF gene and factor outputs for T-PDO; continuous state programs",
         "MP1 proliferation defined; mixed state programs are not independent type labels"),
        ("anchor","12_anchor_based_celltype_prediction.r","expects ref.rds and query.rds; predicted.cell_types panels",
         "required input objects and the author reference subtype key are absent from the public tree")
    ]:
        path=AUTHOR/f
        raw=path.read_bytes()
        assert hashlib.sha1(f"blob {len(raw)}\0".encode()+raw).hexdigest()==parts["scripts/"+f]["sha"]
        add(id,f,path,GIT+"/scripts/"+f,"code inputs and processed object references",content,
            "author recreation blocked",reason,REV)
    releases=load(AUTHOR/"github_releases.json")
    assert releases==[]
    add("releases","Author GitHub release listing",AUTHOR/"github_releases.json",
        "https://api.github.com/repos/zhijunyuu/CRC/releases?per_page=100","public release attachments","empty release list",
        "no subtype membership","no release asset with processed object","2026-11-23")
    names=dict(package(AUTHOR/"PMC12541563_listing.xml"))
    assert [n for n in names if "-s00" in n]==["PMC12541563.1/IJC-157-2619-s001.pdf"]
    add("pmc_files","PMC open-access article file list",AUTHOR/"PMC12541563_listing.xml",
        PW+"/?list-type=2&prefix=PMC12541563","article and supplements","one supplemental PDF plus article and figure representations",
        "no subtype membership","no metadata download in article archive","PMC12541563.1")
    add("paper","Yu et al. article, Figures 4–5 and S6",AUTHOR/"PMC12541563.xml",YU,
        "matched tumor, normal primary tissue and organoid samples",
        "N-PDO manual labels and distinct normal-primary-to-N prediction; T-PDO differentiation/NMF and N-PDO-to-T prediction",
        "aggregate and provenance only","Figure counts and UMAPs do not encode native barcodes. Author-predicted T cell types used N-PDO reference.",
        "PMC12541563.1 / DOI 10.1002/ijc.70103")
    supp=MULTIOME/"inputs/public/Yu_2025_supplement.pdf"
    assert supp.stat().st_size==names["PMC12541563.1/IJC-157-2619-s001.pdf"]
    add("supplement","Yu et al. Supporting Information",supp,PW+"/PMC12541563.1/IJC-157-2619-s001.pdf",
        "including N-PDO Figs. S4, T-PDO S5/S6 and Multiome QC",
        "CellBender, DoubletFinder, Seurat and Leiden; manual QC and sample summaries; program markers and figures",
        "author recreation blocked","cell-level filter outputs and authoritative cluster member-to-type mapping are missing",
        "Data S1, PMC12541563.1")
    add("egastatement","Article data availability and controlled archive",AUTHOR/"PMC12541563.xml",YU+"#ijc70103-sec-0027",
        "EGAS00001008067 and EGAS00001008110","controlled raw sequence accessions",
        "identity evidence only","raw sequence accession does not provide author cell-type annotations in public release",
        "PMC12541563.1")
    d=read(AUTHOR/"scTraitReg_dataset_metadata.tsv.gz",sep="\t")
    subset=d[d.astype(str).apply(lambda col:col.str.contains("GSE294559",regex=False)).any(axis=1)]
    assert len(subset)>=2
    write(TAB/"sctraitreg_study_rows.csv",subset)
    add("sctraitreg","Third-party reanalysis dataset and vocabulary download",AUTHOR/"scTraitReg_download_manifest.json",
        "https://sctraitreg.bio/downloads/manifest.json","target GSE294559 and other accessions",
        "dataset summary, ontology vocabulary, TF-by-type result rows","no subtype membership",
        "public manifest provides summary tables, not source-GSM and native-barcode cell labels","scTraitReg, accessed 2026-11-23")
    add("sctraitreg_rows","scTraitReg public scRNA metadata",AUTHOR/"scTraitReg_dataset_metadata.tsv.gz",
        "https://sctraitreg.bio/downloads/files/scrna_dataset_metadata.tsv.gz","dataset rows including "+str(len(subset))+" GSE294559",
        "|".join(d.columns),"no subtype membership","dataset-level annotations and counts","scTraitReg 2026-11-23")

    ws=REF/"Wang_Table_S2.xlsx"
    wsdata=xlsx_cells(ws)
    assert len(wsdata)==4445 and wsdata.SingleCell.is_unique
    wsum=wsdata.groupby(["Original","Region","CellType"],dropna=False).size().reset_index(name="n_cells")
    write(TAB/"wang_external_label_scope.csv",wsum)
    add("wang_subtypes","Wang et al. Table S2 and linked GEO GSE120065",ws,WANG,
        "external tumour and adjacent-normal organoids and tissue; 4445 cells",
        "|".join(wsdata.columns)+" | Labels: "+"/".join(sorted(wsdata.CellType.dropna().unique())),
        "compartment only","separate epithelial/immune/stromal but no cell-keyed epithelial subtype truth in Table S2",
        "publication Table S2 / PMC9047329.1")
    for f in sorted(REF.glob("GSM50*_metadata.csv.gz")):
        m=read(f,sep="\t")
        gsm=f.name.split("_",1)[0]
        add("uhlitz_"+gsm,f.name,f,
            "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5075nnn/"+gsm+"/suppl/"+f.name,
            "external GSE166556 organoids "+str(len(m))+" cells","|".join(m.columns),
            "no independent epithelial subtype truth","metadata contain continuous signatures, phase and/or numbered clusters, no definitive subtype membership",
            gsm+" / DOI 10.15252/emmm.202114123")
    add("capeling","External normal colon PDO reference candidate",REF/"GSE313368_family.soft.gz",
        "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE313368","external normal organoids and records of separate tissues",
        "processed Seurat object links, library and culture metadata","reference candidate",
        "use after donor-level validation, masking the drug and cycle genes","GSE313368")
    write(TAB/"source_inventory.csv",scope)

    pos=[]
    for z in cases.itertuples(index=False):
        h=native.loc[z.unit_id]
        assert h.n_RNA_positive==z.old_n_input==h.n_native
        known=[z.actual_original_S,z.actual_original_R,z.original_middle,z.original_boundary_tie,
               z.original_unscored,z.original_unclassified_finite]
        assert sum(known)==z.old_n_input
        pos.append({"unit_id":z.unit_id,"donor":z.donor,"tissue":z.tissue,"method":z.method,
            "gsm":h.gsm,"library":h.library,"n_native":h.n_native,"n_scored_input":z.old_n_input,
            "n_finite":z.old_finite,"original_S":z.actual_original_S,"original_R":z.actual_original_R,
            "middle":z.original_middle,"boundary_tie":z.original_boundary_tie,"unscored":z.original_unscored,
            "unclassifiable_finite":z.original_unclassified_finite,"original_B_S":z.actual_support_S,
            "original_B_R":z.actual_support_R,"author_matched_all":0,"author_unmatched_all":h.n_native,
            "author_matched_B_S":0,"author_matched_B_R":0,
            "author_unmatched_B_S":z.actual_support_S,"author_unmatched_B_R":z.actual_support_R,
            "author_unmatched_fraction_B_S":1.0,"author_unmatched_fraction_B_R":1.0,
            "author_explicit_unclassified_observable":False,"label_status":"HOLD_NO_PUBLIC_KEYED_AUTHOR_SUBTYPES"})
    doc=TAB/"author_match_denominators.csv"
    write(doc,pos)
    save(CHECK/"author_gate.json",{"status":"HOLD_NO_PUBLIC_KEYED_AUTHOR_SUBTYPES","time_beijing":now(),
          "counts_precede_type_outcomes":True,"18_author_axes_verified":True,"positions":36,
          "inputs":[attest(TAB/"source_inventory.csv"),attest(doc)],"n_unique_author_matches":0,
          "raw_inventory":dict(Counter(files["Type"])),"n_series_GSM":72})
    record("author_label_audit","hold","Public record has no cell-keyed author subtype table; written 36 initial denominators",
           ("database-lookup",))
    print("AUTHOR_DENOMINATORS_WRITTEN",len(pos),sum(native.n_native),0,flush=True)

if __name__=="__main__":
    main()
