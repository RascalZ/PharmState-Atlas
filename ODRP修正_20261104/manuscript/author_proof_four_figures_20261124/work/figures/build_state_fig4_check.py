"""Check Figure 4's delivered SVG coordinates against the frozen numeric tables."""
import csv
import hashlib
import json
import re
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path

from PIL import Image


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
STEM = HERE / "Fig4_oxaliplatin_state_response"
SVG = ET.parse(STEM.with_suffix(".svg")).getroot()
GROUPS = {node.get("id"):node for node in SVG.iter() if node.get("id")}
PANELS = {letter:GROUPS[f"axes_{i}"] for i,letter in enumerate("ABCDEFG",1)}
MEASUREMENTS = {"occurrence_markers":0,"assay_markers":0,"rho_markers":0,"interval_endpoints":0}
MAX_ERROR = {}


def rows(path):
    with path.open(encoding="utf-8-sig",newline="") as stream:
        return list(csv.DictReader(stream))


def frozen_export(name):
    exported = rows(HERE/name)
    original = rows(ROOT/exported[0]["source_file"])
    for row in exported:
        source = original[int(row["source_row"])-2]
        assert all(row[k] == v for k,v in source.items()), (name,row["source_row"])
    return exported


def point(group):
    mark = group.find(".//{*}use")
    return float(mark.get("x")),float(mark.get("y"))


def scale(panel,x,y,xlim,ylim):
    clipped = next(n for n in PANELS[panel].iter() if n.get("clip-path"))
    clip_id = re.fullmatch(r"url\(#(.+)\)",clipped.get("clip-path"))[1]
    rect = GROUPS[clip_id].find("{*}rect")
    left,top,width,height = (float(rect.get(a)) for a in ("x","y","width","height"))
    return xlim[0]+(x-left)/width*(xlim[1]-xlim[0]), ylim[1]-(y-top)/height*(ylim[1]-ylim[0])


def check_xy(panel,xy,expected):
    error = max(abs(a-b) for a,b in zip(xy,expected))
    assert error < 2e-5, (panel,xy,expected,error)
    MAX_ERROR[panel] = max(MAX_ERROR.get(panel,0),error)


def main():
    occ = frozen_export("Fig4ABCD_source.csv")
    assert len(occ)==32
    for letter in "ABCD":
        subset = sorted((r for r in occ if r["panel"]==letter),key=lambda r:r["donor_id"])
        for i,r in enumerate(subset):
            for g,kind in (("S","high"),("R","low")):
                gid = f"{letter}-{r['plot_donor']}-{kind}"
                if r["plot_flag"]=="HS":
                    assert gid not in GROUPS and r["events_"+g]=="" and r["n_"+g]==""
                    continue
                xy=scale(letter,*point(GROUPS[gid]),(-.7,26),(len(subset)-.55,-.55))
                expected=100*float(r["events_"+g])/float(r["n_"+g])
                check_xy(letter,xy,(expected,i))
                MEASUREMENTS["occurrence_markers"]+=1
    assert sum(r["plot_flag"]=="H0" for r in occ)==4 and sum(r["plot_flag"]=="HS" for r in occ)==1

    arm_specs=(("E","proliferation_inhibition_AUC",(-.022,.307)),("F","death_AUC",(-.113,.106)))
    for r in frozen_export("Fig4EF_source.csv"):
        for letter,ep,ylim in arm_specs:
            for method,suffix in (("ucell_signed","ucell"),("bcs","bcs")):
                gid=f"{letter}-{r['pdo_id']}-{suffix}"
                xy=scale(letter,*point(GROUPS[gid]),(-2.4,25.6),ylim)
                check_xy(letter,xy,(float(r[method+"_difference_pp"]),float(r[ep])))
                MEASUREMENTS["assay_markers"]+=1

    for r in frozen_export("Fig4G_source.csv"):
        method,ep = r["method"],r["endpoint"]
        i = (2 if ep=="death_AUC" else 0)+(method=="bcs")
        gid=f"G-{ep}-{method}"
        xy=scale("G",*point(GROUPS[gid+"-rho"]),(-1,1),(3.5,-.5))
        check_xy("G",xy,(float(r["rho"]),i))
        MEASUREMENTS["rho_markers"]+=1
        path=GROUPS[gid+"-interval"].find("{*}path").get("d")
        coords=list(map(float,re.findall(r"[-\d.]+",path)))
        assert len(coords)==4
        for j,k in enumerate(("bootstrap_95_lower","bootstrap_95_upper")):
            xy=scale("G",*coords[2*j:2*j+2],(-1,1),(3.5,-.5))
            check_xy("G",xy,(float(r[k]),i))
            MEASUREMENTS["interval_endpoints"]+=1

    assert list(MEASUREMENTS.values())==[62,44,4,8]
    assert len(SVG.findall(".//{*}image"))==0
    labels=[el.text or "" for el in SVG.findall(".//{*}text")]
    assert all(m in labels for m in "ABCDEFG") and "H0" in labels and "HS" in labels
    pdf=STEM.with_suffix(".pdf")
    raw=subprocess.check_output(["pdftotext","-enc","UTF-8",str(pdf),"-"]).decode("utf-8")
    for term in ("159","158","GPX1","20,000","Spearman"):
        assert term in raw,term
    image_list=subprocess.check_output(["pdfimages","-list",str(pdf)]).decode("utf-8",errors="replace")
    assert not re.search(r"(?m)^\s*\d+\s+\d+\s+image",image_list)
    with Image.open(STEM.with_suffix(".png")) as im:
        size, dpi=im.size,im.info["dpi"]
        assert min(dpi)>349 and size==(2273,2921)
        im.verify()
    result={"print_size_mm":[165,212],"png_pixels":size,"png_dpi":dpi,
            "svg_text_elements":len(labels),"svg_images":0,"pdf_raster_images":0,
            "geometry_readback":MEASUREMENTS,"max_coordinate_errors_data_units":MAX_ERROR,
            "conditional_single_group_zero_rows":4,"support_hold_rows":1,
            "output_sha256":{ext:hashlib.sha256(STEM.with_suffix("."+ext).read_bytes()).hexdigest()
                             for ext in ("png","pdf","svg")}}
    (HERE/"Fig4_verification.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(result["geometry_readback"]))


if __name__=="__main__":
    main()

