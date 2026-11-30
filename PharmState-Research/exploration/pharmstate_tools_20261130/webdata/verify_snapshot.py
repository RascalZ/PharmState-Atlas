"""Verify tool payloads against source tables, via local release files or the running API."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import math
from collections import Counter
from pathlib import Path
from statistics import mean
from urllib.request import Request, urlopen

ROOT = Path(__file__).resolve().parents[4]
OUT = Path(__file__).resolve().parent
SNAP = ROOT / "PharmState Atlas/analysis-data/snapshot"
BASE = "http://127.0.0.1:4177/api/tools/"
MANIFEST = json.loads((SNAP/"manifest.json").read_bytes())


def check(ok, message):
    if not ok:
        raise ValueError(message)


def rho(x,y):
    # Direct independent average-rank implementation for the small donor samples.
    def ranks(values):
        ordered = sorted(values)
        return [mean(i for i, a in enumerate(ordered,1) if a==v) for v in values]
    a,b = ranks(x),ranks(y)
    a,b = [v-mean(a) for v in a],[v-mean(b) for v in b]
    den = math.sqrt(sum(i*i for i in a)*sum(i*i for i in b))
    return sum(i*j for i,j in zip(a,b))/den if den else None


def numeric_equal(a,b):
    return a is None and b is None or a is not None and b is not None and math.isclose(float(a),float(b),abs_tol=1e-11,rel_tol=1e-10)


def audit(use_http):
    def get(path):
        with urlopen(Request(BASE+path,headers={"Accept-Encoding":"identity"}),timeout=30) as response:
            return response.read()
    source_data = {}
    for key, m in MANIFEST["sources"].items():
        source = Path(m["path"])
        if source.parts[0] == "LumenAtlas":
            source = Path("PharmState Atlas", *source.parts[1:])
        elif source.parts[0] == "ODRP修正_20261104":
            source = Path("PharmState-Research", *source.parts[1:])
        data = get("sources/"+key) if use_http else (ROOT/source).read_bytes()
        check(hashlib.sha256(data).hexdigest()==m["sha256"], key+" source digest")
        if m["filename"].endswith(".gz"):
            data = gzip.decompress(data)
        source_data[key] = (list(csv.DictReader(io.StringIO(data.decode("utf-8-sig"))))
                            if ".csv" in m["filename"] else json.loads(data))
    payloads = {}
    for tool, m in MANIFEST["files"].items():
        raw = get(tool) if use_http else gzip.decompress((SNAP/m["filename"]).read_bytes())
        check(hashlib.sha256(raw).hexdigest()==m["sha256"],tool+" payload digest")
        payloads[tool]=json.loads(raw)
    hall=payloads["pathways"]["hallmark"]
    pathways=source_data["historical-pathways"]
    archive_rows=set()
    for c in hall["comparisons"]:
        for r in c["rows"]:
            i=r["sourceRow"]
            old=pathways[i-2]
            check(i not in archive_rows and old["analysis_id"]==c["analysisId"] and old["mode"]==c["background"]
                  and old["pathway"]==r["pathway"] and float(old["NES"])==r["nes"] and float(old["padj"])==r["qWithin"]
                  and float(old["pooled_family_FDR"])==r["qFamily"],"Archive row mismatch")
            archive_rows.add(i)
    check(len(archive_rows)==len(pathways)==8199,"Incomplete historical source coverage")
    case=payloads["pathways"]["case"]
    groups=payloads["paired-response"]["series"]
    censor=set()
    checked=0
    rank_groups=0
    for group in groups:
        units={}
        for point in group["points"]:
            item=source_data[point["sourceKey"]][point["sourceRow"]-2]
            score=source_data[point["scoreSourceKey"]][point["scoreRow"]-2]
            col={"LD50":"LD50_nM_value_or_lower_bound","viability_AUC":"auc_median"}.get(group["endpoint"],group["endpoint"])
            xp="effect" if group["predictor"]=="repair_depth_cycle" else group["predictor"]
            line=item.get("pdo_id",item.get("pdo"))
            check(line==point["line"] and float(item[col])==point["y"] and
                  numeric_equal(score[xp],point["x"]),"Pair source row mismatch")
            check(group["drug"]==item.get("drug","irinotecan") and not (group["study"]=="krieger" and group["drug"]==""),
                  "Drug key mismatch")
            if point["censored"]:
                check(group["endpoint"]=="LD50" and item["LD50_right_censored"]=="True","Right censoring mismatch")
                censor.add((group["drug"],line))
            units.setdefault(point["donor"],[]).append(point)
            checked+=1
        if any(p["censored"] for p in group["points"]):
            check(group["rho"] is None and group["ci"] is None,"Right-censored series has ordinary rank summary")
        elif len(units)>=3:
            xx=[mean(p["x"] for p in pts) for pts in units.values()]
            yy=[mean(p["y"] for p in pts) for pts in units.values()]
            check(numeric_equal(rho(xx,yy),group["rho"]),"Independent Spearman differs")
            rank_groups+=1
    check(len(censor)==39 and len(groups)==(68 if case["status"]=="available" else 67),"Unexpected release counts")
    source_rows=Counter()
    if case["status"]=="available":
        for d in case["donors"]:
            row=source_data[d["sourceKey"]][d["sourceRow"]-2]
            check(row["study"]==d["study"] and row["unit"]==d["unit"] and row["geneset"]==d["geneset"]
                  and row["model"]==d["model"] and numeric_equal(row["effect"] or None,d["effect"]),
                  "Case donor mismatch")
            source_rows[d["study"]]+=1
        check(sum(source_rows.values())==126,"Incomplete donor coverage")
        for row in case.get("controls",[]):
            sets=[r for r in source_data["case-paired-reference"] if r["study"]==row["study"]
                  and (row["reference"]!="fixed" or int(r["overlap_n"])==0)]
            complete=[r for r in sets if r["complete"]=="True"]
            ge=sum(float(r["control"])>=float(r["real"]) for r in complete)
            le=sum(float(r["control"])<=float(r["real"]) for r in complete)
            check((len(sets),len(complete),ge,le)==(row["member_qualified"],row["complete"],row["ge"],row["le"]),
                  "Matched-reference denominator or rank changed")
    return {"mode":"http" if use_http else "files","version":MANIFEST["version"],"sources_verified":len(source_data),
            "archive_records":len(archive_rows),"archive_comparisons":len(hall["comparisons"]),
            "paired_series":len(groups),"display_point_occurrences":checked,"censored_line_drug_records":len(censor),
            "rank_summaries_independently_checked":rank_groups,"case_status":case["status"],
            "case_donor_model_gene_set_rows":dict(source_rows),"reference_rows":len(case.get("controls",[])),
            "status":"checked against sources"}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--http",action="store_true")
    args=parser.parse_args()
    result=audit(args.http)
    text=json.dumps(result,ensure_ascii=False,indent=2)+"\n"
    (OUT/("http_checks.json" if args.http else "file_checks.json")).write_text(text,encoding="utf-8")
    print(text)

