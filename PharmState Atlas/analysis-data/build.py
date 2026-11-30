"""Build the local-preview tool snapshots from the frozen tables. Requires NumPy."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import os
import statistics
import tempfile
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
REPAIR = PROJECT / "PharmState-Research"
EXPLORATION = REPAIR / "exploration"
HISTORY = EXPLORATION / "pdac_predicted_sr_20261105" / "summaries"
UTRECHT = EXPLORATION / "utrecht_irinotecan_bulk_pilot_20261124" / "tables"
CASE = EXPLORATION / "pharmstate_tools_20261130" / "case"
EVIDENCE = HERE.parent / "evidence"
VERSION = "pharmstate-tools-20261130"
RELEASE = "r1-table1-20261124-s6"
HASH = lambda data: hashlib.sha256(data).hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def as_number(value):
    if value is None or value in ("", "NA", "NaN", "nan"):
        return None
    x = float(value)
    require(math.isfinite(x), f"Non-finite numeric value {value!r}")
    return x


def as_bool(value):
    if str(value).strip().lower() in ("true", "1", "yes"):
        return True
    if str(value).strip().lower() in ("false", "0", "no"):
        return False
    raise ValueError(f"Invalid boolean {value!r}")


def unique(rows, fields):
    result = {}
    for row in rows:
        key = tuple(row[field] for field in fields)
        require(key not in result, f"Duplicate {fields}: {key}")
        result[key] = row
    return result


class FrozenTables:
    def __init__(self):
        self.sources = {}

    def read(self, key, path, expected=None):
        raw = path.read_bytes()
        digest = HASH(raw)
        if expected:
            require(digest == expected, f"Checksum mismatch: {path.name}")
        self.sources[key] = {
            "path": path.relative_to(PROJECT).as_posix(), "filename": path.name,
            "sha256": digest, "bytes": len(raw),
        }
        if path.suffix == ".json":
            return json.loads(raw.decode("utf-8-sig"))
        if path.suffix == ".gz":
            raw = gzip.decompress(raw)
        rows = list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"), newline="")))
        for i, row in enumerate(rows, start=2):
            row["_row"] = i
        self.sources[key]["rows"] = len(rows)
        return rows


def historical(tables):
    inventory = json.loads((HISTORY.parent/"delivery_manifest.json").read_text(encoding="utf-8-sig"))
    hashes = {f["path"]:f["sha256"] for f in inventory["files"]}
    models = tables.read("historical-models", HISTORY / "DE_status.csv", hashes["summaries/DE_status.csv"])
    archive = tables.read("historical-pathways", HISTORY / "all_pathways.csv.gz", hashes["summaries/all_pathways.csv.gz"])
    definitions = unique(models, ["analysis_id"])
    groups = {}
    for row in archive:
        key = row["analysis_id"], row["mode"]
        model = definitions[(key[0],)]
        require(model["status"] == "TESTED_EXPLORATORY" and model["signature_id"] == row["own_signature_id"]
                and model["drug"] == row["drug"] and model["family"] == row["family"], f"Model mismatch: {key}")
        if key not in groups:
            groups[key] = dict(id="::".join(key), analysisId=key[0], study="krieger", drug=row["drug"],
                               signature=model["signature_id"], origin=model["study"], method=model["method"],
                               family=row["family"], background=key[1], nDonors=int(model["n_pairs"]),
                               primary=as_bool(model["primary_signature"]), tail=float(model["tail_fraction"]),
                               stratum=model["stratum"], covariate=model["model_covariate"], rows=[])
        groups[key]["rows"].append(dict(pathway=row["pathway"], nes=as_number(row["NES"]), p=as_number(row["pval"]),
                                       qWithin=as_number(row["padj"]), qFamily=as_number(row["pooled_family_FDR"]),
                                       nGenes=int(row["size"]), nRankedGenes=int(row["n_ranked_genes"]),
                                       status=row["numerical_status"], sourceRow=row["_row"],
                                       leadingEdge=row["leadingEdge"].split(";") if row["leadingEdge"] else []))
    all_sets = {r["pathway"] for r in archive}
    require(len(all_sets) == 50 and len(groups) == 164 and len(archive) == 8199, "Historical release dimensions changed")
    for group in groups.values():
        tests = unique(group["rows"], ["pathway"])
        group["missingPathways"] = sorted(all_sets - {p for p, in tests})
    return dict(comparisons=list(groups.values()), source="all_pathways.csv.gz", sourceKey="historical-pathways",
                correction="qWithin is the adjusted P value for one fgsea comparison. qFamily applies Benjamini–Hochberg correction across drugs and pathways within the original analysis family and ranked background.",
                untested=[dict(analysisId=r["analysis_id"], drug=r["drug"], status=r["status"],
                               sourceRow=r["_row"]) for r in models if r["status"] != "TESTED_EXPLORATORY"])


def correlations(x, y):
    # Average tied ranks before each correlation, including within a bootstrap replicate.
    def centered_ranks(values):
        rank = ((values[:, :, None] > values[:, None, :]).sum(axis=2)
                + 0.5 * (values[:, :, None] == values[:, None, :]).sum(axis=2))
        return rank - rank.mean(axis=1, keepdims=True)
    a, b = centered_ranks(x), centered_ranks(y)
    ab = (a*b).sum(axis=1)
    denom = np.sqrt((a*a).sum(axis=1) * (b*b).sum(axis=1))
    return np.divide(ab, denom, out=np.full_like(ab, np.nan), where=denom > 0)


def donor_summary(points):
    if any(p["censored"] for p in points):
        return dict(rho=None, ci=None, summaryNote="Right-censored LD50 values are plotted at their lower bounds. Ordinary rank correlation is unavailable for this endpoint.")
    by_donor = defaultdict(list)
    for p in points:
        by_donor[p["donor"]].append((p["x"], p["y"]))
    xy = np.array([np.mean(by_donor[d], axis=0) for d in sorted(by_donor)], dtype=float)
    if len(xy) < 3:
        return dict(rho=None, ci=None, summaryNote="Too few evaluable donors.")
    x, y = xy.T
    rho = correlations(x[None, :], y[None, :])[0]
    if not np.isfinite(rho):
        return dict(rho=None, ci=None, summaryNote="At least one readout is constant.")
    # Preserve the supply of one observation per donor even when a donor has multiple lines.
    rng = np.random.default_rng(20261130)
    draws = rng.integers(len(x), size=(10000, len(x)))
    estimates = correlations(x[draws], y[draws])
    finite = estimates[np.isfinite(estimates)]
    ci = np.quantile(finite, [0.025, 0.975]).tolist() if len(finite) else None
    return dict(rho=float(rho), ci=ci, summaryNote=f"Donors receive equal weight. For donors with multiple lines, values on each axis are averaged across lines. "
                f"Spearman ρ with a descriptive 95% donor-bootstrap percentile interval ({len(finite):,}/10,000 resamples estimable).")


def evidence_table(tables, manifest, key):
    rec = manifest["sources"][key]
    table = tables.read(key, EVIDENCE / "sources" / rec["filename"], rec["sha256"])
    require(len(table) == rec["row_count"], f"Evidence source length changed: {key}")
    return table


def paired(tables):
    manifest = json.loads((EVIDENCE/"manifest.json").read_text(encoding="utf-8-sig"))
    require(manifest["publication_status"] == "local_preview" and manifest["release_id"] == RELEASE, "Incompatible release")
    scores = evidence_table(tables, manifest, "krieger-scores")
    responses = unique(evidence_table(tables, manifest, "krieger-response"), ["pdo_id", "drug"])
    signatures = unique(evidence_table(tables, manifest, "signature-definitions"), ["signature_id"])
    benchmark = unique(tables.read("krieger-frozen-pairs", REPAIR / "scoring/signature_validation_20261105/figure_source_72_pairs.csv"),
                       ["pdo_id", "drug"])
    require(set(responses) == set(benchmark) and len(responses) == 72, "Frozen primary pairing keys disagree")
    series = {}
    primary_verified = set()
    endpoint_info = [
        ("proliferation_inhibition_AUC", "proliferation_inhibition_AUC", "Proliferation-inhibition AUC", "AUC", "Higher values indicate greater growth inhibition"),
        ("death_AUC", "death_AUC", "Cell-death AUC", "AUC", "Higher values indicate greater cell death"),
        ("LD50", "LD50_nM_value_or_lower_bound", "Median lethal concentration (LD50)", "nM", "Higher values indicate that a higher concentration is required for 50% cell death"),
    ]
    unique(scores, ["pdo_id", "signature_id"])
    for s in scores:
        line, drug, signature = s["pdo_id"], s["drug"], s["signature_id"]
        r = responses[(line, drug)]
        d = signatures[(signature,)]
        require(d["measured_drug"] == drug and d["study"] == s["study"] and r["exposure_hours"] == "72", "Unverified source identity")
        primary = as_bool(s["primary_signature"])
        if primary:
            frozen = benchmark[(line, drug)]
            require((line, drug) not in primary_verified, "Duplicate primary signature")
            require(frozen["signature_id"] == signature and all(float(frozen[k]) == float(s[k]) for k in ("bcs","ucell_signed"))
                    and all(float(frozen[k]) == float(r[k]) for _, k, *_ in endpoint_info), "Frozen join differs")
            primary_verified.add((line, drug))
        for method, label in (("ucell_signed", "Median UCell signature score"), ("bcs", "Median Beyondcell signature score")):
            for endpoint, col, elabel, unit, direction in endpoint_info:
                key = (signature, method, endpoint)
                if key not in series:
                    series[key] = dict(study="krieger", drug=drug, signature=signature, origin=s["study"], primary=primary,
                                       predictor=method, predictorLabel=label, endpoint=endpoint, endpointLabel=elabel,
                                       unit=unit, direction=direction, exposure="72 hours", registered=12, points=[])
                series[key]["points"].append(dict(line=line, donor=line, x=as_number(s[method]), y=as_number(r[col]),
                    censored=endpoint=="LD50" and as_bool(r["LD50_right_censored"]),
                    scoreSource="PDO_signature_scores.csv", scoreSourceKey="krieger-scores", scoreRow=s["_row"],
                    source="measured_responses_pilot12.csv", sourceKey="krieger-response", sourceRow=r["_row"],
                    authorRows=f"{r['source_table']} · PDF page {r['source_pdf_page']} · {line} / {r['drug_name_source']}"))
    require(primary_verified == set(benchmark), "Incomplete primary pairing")
    result = list(series.values()) + [utrecht_series(tables, manifest)]
    for group in result:
        require(len(group["points"]) == group["registered"] and all(p["x"] is not None and p["y"] is not None for p in group["points"]), "Incomplete paired data")
        group.update(donor_summary(group["points"]))
    return result


def utrecht_series(tables, manifest):
    raw = evidence_table(tables, manifest, "utrecht-response")
    scores = unique(tables.read("utrecht-scores", UTRECHT/"blind_line_scores_19.csv"), ["pdo","donor","gsm"])
    endpoints = unique(tables.read("utrecht-medians", UTRECHT/"line_auc_medians_19.csv"), ["pdo","donor","gsm"])
    grouped = defaultdict(list)
    for row in raw:
        require(row["days"] == "6" and row["drug_id"] == "1088", "Unexpected Utrecht exposure")
        grouped[(row["pdo"],row["donor"],row["gsm"])].append(row)
    require(len(scores)==19 and len({d for _,d,_ in scores}) == 18 and set(scores)==set(endpoints)==set(grouped), "Utrecht identity mismatch")
    points = []
    for (line, donor, gsm), s in scores.items():
        key = (line,donor,gsm)
        end, replicates = endpoints[key], grouped[key]
        values = [float(r["published_AUC"]) for r in replicates]
        source_rows = {r["s2b_row"] for r in replicates}
        require(math.isclose(statistics.median(values), float(end["auc_median"]), rel_tol=1e-14, abs_tol=1e-15) and
                source_rows == set(end["s2b_rows"].split("|")) == set(s["s2b_rows"].split("|")), "Utrecht S2b verification failed")
        points.append(dict(line=line,donor=donor,x=float(s["signature_rank"]),y=float(end["auc_median"]),censored=False,
                           scoreSource="blind_line_scores_19.csv",scoreSourceKey="utrecht-scores",scoreRow=s["_row"],
                           source="line_auc_medians_19.csv",sourceKey="utrecht-medians",sourceRow=end["_row"],
                           authorRows="S2b rows "+", ".join(sorted(source_rows,key=int))+" · "+gsm, repeats=len(replicates)))
    return dict(study="gse64392",drug="irinotecan",signature="sig-20898",origin="GDSC",primary=True,predictor="signature_rank",
                predictorLabel="Whole-line microarray signature rank difference",endpoint="viability_AUC",endpointLabel="Relative viability AUC (within-line median)",
                unit="AUC",direction="Higher values indicate greater residual viability",exposure="6 days",registered=19,points=points)


def case_table(tables, filename, numbers=(), bools=()):
    key = "case-"+Path(filename).stem.replace("_","-")
    rows = tables.read(key, CASE / filename)
    for row in rows:
        row["sourceRow"] = row.pop("_row")
        row["sourceKey"] = key
        for field in numbers:
            row[field] = as_number(row[field])
        for field in bools:
            row[field] = as_bool(row[field])
    return rows


def new_case(tables, series):
    tables.read("case-protocol", CASE/"protocol.json")
    tables.read("case-support", CASE/"support_audit.csv")
    tables.read("case-leave-one-out", CASE/"leave_one_donor_out.csv")
    tables.read("case-stage-change", CASE/"stage_change.csv")
    donors = case_table(tables,"donor_effects.csv","high_n low_n n_genes effect".split())
    summaries = case_table(tables,"study_effects.csv","n_registered n_eligible high_n low_n mean ci_low ci_high loo_min loo_max n_positive".split())
    genes = case_table(tables,"coverage.csv",bools="in_signature in_cycle measured_all_units primary full common".split())
    pairs = case_table(tables,"auc_pairs.csv",numbers=["effect","auc","source_row","exposure_hours"])
    stats = case_table(tables,"auc_summary.csv",numbers=["n_pairs","rho","ci_low","ci_high"])
    unique(donors, ["study","donor","unit","geneset","model"])
    unique(genes, ["study","gene"])
    unique(pairs, ["donor","unit"])
    effects = {(d["study"], d["donor"]):d for d in donors if d["geneset"]=="primary" and d["model"]=="depth_cycle"}
    by_group = defaultdict(list)
    for row in donors:
        by_group[row["study"],row["geneset"],row["model"]].append(row)
    for row in summaries:
        cohort = by_group[row["study"],row["geneset"],row["model"]]
        finite = [r["effect"] for r in cohort if r["effect"] is not None]
        require(len(cohort)==row["n_registered"] and len(finite)==row["n_eligible"], "Case donor count mismatch")
        if finite:
            require(math.isclose(statistics.mean(finite),row["mean"],rel_tol=1e-8,abs_tol=1e-10),"Case donor mean mismatch")
    reference = next(s for s in series if s["study"]=="krieger" and s["drug"]=="irinotecan" and s["primary"] and
                     s["predictor"]=="ucell_signed" and s["endpoint"]=="proliferation_inhibition_AUC")
    by_line = {p["line"]:p for p in reference["points"]}
    points = []
    for pair in pairs:
        if pair["effect"] is None or pair["auc"] is None:
            continue
        donor = pair["donor"]
        r = by_line[donor]
        e = effects["krieger", donor]
        require(math.isclose(pair["effect"],e["effect"],abs_tol=1e-9) and pair["auc"]==r["y"]
                and pair["exposure_hours"]==72 and pair["source_row"]==r["sourceRow"], "Case paired record mismatch")
        points.append(dict(r, x=pair["effect"],scoreSource="donor_effects.csv",scoreSourceKey=e["sourceKey"],scoreRow=e["sourceRow"]))
    require(len(stats)==1 and len(pairs)==reference["registered"] and len(points)==stats[0]["n_pairs"], "Case endpoint count mismatch")
    if len(points)>=3:
        check = donor_summary(points)["rho"]
        reported = stats[0]["rho"]
        require((check is None and reported is None) or
                (check is not None and reported is not None and math.isclose(check,reported,abs_tol=1e-8)),
                "Case rank correlation mismatch")
    ci = [stats[0]["ci_low"],stats[0]["ci_high"]]
    series.append(dict(reference,predictor="repair_depth_cycle",predictorLabel="DNA repair expression difference (overlap removed, depth- and cycle-adjusted)",
                       points=points,rho=stats[0]["rho"],ci=ci if None not in ci else None,
                       excluded=[dict(line=r["unit"],donor=r["donor"],reason=r["reason"],
                                      sourceRow=r["sourceRow"]) for r in pairs if r["effect"] is None],
                       registrationSourceKey="case-auc-pairs",
                       summaryNote="Prespecified same-line irinotecan comparison. The correlation and descriptive interval come from the donor-level analysis."))
    source_keys = dict(donors="case-donor-effects",summaries="case-study-effects",genes="case-coverage",
                       protocol="case-protocol",support="case-support",loo="case-leave-one-out",
                       change="case-stage-change",pairs="case-auc-pairs",auc="case-auc-summary")
    controls_dir = CASE.parent/"controls"
    controls = []
    if (controls_dir/"reference_summary.csv").is_file():
        rows = tables.read("case-controls",controls_dir/"reference_summary.csv")
        for r in rows:
            key = r.pop("_row")
            row = dict(r,sourceRow=key,sourceKey="case-controls")
            for field in ("planned","match_pass","member_qualified","real_units","complete","ge","le","median_difference","smoothed_upper"):
                row[field] = as_number(r[field])
            row["limited"] = as_bool(r["limited"])
            require(0 <= row["ge"] <= row["complete"] <= row["planned"] and
                    0 <= row["le"] <= row["complete"],"Invalid matched-control denominator")
            controls.append(row)
        source_keys["controls"] = "case-controls"
        for name in ("bank_membership","paired_reference"):
            key = "case-"+name.replace("_","-")
            tables.read(key,controls_dir/(name+".csv"))
            source_keys[name]=key
    return dict(status="available",note="Irinotecan sig-20898 · Expression difference between concordant high and low groups within tumor culture lines.",
                donors=donors,summaries=summaries,genes=genes,sourceKeys=source_keys,controls=controls)


def encode(obj):
    return json.dumps(obj, ensure_ascii=False, allow_nan=False, separators=(",",":")).encode("utf-8")


def atomic_write(path, data):
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as out:
        tmp = Path(out.name)
        out.write(data)
    try:
        os.replace(tmp,path)
    finally:
        tmp.unlink(missing_ok=True)


def build(output, archive_only):
    tables = FrozenTables()
    series = paired(tables)
    archive = historical(tables)
    case = (dict(status="unavailable", note="Case study results are unavailable in this local preview.", donors=[], summaries=[], genes=[])
            if archive_only else new_case(tables,series))
    header = dict(version=VERSION, publicationStatus="local_preview", releaseId=RELEASE, language="en")
    payloads = {"pathways":dict(header,hallmark=archive,case=case),"paired-response":dict(header,series=series)}
    output.mkdir(parents=True,exist_ok=True)
    files = {}
    for key, obj in payloads.items():
        data = encode(obj)
        digest = HASH(data)
        filename = f"{key}-{digest[:16]}.json.gz"
        atomic_write(output/filename,gzip.compress(data,compresslevel=6,mtime=0))
        files[key] = dict(filename=filename, sha256=digest)
    atomic_write(output/"manifest.json",encode(dict(header,files=files,sources=tables.sources)))
    print(f"{VERSION}: {len(archive['comparisons'])} historical comparisons, {len(series)} paired series, case {case['status']}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive-only",action="store_true",help="Build without the new case for a staging preview")
    parser.add_argument("--output", type=Path, default=HERE/"snapshot")
    args=parser.parse_args()
    build(args.output,args.archive_only)

