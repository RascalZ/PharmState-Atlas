"""Qualify and score only the authored, donor-paired normal PDO RNA exports."""
import argparse
from common import *
from qualify_crc import read_counts
from score_crc import write_outcome_inputs

ROOT = INPUT/"normal_scoring"
QFILE = "eligibility.json"
SFILE = "scoring_receipt.json"


def qualify(u,identity,folder,sig,programs):
    status,why = assess_download(u.normal_h5_file)
    path = PUBLIC/u.normal_h5_file
    report = {"donor":u.donor,"donor_id":u.donor_id,"unit_id":u.normal_unit,"dataset_id":"GSE294559",
              "gsm_GEX":u.normal_GEX_gsm,"gsm_ATAC":u.normal_ATAC_gsm,
              "rna_barcode_namespace":identity.rna_barcode_namespace,
              "identity_status":identity.identity_status,"matrix_source":loc(path),
              "eligibility":"HOLD","coverage":[]}
    if identity.identity_status!="PASS":
        report["reason"] = identity.identity_reason
        return report
    if not status:
        report["reason"] = why
        return report
    try:
        _,genes,barcodes,depth,ids,r = read_counts(path)
        assert len(set(barcodes))==r["nuclei_native"] and r["GEX_genome"]=="hg38"
    except (AssertionError,ValueError,OSError,RuntimeError,KeyError) as exc:
        report["reason"] = "native_GEX_qualification: "+(str(exc) or type(exc).__name__)
        return report
    report |= r
    report["matrix_sha256"] = load(download_receipt(u.normal_h5_file))["sha256"]
    coverage = set(genes)
    for group,entries in (("cycle_program",programs),(SIGID,{k:sig[k] for k in ("up","down")})):
        for k,l in entries.items():
            absent = sorted(set(l)-coverage)
            matched = len(l)-len(absent)
            passes = not absent if group=="cycle_program" else matched>=200
            report["coverage"].append({"item_id":group,"version_or_arm":k,"expected":len(l),"unique_matches":matched,
                                       "missing":"|".join(absent),"status":"PASS" if passes else "HOLD"})
    if r["nuclei_positive_RNA"]<400:
        report["reason"] = "positive_RNA_nuclei_lt400"
    elif any(c["status"]=="HOLD" and c["item_id"]==SIGID for c in report["coverage"]):
        report["reason"] = "fixed_signature_arm_coverage_HOLD"
    else:
        ok = all(c["status"]=="PASS" for c in report["coverage"])
        report["eligibility"] = "PASS" if ok else "PARTIAL"
        report["reason"] = "" if ok else "fixed_cycle_version_coverage_HOLD"
    z = pd.DataFrame({"barcode":barcodes,"rna_namespace":identity.rna_barcode_namespace,"GEX_UMI":depth})
    z.to_csv(folder/"native_rna_depth.csv.gz",index=False,compression={"method":"gzip","mtime":0})
    return report


def score(q,folder,sig,programs):
    from types import SimpleNamespace
    if q["eligibility"] not in ("PASS","PARTIAL"):
        return {"status":"HOLD","reason":q["reason"]}
    r = folder/SFILE
    case = folder/"cells.csv.gz"
    if case.is_file() and r.is_file():
        s = load(r)
        if (s["status"]=="PASS" and s["input_sha256"]==q["matrix_sha256"]
                and s["case_sha256"]==sha(case) and s["protocol_sha256"]==sha(PROTOCOL)):
            return s
    cov = pd.DataFrame(q["coverage"]).set_index(["item_id","version_or_arm"],verify_integrity=True)
    try:
        rec,groups,ol = write_outcome_inputs(SimpleNamespace(**q),folder,cov,{SIGID:sig},programs)
    except (RuntimeError,AssertionError,OSError,ValueError,KeyError) as exc:
        return {"status":"HOLD","reason":"score_adapter: "+(str(exc) or type(exc).__name__)}
    rec |= {"case_file":rel(case),"groups":groups,"overlap":ol,"protocol_sha256":sha(PROTOCOL)}
    # The original adapter uses missing cutoffs for held groups. Convert them to JSON null.
    for g in rec["groups"]+rec["overlap"]:
        for k,v in g.items():
            if isinstance(v,(float,np.floating)) and not np.isfinite(v):
                g[k] = None
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage",choices=("qualify","score","all","report"))
    ap.add_argument("--donor",action="append")
    args = ap.parse_args()
    frozen()
    identities = read(ASSIGNED).set_index("unit_id",verify_integrity=True)
    sig, = [z for z in load(IND/"assets/drug_signatures.json") if z["signature_id"]==SIGID]
    stem, = [z for z in load(PILOT/"assets/drug_signatures.json") if z["signature_id"]==SIGID]
    assert sig["study"]==stem["study"]=="GDSC" and sig["measured_drug"]=="irinotecan"
    assert all(set(sig[x])==set(stem[x]) for x in ("up","down"))
    p = load(IND/"assets/proposed_program_gene_sets.json")["cycle_program"]
    programs = {v:p[v] for v in (REDUCED,VERSION)}
    assert [len(z) for z in programs.values()]==[164,312]
    for u in ordered_roster().itertuples(index=False):
        if args.donor and u.donor not in args.donor:
            continue
        folder = ROOT/u.normal_unit
        if args.stage in ("qualify","all"):
            folder.mkdir(parents=True,exist_ok=True)
            q = qualify(u,identities.loc[u.normal_unit],folder,sig,programs)
            save(folder/QFILE,q)
            print("NORMAL_INPUT",u.donor,q["eligibility"],q.get("nuclei_native"),q["reason"],flush=True)
        if args.stage in ("score","all"):
            q = load(folder/QFILE)
            z = score(q,folder,sig,programs)
            save(folder/SFILE,z)
            print("NORMAL_SCORE",u.donor,z["status"],z.get("reason",""),flush=True)
    if args.stage=="report" or (args.stage=="all" and not args.donor):
        qualification,coverage,labels,cases = [],[],[],[]
        for u in ordered_roster().itertuples(index=False):
            folder = ROOT/u.normal_unit
            default = {"donor":u.donor,"donor_id":u.donor_id,"unit_id":u.normal_unit,
                       "dataset_id":"GSE294559","gsm_GEX":u.normal_GEX_gsm,"gsm_ATAC":u.normal_ATAC_gsm,
                       "eligibility":"HOLD","reason":"qualification_not_available","coverage":[]}
            q = load(folder/QFILE) if (folder/QFILE).is_file() else default
            phy = {k:v for k,v in q.items() if k!="coverage"}
            id = {k:q[k] for k in ("donor","donor_id","unit_id","dataset_id","gsm_GEX")}
            qualification.append(phy)
            coverage.extend(id|c for c in q["coverage"])
            s = load(folder/SFILE) if (folder/SFILE).is_file() else {"status":"HOLD","reason":"score_not_available"}
            labels.extend(id|g for g in s.get("groups",[]))
            cases.append(id|{"status":s["status"],"reason":s.get("reason",""),"case_file":s.get("case_file"),
                             "case_sha256":s.get("case_sha256"),"n_scored_input":s.get("n_scoring_nuclei"),
                             "n_input_nuclei":q.get("nuclei_native"),"matrix_source":q.get("matrix_source"),
                             "matrix_sha256":q.get("matrix_sha256"),"scoring_receipt":rel(folder/SFILE)})
        write(TABLE/"normal_input_qualification.csv",qualification)
        write(TABLE/"normal_fixed_coverage.csv",pd.DataFrame(coverage,columns=[
            "donor","donor_id","unit_id","dataset_id","gsm_GEX","item_id","version_or_arm","expected","unique_matches","missing","status"]))
        write(TABLE/"normal_groups.csv",pd.DataFrame(labels,columns=[
            "donor","donor_id","unit_id","dataset_id","gsm_GEX","signature_id","method","status",
            "n_finite","n_S","n_R","n_boundary","n_zero","n_distinct","q_low","q_high","n_middle","n_not_scored","n_unclassified_finite"]))
        write(INPUT/"normal_case_index.csv",cases)
        event("normal_score","complete_or_held",f"{sum(x['status']=='PASS' for x in cases)}/9 eligible normal donor case files",
              ("statistical-analysis",))


if __name__=="__main__":
    main()
