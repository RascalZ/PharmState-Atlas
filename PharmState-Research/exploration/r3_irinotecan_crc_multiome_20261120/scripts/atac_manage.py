"""Coordinate the label-blind fragment evidence and official motif score receipts."""
import argparse
from itertools import combinations
import subprocess

from common import *
from prepare_atac import ATAC,CONS,BED,FA,reference
from audit_P001_counts import main as independent_fragment_rows


def records():
    out = {}
    for u in ordered_roster().itertuples(index=False):
        path = ATAC/u.donor/"count_receipt.json"
        if path.exists():
            out[u.donor] = load(path)
    return out


def assignment():
    native = read(TABLE/"native_peak_axes.csv").set_index("donor")
    ids = read(ASSIGNED)
    roster = ordered_roster().set_index("donor")
    match = (ids[ids.tissue.eq("tumor")].set_index("donor").identity_status=="PASS").to_dict()
    tags = {u:set((ATAC/u/"barcodes.txt").read_text(encoding="ascii").splitlines()) for u in roster.index}
    recs = records()
    held = {u:[] for u in roster.index}
    audits = []
    for a,b in combinations(roster.index,2):
        both = recs.get(a,{}).get("status")==recs.get(b,{}).get("status")=="PASS"
        similar_axis = bool(native.at[a,"peak_axis_sha256"]==native.at[b,"peak_axis_sha256"])
        overlap = len(tags[a]&tags[b])
        same_gzip = recs[a]["sources"]["gz_sha256"]==recs[b]["sources"]["gz_sha256"] if both else None
        same_decoded = (recs[a]["decoded_crc32"],recs[a]["decoded_bytes"])==(
                recs[b]["decoded_crc32"],recs[b]["decoded_bytes"]) if both else None
        same_h5 = roster.at[a,"tumor_h5_sha256"]==roster.at[b,"tumor_h5_sha256"]
        conflict = overlap>0 and bool(same_h5 or same_gzip or same_decoded or similar_axis)
        if conflict:
            held[a].append(b)
            held[b].append(a)
        audits.append({"donor_1":a,"donor_2":b,"same_native_peak_axis":similar_axis,
                       "native_bare_barcodes_in_common":overlap,"same_H5_SHA256":same_h5,
                       "both_fragment_files_counted":both,"same_fragment_SHA256":same_gzip,
                       "same_decoded_CRC32_and_length":same_decoded,
                       "ambiguous_shared_barcode_scope":conflict})
    write(TABLE/"atac_pairwise_source_audit.csv",audits)
    for a in roster.index:
        z = recs.get(a,{})
        key = ((z["decoded_crc32"],z["decoded_bytes"]) if z.get("status")=="PASS" else None)
        other = [b for b,r in recs.items() if b!=a and r["status"]=="PASS" and
                  (r["decoded_crc32"],r["decoded_bytes"])==key]
        r = {"donor":a,"status":"HOLD","reason":"validated assigned fragments unavailable",
             "namespace":f'{roster.at[a,"tumor_GEX_gsm"]}::{roster.at[a,"tumor_GEX_library"]}',
             "assigned_ATAC_GSM":roster.at[a,"tumor_ATAC_gsm"],
             "same_decoded_content_other_donors":other,
             "other_conflicted_identity":held[a],"same_H5_barcode_axis_used":True,
             "n_native_RNA":int(native.at[a,"registered_RNA_nuclei"]),
             "n_fragment_with_assigned_barcode":z.get("n_with_fragment")}
        if not match.get(a,False):
            r["reason"] = "author assay / donor correspondence unavailable"
        elif held[a]:
            r["reason"] = "shared bare barcode in indistinguishable author source with "+",".join(held[a])
        elif z.get("status")=="PASS":
            if z["n_with_fragment"]>0:
                r["status"],r["reason"] = "PASS",""
            else:
                r["reason"] = "no exact author H5 barcode in validated standard chromosome fragment records"
        save(ATAC/a/"assignment_receipt.json",r)
    return held


def run_r(*args,log):
    with log.open("wb") as f:
        return subprocess.run([str(R),"--vanilla",*args],cwd=TASK,stdout=f,
                              stderr=subprocess.STDOUT,check=False).returncode


def scan():
    rec = CHECK/"motif_scan_provenance.json"
    if rec.exists():
        p = load(rec)
        if p["status"]=="PASS":
            check_attestation(p["assets"])
            if p["score_code_sha256"]==sha(TASK/"scripts/atac_motif.R"):
                return
    sequence = CHECK/"sequence_reference.json"
    if sequence.exists():
        check_attestation(load(sequence)["sources_and_outputs"])
    else:
        reference()
    status = run_r("scripts/atac_motif.R","scan",log=LOG/"motif_scan.log")
    if status:
        raise RuntimeError("E2F motif scan failed; see logs/motif_scan.log")
    p = load(CHECK/"motif_scan.json")
    assert p["status"]=="PASS" and p["p_cutoff"]==5e-5
    assert p["n_peaks"]==load(CHECK/"peak_atlas.json")["n_consensus_peaks"]
    assets = [CHECK/"freeze.json",CHECK/"peak_atlas.json",sequence,
              BED,FA,CONS/"motif_atlas.csv.gz",CONS/"peak_sequence_QC.csv",CONS/"sequence_base_frequencies.json",
              INPUT/"MA0024.3_PFM.csv",PUBLIC/"MA0024.3_JASPAR.json",
              CHECK/"R_atac_runtime.json",CHECK/"reference_peaks_independent.csv",CHECK/"motif_scan.json"]
    save(rec,{"status":"PASS","time_beijing":now(),"score_code_sha256":sha(TASK/"scripts/atac_motif.R"),
              "assets":attestation(assets),"label_blind":True})
    event("A_motif_atlas","complete",f"{p['n_hits']} fixed JASPAR E2F1 hit peaks in hg38",
          ("database-lookup",))


def chromvar(donor):
    d = ATAC/donor
    ap = load(d/"assignment_receipt.json")
    if ap["status"]!="PASS":
        return
    lock = CHECK/"motif_scan_provenance.json"
    if not lock.exists():
        return
    p001 = ATAC/"P001"/"motif_provenance.json"
    if donor!="P001" and (not p001.exists() or load(p001)["status"]!="PASS"):
        return
    r = d/"motif_provenance.json"
    ct = load(d/"count_receipt.json")
    key = {"motif_scan_attestation":sha(lock),"count_attestation":sha(d/"count_receipt.json"),
           "fragments":ct["sources"]["gz_sha256"],"score_code":sha(TASK/"scripts/atac_motif.R")}
    if r.exists():
        old = load(r)
        if old["status"]=="PASS" and old["inputs"]==key:
            check_attestation(old["outputs"])
            return
    status = run_r("scripts/atac_motif.R","score",donor,log=d/"chromVAR.log")
    if status:
        reason = (d/"chromVAR.log").read_text(encoding="utf-8",errors="replace").strip().splitlines()[-6:]
        save(d/"motif_receipt.json",{"status":"HOLD","donor":donor,"motif_id":"MA0024.3","reason":" | ".join(reason)})
        print("CHROMVAR_ERROR",donor,reason,flush=True)
        return
    z = load(d/"motif_receipt.json")
    if z["status"]=="PASS":
        paths = [d/n for n in ("chromVAR_nuclei.csv.gz","chromVAR_peaks.csv.gz",
                              "chromVAR_background.rds","motif_receipt.json")]
        if donor=="P001":
            independent_fragment_rows()
            paths += [CHECK/"P001_motif_Z_independent.csv",CHECK/"P001_independent_fragment_audit.json",
                      CHECK/"P001_raw_peak_count_independent.csv",CHECK/"P001_raw_peak_count_independent.json"]
        save(r,{"donor":donor,"status":"PASS","label_blind":True,"time_beijing":now(),
                "inputs":key,"outputs":attestation(paths)})
        print("CHROMVAR_PASS",donor,z["n_finite_Z"],flush=True)
        if donor=="P001":
            event("A_P001","complete","Independent half-open fragment overlap and chromVAR Z audits passed",
                  ("statistical-analysis",))


def report():
    rows,chromosomes = [],[]
    for p in ordered_roster().donor:
        f = ATAC/p
        a = load(f/"assignment_receipt.json")
        r = (f/"motif_receipt.json")
        z = load(r) if r.exists() else {}
        u = {"donor":p,"status":z.get("status","HOLD"),"reason":z.get("reason") or a["reason"] or
            ("P001 technical preflight or consensus motif not yet complete" if not z else ""),
            "motif_id":"MA0024.3","n_native_RNA":a["n_native_RNA"],
            "matched_exact_barcode":a["n_fragment_with_assigned_barcode"],
            "chromVAR_nuclei_source":rel(f/"chromVAR_nuclei.csv.gz") if z.get("status")=="PASS" else None,
            "background_source":rel(f/"chromVAR_background.rds") if z.get("status")=="PASS" else None,
            "background_peaks_source":rel(f/"chromVAR_peaks.csv.gz") if z.get("status")=="PASS" else None}
        u.update({k:v for k,v in z.items() if k not in u and not isinstance(v,(dict,list))})
        for k in ("Z_q05_median_q95","motif_count_q05_median_q95","depth_q05_median_q95"):
            u.update({k.replace("q05_median_q95",v):x for v,x in zip(("q05","median","q95"),z.get(k,[]))})
        for c,x in z.get("chromosome_motif_assignment_fraction",{}).items():
            chromosomes.append({"donor":p,"chromosome":c,"fraction_motif_assignments":x})
        rows.append(u)
    write(TABLE/"atac_motif_qualification.csv",rows)
    write(TABLE/"atac_motif_chromosome_distribution.csv",
          pd.DataFrame(chromosomes,columns=["donor","chromosome","fraction_motif_assignments"]))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("stage",choices=("scan","assign","score","report"))
    parser.add_argument("--donor",action="append")
    a = parser.parse_args()
    frozen()
    if a.stage=="scan":
        scan()
        return
    assignment()
    if a.stage=="score":
        for d in ordered_roster().donor:
            if not a.donor or d in a.donor:
                chromvar(d)
    report()


if __name__=="__main__":
    main()
