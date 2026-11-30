"""Apply only the three archived scoring methods/signature combinations to qualified GEX."""
import ast
import subprocess

from qualify_crc import read_counts
from context import *
from scipy.stats import rankdata

FORMULA = IND/"score_formulas.py"
UCELL = IND/"score_adapter.R"
AUTHOR = PRIOR/"scripts/author_adapter_local.R"


def selected_functions(signatures):
    names = {"write_bin","classify","bcs_formula"}
    module = ast.parse(FORMULA.read_text(encoding="utf-8-sig"))
    definitions = [n for n in module.body if isinstance(n,ast.FunctionDef) and n.name in names]
    assert {n.name for n in definitions}==names
    env = {"np":np,"save":save,"sigs":signatures}
    exec(compile(ast.Module(body=definitions,type_ignores=[]),str(FORMULA),"exec"),env)
    return env["write_bin"],env["classify"],env["bcs_formula"]


def execute_r(script, box, mode):
    args = [str(R),"--vanilla",relative(script),relative(box),relative(box)]
    if script==UCELL:
        args.append("full")
    p = box/("R_"+mode+".log")
    with p.open("wb") as log:
        r = subprocess.run(args,cwd=TASK,stdout=log,stderr=subprocess.STDOUT)
    if script==AUTHOR:
        ok = r.returncode in (0,3221225477,-1073741819) and b"AUTHOR_COMPLETE" in p.read_bytes()
    else:
        ok = r.returncode==0
    if not ok:
        raise RuntimeError(f"Archived R adapter failed: {script.name}, {relative(p)}, {r.returncode}")


def fixture(x,genes,cells,sigs,write_bin,bcs,box):
    idx = np.unique(np.linspace(0,len(cells)-1,12,dtype=int))
    small = x[:,idx]
    tags = [cells[i] for i in idx]
    write_bin(box,small,genes,tags)
    save(box/"assets/drug_signatures.json",sigs)
    execute_r(UCELL,box,"ucell_fixture")
    execute_r(AUTHOR,box,"author_fixture")
    u = read(box/"ucell.csv",dtype={"cell":str}).set_index("cell",verify_integrity=True)
    a = read(box/"author_bcs.csv").set_index("signature_id",verify_integrity=True)
    assert u.index.tolist()==tags
    ranks = np.minimum(rankdata(-small.toarray(),axis=0,method="average"),1500)
    lookup = {g:i for i,g in enumerate(genes)}
    b = bcs(small,genes)
    err = []
    for s in sigs:
        sid = s["signature_id"]
        arm_err = {}
        for arm in ("up","down"):
            j = [lookup[g] for g in s[arm] if g in lookup]
            n = len(j)
            direct = 1-(ranks[j,:].sum(axis=0)-n*(n+1)/2)/(n*1500-n*(n+1)/2)
            arm_err[arm] = float(np.max(np.abs(direct-u[sid+"__"+arm].to_numpy())))
        actual = b[sid]["bcs"]
        reference = a.loc[sid,tags].to_numpy(dtype=float)
        use = np.isfinite(actual)
        assert use.any() and np.isfinite(reference[use]).all()
        delta = float(np.max(np.abs(actual[use]-reference[use])))
        assert max(arm_err.values())<1e-12 and delta<0.0051
        err.append({"signature_id":sid,"ucell_arm_max_abs":arm_err,"bcs_max_abs":delta,
                    "fixture_nuclei":len(idx),"bcs_finite_fixture":int(use.sum())})
    return err


def write_outcome_inputs(unit, first, cov, sigs, versions):
    path = PROJECT/unit.matrix_source
    assert sha(path)==unit.matrix_sha256
    x,genes,barcodes,totals,_,_ = read_counts(path)
    keep = totals>0
    x = x[:,keep].tocsc()
    totals = totals[keep]
    tags = [unit.rna_barcode_namespace+"::"+b for b,k in zip(barcodes,keep) if k]
    assert len(tags)==len(set(tags))==unit.nuclei_positive_RNA
    assert int(totals.sum())==unit.total_GEX_UMI
    units = {"cell_id":tags,"n_counts":totals,"n_genes":np.diff(x.indptr),"D":np.log1p(totals)}
    gl = {g:i for i,g in enumerate(genes)}
    prog_err = {}
    for v,glist in versions.items():
        if cov.loc["cycle_program",v]["status"]=="PASS":
            vals = x[[gl[g] for g in glist],:].toarray()
            y = np.log1p(vals*10000/totals[None,:]).mean(axis=0)
            check_idx = len(tags)//2
            check_vals = vals[:,check_idx]
            ref = np.log1p((check_vals/totals[check_idx])*10000).sum()/len(glist)
            assert abs(y[check_idx]-ref)<1e-12
            units["cycle_program__"+v] = y
            prog_err[v] = float(abs(y[check_idx]-ref))
        else:
            units["cycle_program__"+v] = np.full(len(tags),np.nan)
    eligible_sig = [s for sid,s in sigs.items() if all(
        cov.loc[sid,arm]["status"]=="PASS" for arm in ("up","down"))]
    writer,classify,bcs = selected_functions(eligible_sig)
    if eligible_sig:
        checks = fixture(x,genes,tags,eligible_sig,writer,bcs,first/"fixture")
        writer(first,x,genes,tags)
        save(first/"assets/drug_signatures.json",eligible_sig)
        execute_r(UCELL,first,"ucell_full")
        u = read(first/"ucell.csv",dtype={"cell":str}).set_index("cell",verify_integrity=True)
        assert u.index.tolist()==tags
        r = load(first/"R_receipt.json")
        assert r["UCell"]=="2.8.0" and r["n_cells"]==len(tags) and r["n_genes"]==x.shape[0]
        assert int(r["total_UMI"])==int(totals.sum(dtype=np.int64))
        b = bcs(x,genes)
    else:
        checks, r, b = [], {}, {}
    groups,overlaps = [],[]
    for sid in sigs:
        values,labels,statuses = {},{},{}
        if sid in b:
            values[METHODS[0]] = np.where(b[sid]["eligible"],u[sid+"__up"]-u[sid+"__down"],np.nan)
            values[METHODS[1]] = b[sid]["bcs"]
        for m in METHODS:
            s = values.get(m,np.full(len(tags),np.nan))
            lab,info = classify(s)
            if sid not in b:
                info["status"] = "signature_arm_coverage_HOLD"
            prefix = sid+"__"+m
            units[prefix+"__score"],units[prefix+"__label"] = s,lab
            labels[m],statuses[m] = lab,info["status"]
            groups.append({"signature_id":sid,"method":m,**info,
                           "n_middle":int((lab=="middle").sum()),
                           "n_not_scored":int((lab=="not_scored").sum()),
                           "n_unclassified_finite":int((lab=="unclassifiable").sum())})
        shared = np.isfinite(values[METHODS[0]])&np.isfinite(values[METHODS[1]]) if sid in b else np.zeros(len(tags),dtype=bool)
        row = {"signature_id":sid,"both_finite":int(shared.sum()),
               "original_label_axis_n":len(tags),"both_groupable":all(x=="groupable" for x in statuses.values())}
        for arm in ("S","R"):
            left,right = [(labels[m]=="pred_"+arm)&shared for m in METHODS]
            i,j = int((left&right).sum()),int((left|right).sum())
            row |= {f"{arm}_intersection":i,f"{arm}_union":j,f"{arm}_jaccard":i/j if j else np.nan}
            for method,mask in zip(METHODS,(left,right)):
                row[f"{method}_{arm}_on_common"] = int(mask.sum())
        row["overlap_status"] = "ELIGIBLE" if row["both_groupable"] else "HOLD_ORIGINAL_GROUPING"
        overlaps.append(row)
    outfile = first/"cells.csv.gz"
    pd.DataFrame(units).to_csv(outfile,index=False,compression={"method":"gzip","mtime":0})
    result = {"count_source":unit.matrix_source,"input_sha256":sha(path),"case_file":relative(outfile),
              "case_sha256":sha(outfile),"numerical_fixture":checks,"R_readback":r,"program_errors":prog_err,
              "status":"PASS","n_scoring_nuclei":len(tags)}
    return result,groups,overlaps


def main():
    protocol = frozen()
    qual = load(CHECK/"crc_eligibility.json")
    check_attestation(qual["source_files"])
    assert qual["protocol_hash"]==sha(CONFIG) and qual["before_outcomes"]
    p1,p2 = [TABLE/name for name in ("crc_input_qualification.csv","crc_program_signature_coverage.csv")]
    assert sha(p1)==qual["qualification_table_sha256"] and sha(p2)==qual["coverage_table_sha256"]
    rec = read(p1)
    coverage = read(p2)
    sigs = {z["signature_id"]:z for z in load(IND/"assets/drug_signatures.json")
            if z["signature_id"] in protocol["signatures"]}
    sigs = {sid:sigs[sid] for sid in protocol["signatures"]}
    programs = load(IND/"assets/proposed_program_gene_sets.json")["cycle_program"]
    versions = {v:programs[v] for v in protocol["versions"]}
    rows,groups,overlaps,receipts = [],[],[],[]
    event("CRC_R3","start","Fixed 3-signature numerical adapters and strict original relative groups",
          ("statistical-analysis",))
    for u in rec.itertuples(index=False):
        meta = {k:getattr(u,k) for k in ("dataset_id","unit_id","donor_id","gsm_GEX")}
        directory = INPUT/"scoring"/u.unit_id
        info = meta|{"status":"HOLD","reason":"" if pd.isna(u.reason) else u.reason,
                     "case_file":"","n_input_nuclei":getattr(u,"nuclei_positive_RNA",None),
                     "count_source":getattr(u,"matrix_source",None)}
        if u.eligibility in ("PASS","PARTIAL"):
            cov = coverage[coverage.unit_id.eq(u.unit_id)].set_index(
                ["item_id","version_or_arm"],verify_integrity=True)
            try:
                q,g,o = write_outcome_inputs(u,directory,cov,sigs,versions)
                info.update(status="PASS",case_file=q["case_file"],case_sha256=q["case_sha256"])
                groups += [meta|item for item in g]
                overlaps += [meta|item for item in o]
                receipts.append(meta|q)
            except (RuntimeError,AssertionError,ValueError,OSError) as e:
                info["reason"] = str(e) or "numerical_fixture_failed"
                receipts.append(meta|{"status":"HOLD","reason":info["reason"]})
        else:
            receipts.append(meta|{"status":"HOLD","reason":info["reason"]})
        rows.append(info)
        print("CRC_SCORE",u.unit_id,info["status"],info["reason"],flush=True)
    write(INPUT/"crc_scored_units.csv",rows)
    write(TABLE/"crc_scoring_groups.csv",pd.DataFrame(groups,columns=[
        "dataset_id","unit_id","donor_id","gsm_GEX","signature_id","method","status","n_finite","n_S","n_R",
        "n_boundary","n_zero","n_distinct","q_low","q_high","n_middle","n_not_scored","n_unclassified_finite"]))
    write(TABLE/"crc_overlap_units.csv",pd.DataFrame(overlaps,columns=[
        "dataset_id","unit_id","donor_id","gsm_GEX","signature_id","both_finite","original_label_axis_n",
        "both_groupable","S_intersection","S_union","S_jaccard","R_intersection","R_union","R_jaccard",
        "ucell_signed_S_on_common","bcs_S_on_common","ucell_signed_R_on_common",
        "bcs_R_on_common","overlap_status"]))
    save(CHECK/"crc_scoring_receipts.json",{"checked_at":now(),"units":receipts})


if __name__=="__main__":
    main()
