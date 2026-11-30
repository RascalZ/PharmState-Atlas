"""Validate the four authorised vehicle controls and apply the archived signature adapter."""
import ast
from contextlib import ExitStack
import subprocess

from common import *
from fetch_gse296813 import DS, GEO, PDF, RECEIPT, ROOT, sample_listing
from prepare_colow import fixed_sets, program_columns, read_author_matrix
from scipy.stats import rankdata

FORMULAS = IND / "score_formulas.py"
ADAPTER = IND / "score_adapter.R"
AUTHOR = PRIOR / "scripts/author_adapter_local.R"
SIGS = IND / "assets/drug_signatures.json"


def archived_formulas(signature):
    names = {"write_bin","classify","bcs_formula"}
    tree = ast.parse(FORMULAS.read_text(encoding="utf-8-sig"))
    defs = [n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in names]
    assert {n.name for n in defs} == names
    # Load only archived functions. The archived module's top level assumes another task root.
    env = {"np":np,"save":jwrite,"sigs":[signature]}
    exec(compile(ast.Module(body=defs,type_ignores=[]),str(FORMULAS),"exec"),env)
    return env["write_bin"],env["classify"],env["bcs_formula"]


def run_adapter(script,folder,mode):
    cmd = [str(R),"--vanilla",task_rel(script),task_rel(folder),task_rel(folder)]
    if script == ADAPTER:
        cmd.append(mode)
    log = folder / ("adapter_" + mode + ".log")
    with log.open("wb") as stream:
        result = subprocess.run(cmd,cwd=TASK,stdout=stream,stderr=subprocess.STDOUT)
    if script==AUTHOR:
        ok = result.returncode in (0,3221225477,-1073741819) and b"AUTHOR_COMPLETE" in log.read_bytes()
    else:
        ok = result.returncode==0
    if not ok:
        raise RuntimeError(f"{script.name} {mode} exited {result.returncode}. See {task_rel(log)}.")


def score(X,genes,cells,signature,folder,totals):
    write_bin,classify,bcs = archived_formulas(signature)
    # Keep the expected R asset path and CSC serialization from 1110-1.
    for box, matrix, keys in ((folder,X,cells),
          (folder/"fixture", X[:,np.unique(np.linspace(0,len(cells)-1,12,dtype=int))],
           [cells[i] for i in np.unique(np.linspace(0,len(cells)-1,12,dtype=int))])):
        write_bin(box,matrix,genes,keys)
        jwrite(box/"assets/drug_signatures.json",[signature])
    fixture = folder/"fixture"
    run_adapter(ADAPTER,fixture,"full")
    run_adapter(AUTHOR,fixture,"author")
    selected = np.unique(np.linspace(0,len(cells)-1,12,dtype=int))
    sub = X[:,selected]
    vals = sub.toarray()
    fixture_ids = [cells[i] for i in selected]
    u = read(fixture/"ucell.csv",dtype={"cell":str}).set_index("cell",verify_integrity=True)
    assert u.index.tolist()==fixture_ids
    r = np.minimum(rankdata(-vals,axis=0,method="average"),1500)
    lookup = {g:i for i,g in enumerate(genes)}
    max_abs_u = 0.0
    for arm in ("up","down"):
        take = [lookup[g] for g in signature[arm] if g in lookup]
        n = len(take)
        numeric = 1-(r[take,:].sum(axis=0)-n*(n+1)/2)/(n*1500-n*(n+1)/2)
        max_abs_u = max(max_abs_u,float(np.max(np.abs(numeric-u[OX+"__"+arm]))))
    author = read(fixture/"author_bcs.csv").set_index("signature_id",verify_integrity=True)
    ref = author.loc[OX,fixture_ids].to_numpy(dtype=float)
    got = bcs(sub,genes)[OX]["bcs"]
    compare = np.isfinite(got)
    assert compare.any() and np.isfinite(ref[compare]).all()
    max_abs_b = float(np.max(np.abs(ref[compare]-got[compare])))
    assert max_abs_u<1e-12 and max_abs_b<0.0051

    run_adapter(ADAPTER,folder,"full")
    u = read(folder/"ucell.csv",dtype={"cell":str}).set_index("cell",verify_integrity=True)
    assert u.index.tolist()==cells
    receipt = jread(folder/"R_receipt.json")
    assert receipt["n_cells"]==len(cells) and receipt["n_genes"]==len(genes)
    assert int(receipt["total_UMI"])==int(totals.sum()) and receipt["UCell"]=="2.8.0"
    bc = bcs(X,genes)[OX]
    U = np.where(bc["eligible"],(u[OX+"__up"]-u[OX+"__down"]).to_numpy(),np.nan)
    columns, groups = {}, []
    for method, values in zip(METHODS,(U,bc["bcs"])):
        labels,info = classify(values)
        columns[OX+"__"+method+"__score"] = values
        columns[OX+"__"+method+"__label"] = labels
        groups.append({"method":method, **info})
    return columns,groups,receipt|{"ucell_fixture_max_abs":max_abs_u,"bcs_fixture_max_abs":max_abs_b,
                                   "n_fixture_cells":len(fixture_ids)}


def main():
    plan = validate_freeze()["r4"]
    assert jread(CHECK / "r4_baseline_qa.json")["status"]=="PASS"
    sets = fixed_sets()
    dl = jread(RECEIPT)
    sig, = [x for x in jread(SIGS) if x["signature_id"]==OX]
    assert sig["study"]=="CTRP" and sig["measured_drug"]=="oxaliplatin"
    audit = SourceAudit()
    audit.pin(GEO,"exact author GSM identifiers and counts files",dl["records_sha256"])
    audit.pin(PDF,"original figure 3 and scRNA-seq STAR Methods",dl["publication"]["publisher_version_sha256"])
    audit.pin(TASK/"GSE296813_资格核查.md","pre-estimation published study qualification")
    for path in (FORMULAS,ADAPTER,AUTHOR,SIGS):
        audit.pin(path,"archived R/Python signatures, adapters and formula provenance")
    for src in ("beyondcell_R_objects.R","beyondcell_Score.R"):
        audit.pin(REPAIR/"eligibility/signature_scoring_review_20261105/sources"/src,"author Beyondcell fixture")
    log_event("R4_GSE296813","start","Four paper-mapped vehicle PDO controls passed identity and design review",
              ("database-lookup","statistical-analysis"))
    rows, coverage, groups, receipts = [], [], [], []
    for cand in sample_listing(plan):
        gsm,model = cand["GSM"],cand["model"]
        uid = f"{DS}_{model}"
        info = {"dataset_id":DS,"unit_id":uid,"donor_id":DS+"::"+model[3:-1],"gsm":gsm}
        box = INPUT / "colow_296813" / uid
        matrix_path = ROOT / cand["inputs"]["matrix"]["name"]
        rec = dl["attempts"].get(gsm,{})
        row = info | {"n_cells":None,"data_type":"single_cell","case_file":"",
                      "source":loc(matrix_path),"legacy_hold_file":task_rel(TASK/"GSE296813_资格核查.md"),
                      "base_qualification":"HOLD","qualification_reason":""}
        try:
            if rec.get("status") != "PASS":
                raise ValueError("public_matrix_retrieval_failed")
            audit.pin(matrix_path,"public author Cell Ranger count matrix",rec["sha256"])
            sources = {"matrix":matrix_path}
            for typ in ("barcodes","features"):
                path = IND/"downloads"/DS/cand["inputs"][typ]["name"]
                audit.pin(path, "original exact author "+typ+" axis",
                          cand["sha256_gz"] if typ=="features" else None)
                sources[typ]=path
            with ExitStack() as files:
                X,totals,axis,ids,raw_nnz = read_author_matrix(
                    {k:files.enter_context(p.open("rb")) for k,p in sources.items()})
            assert X.shape[0]==cand["axis_rows"] and len(ids)>=2590 and raw_nnz==X.nnz
            assert not any(row[1]=="GPX1" or row[0].split(".")[0]=="ENSG00000233276" for row in axis)
            row["n_cells"] = len(ids)
            prog, estimates = program_columns(X,totals,axis,sets)
            assert np.isnan(prog["apoptosis_program"]).all()
            assert all(np.isfinite(values).all() for k,values in prog.items() if k!="apoptosis_program")
            sym = pd.Series([r[1] for r in axis])
            unique = set(sym[~sym.duplicated(keep=False)])
            genes = [g if g in unique else f"__AMBIGUOUS_NATIVE_ROW_{i}" for i,g in enumerate(sym)]
            assert len(genes)==len(set(genes))
            for arm in ("up","down"):
                gene_set = set(sig[arm])
                missing = gene_set-unique
                estimates.append({"program":OX+"__"+arm,"n_expected":len(gene_set),
                                  "n_unique_match":len(gene_set)-len(missing),
                                  "missing_or_ambiguous":"|".join(sorted(missing))})
                assert len(gene_set)-len(missing)>=200
            coverage.extend(info|x for x in estimates)
            values, group_info, rc = score(X,genes,ids,sig,box,totals)
            groups.extend(info|x for x in group_info)
            out = box/"cells.csv"
            columns = {p+"__"+VERSIONS[0] if p!="apoptosis_program_158" else p:v for p,v in prog.items()}
            write(out,pd.DataFrame({"cell_id":ids,"n_counts":totals,"D":np.log1p(totals),
                                   **columns,**values}))
            row |= {"case_file":task_rel(out),"base_qualification":"PASS"}
            receipts.append(info|{"status":"PASS","cells":len(ids),"axis_rows":len(axis),
                "nonzero_entries":int(X.nnz),"total_UMI":int(totals.sum()),"count_hash":sha(matrix_path),
                "case_sha256":sha(out),"DMSO_vehicle":True,"rna_unit":"single_cell","adapter":rc})
            print("GSE296813_READY",uid,len(ids),flush=True)
        except (AssertionError, ValueError, RuntimeError, OSError) as err:
            why = str(err) or "matrix_axis_or_formula_check_failed"
            row["qualification_reason"] = why
            receipts.append(info|{"status":"HOLD","reason":why})
            print("GSE296813_HOLD",gsm,why,flush=True)
        rows.append(row)
    audit.save(CHECK/"r4_gse296813_input_hashes.csv")
    write(INPUT/"colow_gse296813.csv",rows)
    if coverage:
        write(TABLE/"gse296813_program_coverage.csv",coverage)
    if groups:
        write(TABLE/"gse296813_group_counts.csv",groups)
    jwrite(CHECK/"r4_gse296813_adapter.json",{"checked_at":now(),"units":receipts})


if __name__ == "__main__":
    main()
