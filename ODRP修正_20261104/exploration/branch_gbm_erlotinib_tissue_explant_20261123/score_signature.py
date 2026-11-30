"""Reproduce the archived score path on one explant, then score tissue libraries serially."""
import argparse
import ast
import gzip
import os
import subprocess
from collections import Counter, defaultdict

from prepare_inputs import (
    OUT, GENES, PILOT, REF, SIG, REPLAY, read_csv, csv_to, read_json, save_json, sha256
)

os.environ.update({name: "1" for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS")})
import numpy as np
import pandas as pd
import psutil
from scipy import sparse

METHODS = ("ucell_signed", "bcs")
RSCRIPT = "D:/Env/R-4.4.0/bin/Rscript.exe"
VERSIONS = {"164":"common_raw4_remove_all11","312":"common_raw4"}


def load_frozen_functions(path, names, namespace):
    tree = ast.parse(path.read_text(encoding="utf-8-sig"), filename=str(path))
    functions = [node for node in tree.body if isinstance(node, ast.FunctionDef) and node.name in names]
    assert set(names)=={node.name for node in functions}
    exec(compile(ast.Module(body=functions,type_ignores=[]),str(path),"exec"),namespace)
    return [namespace[name] for name in names]


def create_axes_and_adapters():
    with gzip.open(GENES,"rt",encoding="utf-8-sig") as f:
        symbols = [row.rstrip("\r\n").split("\t")[1] for row in f]
    freq = Counter(symbols)
    genes = [sym if freq[sym]==1 else f"__AMBIGUOUS_NATIVE_ROW_{i}" for i,sym in enumerate(symbols)]
    old = PILOT/"units"/f"GSE173278__{REPLAY}"/"genes.txt"
    if old.exists():
        assert old.read_text(encoding="utf-8-sig").splitlines()==genes
    assert len(genes)==len(set(genes))==29127
    target = next(s for s in read_json(PILOT/"assets/drug_signatures.json") if s["signature_id"]==SIG)
    assert target["study"]=="CTRP" and target["measured_drug"]=="erlotinib"
    definitions = read_json(PILOT/"assets/proposed_program_gene_sets.json")["cycle_program"]
    gset = set(genes)
    feature_map = {f"{SIG}__{arm}":[g for g in target[arm] if g in gset] for arm in ("up","down")}
    assert all(len(v)>=200 for v in feature_map.values())
    assert all(len(definitions[k])==int(n) and set(definitions[k])<=gset for n,k in VERSIONS.items())
    (OUT/"cache/scoring_genes.txt").write_text("\n".join(genes)+"\n",encoding="utf-8")
    save_json(OUT/"cache/erlotinib_signature.json",feature_map)
    bcs, classify = load_frozen_functions(PILOT/"run_scores.py",["bcs_formula","classify"],{"np":np,"sigs":[target]})
    program, = load_frozen_functions(PILOT/"run_states.py",["program_scores"],
                                    {"np":np,"defs":{"cycle_program":definitions},"versions":list(VERSIONS.values())})
    return genes, feature_map, bcs, classify, program


def score_library(gsm, axis, adapters, checkpoint_hash):
    folder = OUT/"cache"/gsm
    genes, features, bcs, classify, program = adapters
    receipt = folder/"scored.json"
    constructed = folder/"cells.csv"
    marker = folder/"matrix_checkpoint.json"
    assert sha256(marker)==checkpoint_hash
    prior = read_json(marker)
    assert all(sha256(folder/name)==value for name,value in prior["sha256"].items())
    score_hashes = {"scoring_python_sha256":sha256(__file__),"scoring_R_sha256":sha256(OUT/"score_ucell.R"),
                    "matrix_checkpoint_sha256":checkpoint_hash}
    if receipt.exists():
        old = read_json(receipt)
        assert all(old[k]==v for k,v in score_hashes.items()) and sha256(constructed)==old["result_sha256"]
        print("REUSE_SCORES",gsm,flush=True)
        return
    cells = [r["cell_id"] for r in axis]
    X = sparse.csc_matrix((np.fromfile(folder/"counts.bin","<i4"),np.fromfile(folder/"rows.bin","<i4"),
                           np.fromfile(folder/"ptr.bin","<i4")),shape=(len(genes),len(cells)))
    X.eliminate_zeros()
    assert X.has_canonical_format and len(cells)==len(set(cells))==prior["cells"]
    total = np.asarray(X.sum(axis=0)).ravel()
    assert (total>0).all()
    b = bcs(X,genes)[SIG]
    pr = program(X,genes)
    (folder/"cells.txt").write_text("\n".join(cells)+"\n",encoding="utf-8")
    X.data.astype("<f8").tofile(folder/"x.bin")
    X.indices.astype("<i4").tofile(folder/"i.bin")
    X.indptr.astype("<i4").tofile(folder/"p.bin")
    save_json(folder/"score_input.json",{"nnz":int(X.nnz),"total_UMI":int(total.sum())})
    detected = np.diff(X.indptr)
    del X

    temp = OUT/"cache/r_temp"
    temp.mkdir(exist_ok=True)
    env = dict(os.environ)
    locale = "Chinese (Simplified)_China.utf8"
    env.update(TMPDIR=str(temp), TMP=str(temp), TEMP=str(temp), LC_ALL=locale, LANG=locale)
    with (folder/"ucell.log").open("w",encoding="utf-8") as log:
        run = subprocess.run([RSCRIPT,"--vanilla","score_ucell.R",f"cache/{gsm}"],cwd=OUT,env=env,
                             stdout=log,stderr=subprocess.STDOUT,creationflags=subprocess.BELOW_NORMAL_PRIORITY_CLASS)
    if run.returncode:
        raise RuntimeError(f"UCell failed for {gsm}: see {folder/'ucell.log'}")
    u = pd.read_csv(folder/"ucell.csv",float_precision="round_trip")
    assert u.cell_id.tolist()==cells
    frame = pd.DataFrame({
        "cell_id":cells,"gsm":gsm,"n_counts":total,"n_genes":detected,"D":np.log1p(total),
        "author_cell_type":[row["author_cell_type"] for row in axis],
        "detected_up":b["detected_up"],"detected_down":b["detected_down"], **pr,
    })
    values = {"bcs":b["bcs"],"ucell_signed":np.where(b["eligible"],u[f"{SIG}__up"]-u[f"{SIG}__down"],np.nan)}
    summary = []
    for method in METHODS:
        labels, counts = classify(values[method])
        frame[f"{SIG}__{method}__score"] = values[method]
        frame[f"{SIG}__{method}__label"] = labels
        summary.append({"gsm":gsm,"method":method,"n_qc_cells":len(frame),**counts})
    csv_to(folder/"group_diagnostics.csv",summary)
    frame.to_csv(constructed,index=False,float_format="%.17g",encoding="utf-8")
    save_json(receipt,{**score_hashes,"result_sha256":sha256(constructed),"n_cells":len(frame),
                       "coverage":{key:len(val) for key,val in features.items()},
                       "ucell_environment":read_json(folder/"ucell_environment.json")})
    for name in ("x.bin","i.bin","p.bin"):
        (folder/name).unlink()
    print("SCORED",gsm,[(r["method"],r["n_finite"],r["n_S"],r["n_R"],r["status"]) for r in summary],flush=True)


def verify_replay_scores():
    folder=OUT/"cache"/REPLAY
    fresh=pd.read_csv(folder/"cells.csv",float_precision="round_trip")
    source=REF/"inputs"/f"GSE173278__{REPLAY}"/"cells.csv.gz"
    history=pd.read_csv(source,float_precision="round_trip")
    archived_pilot=PILOT/"units"/f"GSE173278__{REPLAY}"/"scores_labels.csv.gz"
    source_scores=pd.read_csv(archived_pilot,float_precision="round_trip").query("signature_id == @SIG")
    assert fresh.cell_id.tolist()==history.cell_id.tolist()==source_scores.cell_id.tolist()
    for name in ("n_counts","n_genes"):
        assert np.array_equal(fresh[name],history[name])
    for name in ("detected_up","detected_down"):
        assert np.array_equal(fresh[name],source_scores[name])
    assert np.array_equal(fresh.author_cell_type.eq("malignant"),history.author_cell_type.eq("malignant"))
    errors={}
    for method in METHODS:
        score=f"{SIG}__{method}__score"
        label=f"{SIG}__{method}__label"
        assert np.array_equal(fresh[label],history[label])
        assert np.array_equal(np.isfinite(fresh[score]),np.isfinite(history[score]))
        errors[score]=float(np.nanmax(np.abs(fresh[score]-history[score])))
    for version in VERSIONS.values():
        name=f"cycle_program__{version}"
        errors[name]=float(np.max(np.abs(fresh[name]-history[name])))
    errors["log1p_raw_depth"]=float(np.max(np.abs(fresh.D-history.D)))
    assert max(errors.values())<1e-12, errors
    save_json(OUT/"checks/replay_scores.json",{"gsm":REPLAY,"status":"ALL_ARCHIVED_CELLS_SCORES_LABELS_AND_CYCLES_MATCH",
               "source":str(source),"source_sha256":sha256(source),"reference_pilot_sha256":sha256(archived_pilot),
               "cells":len(fresh),"difference_max_by_endpoint":errors})
    print("REPLAY_SCORES_MATCH",REPLAY,len(fresh),errors,flush=True)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("mode",choices=("replay","tissue"))
    mode=parser.parse_args().mode
    psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    passed=read_json(OUT/"checks/raw_stream.json")
    assert passed["status"]=="SOURCE_MATCHED"
    frozen=read_json(OUT/"protocol.json")
    for name,digest in frozen["sources_sha256"].items():
        assert sha256(name)==digest, name
    axis=OUT/"cache/selected_columns.csv"
    assert sha256(axis)==frozen["column_table_sha256"]
    libraries=defaultdict(list)
    for row in read_csv(axis):
        libraries[row["gsm"]].append(row)
    targets=[REPLAY] if mode=="replay" else [gsm for gsm in libraries if gsm!=REPLAY]
    if mode=="tissue":
        assert read_json(OUT/"checks/replay_scores.json")["status"]=="ALL_ARCHIVED_CELLS_SCORES_LABELS_AND_CYCLES_MATCH"
        assert read_json(OUT/"checks/replay_M1.json")["status"]=="MATCH_ARCHIVED_M1"
    adapters=create_axes_and_adapters()
    for gsm in targets:
        score_library(gsm,libraries[gsm],adapters,passed["sample_checkpoint_hashes"][gsm])
    if mode=="replay":
        verify_replay_scores()


if __name__ == "__main__":
    main()
