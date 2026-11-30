from common import *
import ast
import subprocess
from scipy import sparse
from scipy.stats import rankdata

RSC = "D:/Env/R-4.4.0/bin/Rscript.exe"
LIVE_SCORE = IND / "score_adapter.R"
AUTHOR_SCORE = IND / "author_adapter.R"
OLD_FORMULA = IND / "score_formulas.py"
SCORE_ASSETS = IND / "assets/drug_signatures.json"
STATE_ASSETS = IND / "assets/proposed_program_gene_sets.json"
DEFS = jread(STATE_ASSETS)
PROGRAMS = ["cycle_program","EMT_program","hypoxia_program","apoptosis_program"]
SIGNATURES = {s["signature_id"]:s for s in jread(SCORE_ASSETS)}

def legacy_functions(names, signatures):
    # The archived module initializes a task root on import. Reuse only its pure
    # functions, with bindings for the current fixed signatures and output path.
    m = ast.parse(OLD_FORMULA.read_text(encoding="utf-8"))
    fs=[x for x in m.body if isinstance(x,ast.FunctionDef) and x.name in names]
    if {x.name for x in fs}!=set(names):
        raise ValueError("Archived scorer version lacks a required function")
    g={"np":np,"json":json,"sparse":sparse,"save":jwrite,"sigs":signatures}
    exec(compile(ast.Module(body=fs,type_ignores=[]),str(OLD_FORMULA),"exec"),g)
    return [g[n] for n in names]

write_bin,read_bin,classify=legacy_functions(["write_bin","read_bin","classify"],[])
def bcs(X, genes, sigs):
    f,=legacy_functions(["bcs_formula"],sigs)
    return f(X,genes)

def program_scores(X, genes, versions=(VERSION,REDUCED)):
    gi={g:i for i,g in enumerate(genes)}
    total=np.asarray(X.sum(axis=0,dtype=np.int64)).ravel()
    out={}
    for p in PROGRAMS:
        for v in versions:
            gl=DEFS[p][v]
            name=p+"__"+v
            if not set(gl).issubset(gi):
                out[name]=np.full(X.shape[1],np.nan)
            else:
                arr=X[[gi[g] for g in gl],:].toarray()
                out[name]=np.log1p(arr*10000/total[None,:]).mean(axis=0)
    return out

def rscore(folder, sigs, fixture=False, author=None):
    # R accepts task-relative ASCII paths on the existing Windows environment.
    if not sigs:
        return None
    asset=folder/"assets"
    asset.mkdir(exist_ok=True,parents=True)
    jwrite(asset/"drug_signatures.json",sigs)
    rel=folder.relative_to(TASK).as_posix()
    prep=subprocess.run([RSC,"--vanilla","../"+IND.name+"/score_adapter.R",rel,rel,"full"],cwd=TASK,
                        stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    (folder/"score_R.log").write_bytes(prep.stdout)
    if prep.returncode!=0:
        raise RuntimeError(f"Official UCell execution failed in {rel}: {prep.returncode}")
    u=read(folder/"ucell.csv",dtype={"cell":str}).set_index("cell",verify_integrity=True)
    if fixture:
        # Use the original author Beyondcell harness. Its R sources resolve
        # ../../eligibility relative to the working task (passed via symlink-free R script).
        assert author is not None
        run=subprocess.run([RSC,"--vanilla","scripts/author_adapter_local.R",rel,rel],cwd=TASK,
                            stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        (folder/"author_R.log").write_bytes(run.stdout)
        if run.returncode not in (0,3221225477, -1073741819) or b"AUTHOR_COMPLETE" not in run.stdout:
            raise RuntimeError(f"Author Beyondcell numerical fixture failed in {rel}: {run.returncode}")
        a=read(folder/"author_bcs.csv").set_index("signature_id",verify_integrity=True)
        return u,a,run.returncode
    return u

def fixture(X, genes, cells, sigs, folder):
    if not sigs:
        return {"status":"HOLD_no_eligible_signature"}
    pos=np.unique(np.linspace(0,len(cells)-1,12,dtype=int))
    chosen=[cells[i] for i in pos]
    mat=X[:,pos]
    write_bin(folder,mat,genes,chosen)
    author_path=TASK/"scripts/author_adapter_local.R"
    original=AUTHOR_SCORE.read_text(encoding="utf-8")
    replacement="src<-file.path('../../eligibility/signature_scoring_review_20261105/sources')"
    original_line="src<-file.path(root,'../../eligibility/signature_scoring_review_20261105/sources')"
    assert original.count(original_line)==1
    author_path.write_text(original.replace(original_line,replacement),encoding="utf-8")
    u,a,rcode=rscore(folder,sigs,fixture=True,author=author_path)
    assert u.index.tolist()==chosen
    b=bcs(mat,genes,sigs)
    vals=mat.toarray()
    ranks=np.minimum(rankdata(-vals,axis=0,method="average"),1500)
    gi={g:i for i,g in enumerate(genes)}
    uerr=berr=perr=0.
    eligible_count=0
    for s in sigs:
        sid=s["signature_id"]
        for arm in ("up","down"):
            ix=[gi[g] for g in s[arm] if g in gi]
            n=len(ix)
            direct=1-(ranks[ix,:].sum(axis=0)-n*(n+1)/2)/(n*1500-n*(n+1)/2)
            uerr=max(uerr,float(np.max(abs(u[sid+"__"+arm].to_numpy()-direct))))
        use=b[sid]["eligible"]
        eligible_count+=int(use.sum())
        v=b[sid]["bcs"][use]
        ref=a.loc[sid,chosen].to_numpy(float)[use]
        assert np.array_equal(np.isfinite(v),np.isfinite(ref))
        if np.isfinite(v).any():
            berr=max(berr,float(np.nanmax(np.abs(v-ref))))
    for name,ps in program_scores(mat,genes).items():
        if np.isnan(ps).all():
            continue
        p,v=name.split("__")
        idx=[gi[g] for g in DEFS[p][v]]
        direct=np.mean(np.log1p(vals[idx,:]/vals.sum(axis=0)[None,:]*10000),axis=0)
        perr=max(perr,float(np.max(abs(ps-direct))))
    assert uerr<1e-12 and berr<.0051 and perr<1e-12
    assert eligible_count>0
    return {"status":"PASS_NUMERICAL_ONLY","n_cells":len(chosen),"eligible_cell_signature_positions":eligible_count,
            "positions":pos.tolist(),"ucell_max_abs":uerr,"bcs_max_abs":berr,"program_max_abs":perr,
            "author_R_exit":rcode}

def score_full(X,genes,cells,sigs,folder):
    u=rscore(folder,sigs)
    raw=bcs(X,genes,sigs)
    scores={}
    diag=[]
    for sid in SIG:
        for method in METHODS:
            if sid in raw:
                met=raw[sid]
                if method=="bcs":
                    s=met["bcs"]
                else:
                    assert u.index.tolist()==cells
                    s=np.where(met["eligible"],(u[sid+"__up"]-u[sid+"__down"]).to_numpy(),np.nan)
                label, d=classify(s)
            else:
                s=np.full(len(cells),np.nan)
                label,d=classify(s)
                d["status"]="signature_arm_coverage_HOLD"
            scores[sid+"__"+method+"__score"]=s
            scores[sid+"__"+method+"__label"]=label
            diag.append({"signature_id":sid,"drug":SIG[sid][0],"signature_source":SIG[sid][1],"method":method,**d})
    return scores,diag
