from pathlib import Path
import sys,ast,itertools,json
R=Path(__file__).resolve().parent;P=R.parents[2];DEP=P/'PharmState-Research/expression/GSE217956'
sys.path.insert(0,str(DEP/'.validation_deps'));sys.path.insert(0,str(DEP/'.scipy_compat'))
import numpy as np
from scipy.stats import rankdata,spearmanr
source=ast.parse((R/'analyze_validation.py').read_text(encoding='utf-8'))
nodes=[x for x in source.body if isinstance(x,ast.FunctionDef) and x.name in ['ranked_unit','rho_cols','holm']]
ns={'np':np,'rankdata':rankdata};exec(compile(ast.Module(body=nodes,type_ignores=[]),'checked_statistic_functions','exec'),ns)
rng=np.random.default_rng(42);a=rng.integers(0,8,size=(12,22));b=rng.integers(0,8,size=(12,22))
own=ns['rho_cols'](a,b);ref=np.array([spearmanr(a[:,j],b[:,j]).statistic for j in range(22)])
error=float(np.max(np.abs(own-ref)));assert error<1e-12
perms=np.array(list(itertools.permutations(range(4))));x=np.arange(4,dtype=float)[:,None]
rx=ns['ranked_unit'](x,0);rr=np.einsum('bnd,nd->bd',rx[perms],rx).ravel()
assert np.isclose((rr>=1-1e-12).mean(),1/24)
assert np.isclose((np.abs(rr)>=1-1e-12).mean(),2/24)
assert np.allclose(ns['holm']([.01,.04,.03]),[.03,.06,.06])
idx=rng.integers(0,12,size=(8,12));v=(ns['ranked_unit'](a[idx],1)*ns['ranked_unit'](b[idx],1)).sum(axis=1)
br=np.array([[spearmanr(a[k,j],b[k,j]).statistic for j in range(22)] for k in idx])
berror=float(np.nanmax(np.abs(v-br)));assert berror<1e-12
out={'status':'PASS','rank_formula_vs_scipy_max_error':error,'bootstrap_tied_rank_formula_vs_scipy_max_error':berror,'four_PDO_exact_permutations':24,'perfect_positive_one_sided_p':1/24,'perfect_two_sided_p':2/24,'Holm_known_case_pass':True,'checks_use_synthetic_data_only':True,'scientific_validity_not_established_by_numerical_checks':True}
(R/'statistical_implementation_checks.json').write_text(json.dumps(out,indent=2),encoding='utf-8');print(json.dumps(out,indent=2))
