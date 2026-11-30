from common import *
from scipy.stats import spearmanr
old=pd.read_csv(SYN/'tables/all_gene_effect_concordance.csv')
reference=pd.read_csv(R/'runs/real__CTRP__ucell_signed/gene_results.csv.gz').set_index('gene')
rows=[]
for method,family in [('ucell_signed','alternative_source_ucell_signed'),('bcs','alternative_source_bcs')]:
    target=pd.read_csv(R/f'runs/real__PRISM__{method}/gene_results.csv.gz').set_index('gene')
    gg=reference.index.intersection(target.index)
    rho=float(spearmanr(reference.loc[gg,'logFC'],target.loc[gg,'logFC']).statistic)
    a=old[old.drug.eq('paclitaxel')&old.family.eq(family)].iloc[0]
    assert len(gg)==int(a.n_common_genes) and abs(rho-a.logFC_Spearman)<1e-12
    rows.append(dict(old_family=family,reference='CTRP_UCell_q25',target='PRISM_'+method+'_q25',n_genes=len(gg),old_rho=float(a.logFC_Spearman),reproduced_rho=rho))
jsave(R/'gene_reference_reconciliation.json',dict(utc=now(),status='PASS_DIFFERENT_REFERENCE_DEFINITIONS_RECONCILED',checks=rows,explanation='The old table compared every sensitivity contrast to the main CTRP UCell q25 model. Thus old PRISM Beyondcell rho=-0.0901 is a cross-source AND cross-method comparison. The new primary source comparison holds the method fixed: CTRP Beyondcell versus PRISM Beyondcell rho=-0.4583. Both old values reproduce exactly; no gene results or inferential analysis changed.',sources=[dict(path=str(p),sha256=sha(p)) for p in [SYN/'tables/all_gene_effect_concordance.csv',OLD/'summarize_de.py']]))
event('gene_reference_definition_check','completed',['statistical-analysis'],['old all_gene_effect_concordance.csv','old summarize_de.py','runs/real*/gene_results.csv.gz'],['gene_reference_reconciliation.json'],'Reproduced old primary-UCell-reference rho values exactly; clarified difference from new same-method cross-source comparisons. No refitting or result replacement.')
print('OLD_REFERENCE_RHO_REPRODUCED',rows,flush=True)
