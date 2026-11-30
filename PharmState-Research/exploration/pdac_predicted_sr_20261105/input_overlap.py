from pathlib import Path
import sys,json,itertools
R=Path(__file__).resolve().parent;P=R.parents[2];D=P/'PharmState-Research/expression/GSE217956';sys.path[:0]=[str(D/'.validation_deps'),str(D/'.scipy_compat')]
import pandas as pd
sigs=json.loads((R/'assets/drug_signatures.json').read_text());programs=json.loads((R/'assets/state_programs.json').read_text());rows=[];pairs=[]
native=set((P/'PharmState-Research/scoring/signature_validation_20261105/inputs/pdac03/genes.txt').read_text().splitlines())
for s in sigs:
 allg=set(s['up'])|set(s['down'])
 for prog,genes in programs.items():
  g=set(genes);overlap=sorted(g&allg);rows.append(dict(signature_id=s['signature_id'],drug=s['measured_drug'],study=s['study'],primary=s['primary_for_drug'],program=prog,n_program_genes=len(g),n_native_program_genes=len(g&native),n_signature_genes=len(allg),overlap_count=len(overlap),native_overlap_count=len(g&allg&native),overlap_fraction_program=len(overlap)/len(g),up_overlap=len(g&set(s['up'])),down_overlap=len(g&set(s['down'])),native_up_overlap=len(g&set(s['up'])&native),native_down_overlap=len(g&set(s['down'])&native),overlap_genes=';'.join(overlap)))
for a,b in itertools.combinations(sigs,2):
 au,ad,bu,bd=map(set,[a['up'],a['down'],b['up'],b['down']]);aa=au|ad;bb=bu|bd
 pairs.append(dict(signature_A=a['signature_id'],drug_A=a['measured_drug'],primary_A=a['primary_for_drug'],signature_B=b['signature_id'],drug_B=b['measured_drug'],primary_B=b['primary_for_drug'],same_arm_overlap=len(au&bu)+len(ad&bd),opposite_arm_overlap=len(au&bd)+len(ad&bu),all_input_jaccard=len(aa&bb)/len(aa|bb)))
pd.DataFrame(rows).to_csv(R/'summaries/signature_state_input_overlap.csv',index=False);pd.DataFrame(pairs).to_csv(R/'summaries/signature_pair_input_overlap.csv',index=False)
print(pd.DataFrame(rows).query('primary and program=="cycle_program"')[['drug','overlap_count','native_overlap_count','n_native_program_genes','native_up_overlap','native_down_overlap']].to_string(index=False))
