"""Reproduce the reported donor-weighted MAEs from Supplementary Table S4. Python 3, standard library."""
from pathlib import Path
from collections import defaultdict
from statistics import mean
import csv,math

def reproduce(table):
    per_donor=defaultdict(list)
    with table.open(encoding='utf-8-sig',newline='') as stream:
        for row in csv.DictReader(stream):
            actual=float(row['auc_median'])
            per_donor[row['donor']].append(tuple(abs(actual-float(row[k])) for k in ('prediction_cycle','prediction_cycle_signature')))
    errors=[tuple(mean(col) for col in zip(*v)) for v in per_donor.values()]
    base,extended=map(mean,zip(*errors))
    return len(errors),sum(map(len,per_donor.values())),base,extended,base-extended

if __name__=='__main__':
    result=reproduce(Path(__file__).resolve().parent/'补充表'/'S4_乌得勒支逐株预测.csv')
    n,lines,base,extended,delta=result
    assert (n,lines)==(18,19)
    assert tuple(round(x,5) for x in (base,extended,delta))==(0.10449,0.11274,-0.00826)
    print(f'Donors {n}, lines {lines}, baseline MAE {base:.5f}, extended MAE {extended:.5f}, baseline minus extended {delta:.5f}')

