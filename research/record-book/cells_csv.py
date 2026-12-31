import sys
from groups import *
from ours import load_ours
import csv,os
O=load_ours(); out='data/'; os.makedirs(out,exist_ok=True)
f=lambda r:(None,None,None) if r is None else (r['E'],r['s'],(r['method']+' '+str(r['ansatz'] or '')).strip())
n=0
with open(out+'cells.csv','w',newline='') as h:
    w=csv.writer(h); w.writerow(['instance_id','model','lattice','n_sites','params','solved','exact','exact_sigma','exact_method','best_variational','bv_sigma','bv_method','best_projected','bp_sigma','bp_method','rows_listed','our_best_total','our_sigma','our_source'])
    for i in sorted(byid):
        I=INF[i]; r=byid[i][0]; ex=f(I['ex']); va=f(I['va']); pr=f(I['pr']); u=(None,None,None)
        if i in O: N=r['N']; e,s,src=O[i]; u=(e*1e-6*N,s*1e-6*N,src)
        w.writerow([i,r['model'],r['lattice'],r['N'],json.dumps(r['params'])[:300],I['ex'] is not None,*ex,*va,*pr,len(byid[i]),*u]); n+=1
print(n)
