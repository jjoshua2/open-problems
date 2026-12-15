# SPDX-License-Identifier: Apache-2.0
from summarize_direct import diagnostic
from replay_triads import pair,combine
import numpy as np,json
seeds=[642831,642832]
data=[dict(np.load(f'direct/v{s}.npz')) for s in seeds]
out={'diagnostics':{s:diagnostic(s) for s in seeds}}
for j,name in [(1,'ibp'),(2,'local')]:
    table={}
    for a,b in [(k,'joint') for k in data[0] if k!='joint']+[('all','pair'),('charge','pair'),('all','charge'),('compact','pair')]:
        rows=[pair(d[a],d[b],j) for d in data]
        table[a+'-'+b]=dict(raw=rows,total=combine(rows))
        print(name,a,b,np.round(rows,3).ravel(),np.round(combine(rows),3))
    out[name]=table
for k,r in out['diagnostics'].items():
    print(k,r['energy'],r['rhat'],r['all-joint'],r['charge-pair'])
with open('mixed.json','w') as f:json.dump(out,f,indent=2,allow_nan=False)
