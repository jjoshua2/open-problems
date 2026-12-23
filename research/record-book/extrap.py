import sys
from groups import *
import numpy as np
res=[]
for i,rr in byid.items():
    I=INF[i]; ex=I['ex']
    if ex is None: continue
    r0=rr[0]; N=r0['N']; u=0.25 if r0['model'] in('Heisenberg','J1J2','ShastrySutherland','Kitaev') else 1.0
    for r in rr:
        if r['bt']!='extrapolated': continue
        # best variational row of the same reference
        same=[q for q in rr if q['bt']=='variational' and q['ref']==r['ref'] and not q['flag'] and q['method'].split('-')[0]==r['method'].split('-')[0]]
        d=(r['E']-ex['E'])*u/N; s=math.hypot(r['s'] or 0,ex['s'] or 0)*u/N
        dv=(min(q['E'] for q in same)-ex['E'])*u/N if same else None
        res.append((r0['model'],i,r['method'],r['ansatz'],str(r['detail'])[:50],d,s,dv,r['flag'],str(r['ref'])[:28],ex['method']))
res.sort()
for x in res: print('%-10s %-36s %-7s %-10s err %+.2e +- %.1e  room %s  ratio %s %s| %s | ex:%s'%(x[0],x[1].split('/')[1],x[2],x[3],x[5],x[6],'%.2e'%x[7] if x[7] is not None else None,'%.2f'%(x[5]/x[7]) if x[7] else None,x[8] or '',x[9],x[10]))
v=[x for x in res if x[7] and x[7]>0]
r=np.array([x[5]/x[7] for x in v]); print(len(res),len(v),'median ratio',np.median(r),'frac below exact',np.mean(r<0))
sig=[x for x in res if abs(x[5])>2*x[6]]; print('2-sigma off:',len(sig),'below',sum(x[5]<0 for x in sig))
