import json, numpy as np, sys
def load(p):
    d={}
    for l in open(p):
        r=json.loads(l); d[(r['b'],r['c'])]=r
    return list(d.values())
def bs(v, blk):
    ub=np.unique(blk); ms=np.array([v[blk==b].mean() for b in ub]); return v.mean(), ms.std(ddof=1)/np.sqrt(len(ms))
bmin=int(sys.argv[1])
B=[r for r in load('res/e58_basewalk.jsonl') if r['b']>=bmin]
blk=np.array([r['b'] for r in B]); E0=np.array([r['E0'] for r in B])
m0,e0=bs(E0,blk); print('base n',len(B),'%.2f +- %.2f'%(m0,e0))
for t in ['stack_half','frozen_half']:
    R=[r for r in load(f'res/e58_{t}walk.jsonl') if r['b']>=bmin]
    b1=np.array([r['b'] for r in R]); E1=np.array([r['E_'+t] for r in R])
    m1,e1=bs(E1,b1)
    print(t,'direct n',len(R),'%.2f +- %.2f  diff vs base %.2f +- %.2f  (%.2f sigma)'%(m1,e1,m1-m0,np.hypot(e1,e0),(m1-m0)/np.hypot(e1,e0)))
    # paired reweight: difference per block on base walk
    F=np.array([r['F_'+t] for r in B]); Er=np.array([r['E_'+t] for r in B])
    lw=2*(F-F.mean()); w=np.exp(lw-lw.max()); w/=w.sum()
    print('   reweighted %.2f  gain %.2f'%(w@Er, w@Er-E0.mean()))
