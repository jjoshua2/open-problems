# SPDX-License-Identifier: Apache-2.0
"""Paired endpoint, learning and interaction estimates. Preserve rejected rows."""
from length_bridge import *
from first_score import cs
from base import save
def contrasts():
    for j in range(2):
        def arm(a,s):return f'{a}{j}_{s}'
        for a,b in [('plasma','shift'),('plasma','edge'),('prior','edge'),('shift','edge'),('prior','shift')]:
            for s in steps:
                yield f'{j}_{a}-{b}_{s}',[arm(a,s),arm(b,s)],[1,-1]
            yield f'{j}_{a}-{b}_decay',[arm(k,s) for s in (24,120) for k in (a,b)],[1,-1,-1,1]
        for a in arms:
            for s in [24,64]:
                yield f'{j}_{a}_{s}-120',[arm(a,s),arm(a,120)],[1,-1]
            yield f'{j}_ref-{a}',['ref',arm(a,120)],[1,-1]
def window(k,i):
    r,x,_,rates,_=source(k,i)
    t=np.load(folder/f'{k}{i}.npz')
    assert list(t['labels'])==labels and np.isfinite(t['z']).all()
    Z=dict(zip(labels,t['z'],strict=True))
    P=dict(zip(labels,t['pressure'],strict=True))
    A={n:cs.describe(a) for n,a in Z.items()}
    mode=cs.rhat((abs(np.exp(2j*np.pi*x).mean(1))**2).mean(1).reshape(24,80))
    p=t['proposal']
    prop=cs.describe(np.stack([p*0,p],2))
    diff=t['diff'].item()
    move=rates[:,0].min()
    ok=bool(move>0 and mode<=1.05 and prop['ok'] and diff<1.e-7 and max(P[n] for n in guide)<0)
    gains={}
    for n,cols,co in contrasts():
        d=cs.diag([Z[key] for key in cols],dict(enumerate(co)))
        d['admit']=bool(ok and cs.valid(d) and all(P[key]<0 and A[key]['ok'] for key in cols))
        gains[n]=d
    return dict(ok=ok,proposal=prop,mode=mode,move=move,diff=diff,pressure=P,arms=A,gains=gains)
def pool(ds):
    x=np.array([d['value'] for d in ds])
    return dict(value=[x[:,0].mean(),np.linalg.norm(x[:,1])/len(ds)],admit=all(d['admit'] for d in ds))
def summary(d):
    out={}
    for r,ks in [(50,'ab'),(42,'cd')]:
        g={}
        for n,cols,co in contrasts():
            early,late=[pool([d[k+str(i)]['gains'][n] for k in ks]) for i in range(2)]
            v,e=late['value']
            g[n]=dict(early=early,late=late,
                   positive=bool(early['admit'] and early['value'][0]>0 and late['admit'] and v>2*e),
                   within_one=bool(late['admit'] and abs(v)+2*e<1))
        tests={n:all(g[f'{j}_{n}'][k] for j in range(2)) for n,k in
               [('plasma-shift_decay','positive'),('plasma-shift_120','within_one'),
                ('plasma-edge_24','positive'),('prior-edge_120','within_one')]}
        out[str(r)]=dict(gains=g,tests=tests)
    return out
if __name__=='__main__':
    d={}
    for k in (sys.argv[1:] or runs):
        for i in [0,1]:
            v=d[k+str(i)]=window(k,i)
            save(folder/f'{k}{i}.json',v)
            print(k,i,v['ok'],[n for n,s in v['gains'].items() if not s['admit']],flush=True)
    if not sys.argv[1:]:save(folder/'summary.json',summary(d))
