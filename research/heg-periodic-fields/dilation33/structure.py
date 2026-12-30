# SPDX-License-Identifier: Apache-2.0
"""Fixed q, exact finite-cell exchange, first-star triplets and disjoint bonds."""
import argparse
from itertools import product
from pathlib import Path
import time
import resource
import numpy as np
from order import geometry,frames,ratios,stats,CUT
from star import triangles,moments,free
from trial33 import Trial,OUT
from sample import load,eq,read,compact,sha

STRIDE=16
M=(2,6)

def reference(n,t,L,groups,basis):
    occupied=Trial(n,'G',t).parent.site
    d=dict(n=n,tw=t,spin='gasP',occupied=occupied)
    f=free(d,basis)
    inv=np.linalg.inv(2*np.pi*np.linalg.inv(L.T))
    u=np.vstack([occupied,-occupied])@inv-np.array([1,t])*.5
    eq(u,np.rint(u),1.e-9)
    occ=np.rint(u).astype(int)
    filled=set(map(tuple,occ))
    assert len(filled)==n
    for k,v in groups.items():
        h=v@inv
        eq(h,np.rint(h),1.e-9)
        outside=[sum(tuple(i) not in filled for i in occ+q) for q in np.rint(h).astype(int)]
        f[k]=np.mean(outside)/n**2
    eq(f['star.power'],f['Bragg'],1.e-12)
    return f

def measure(x,L,groups,edges,basis):
    a=frames(x,L,groups,edges,M)
    z=moments(x,basis)
    eq(z[:,0,0],a['Bragg'],1.e-12)
    for i,k in enumerate(['star','tilted']):
        a[k+'.triplet']=z[:,i,1]
    a['tripletExcess']=z[:,0,1]-z[:,1,1]
    a['powerExcess']=z[:,0,0]-z[:,1,0]
    # Do not give literal dots to order.ratios except in its shell fields.
    for k in ('star','tilted'):
        a[k+'Triple']=a.pop(k+'.triplet')
    return a

def sums(a,w):
    out={k:(z.reshape(w.shape)*w).sum(1) for k,z in a.items()}
    out['mass']=w.sum(1)
    return out

def run(n,p,t,r):
    tick=time.monotonic()
    x,y,c=load('local',n,p,t,r)
    dest=OUT/('order'+c['key']+'.json')
    meta=dict(reference=sha(OUT/(c['key']+'.json')),stride=STRIDE,cut=CUT,
              code={f:sha(Path(f)) for f in ('dilation33/structure.py','grid/order.py','motion/star.py')})
    if dest.exists():
        assert read(dest)['meta']==meta
        return
    L,groups,edges,safe=geometry(n)
    # Same physical q in scaled coordinates on both shapes.
    groups['fixed']=(np.array([[2,1]])@groups['Bragg'][:2])/8
    assert edges[0]>=2*CUT and edges[-1]<safe
    basis,info=triangles(n)
    base=reference(n,t,L,groups,basis)
    sl=slice(STRIDE//2,None,STRIDE)
    z=x[:,sl].reshape(-1,n,2)
    rows=[measure(z[i:i+32],L,groups,edges,basis) for i in range(0,len(z),32)]
    cols={k:np.concatenate([v[k] for v in rows]) for k in rows[0]}
    eq(cols['Bragg'],y[:,sl,7].ravel(),1.e-10)
    w=y[:,sl,0]
    trace={k:sums(cols,v) for k,v in [('local',w),('carry',w*np.exp(-2*y[:,sl,5]))]}
    estimates={k:ratios(u,edges,M) for k,u in trace.items()}
    estimates['change']={k:u-estimates['carry'][k] for k,u in estimates['local'].items()}
    report={k:{f:stats(v) for f,v in vals.items()} for k,vals in estimates.items()}
    compact(dest,dict(meta=meta,key=c['key'],edges=edges,geometry=groups,triangles=info,free=base,
                      seconds=time.monotonic()-tick,peakKiB=resource.getrusage(0).ru_maxrss,
                      sums=trace,stats=report))
    print(c['key'],*[report['local'][k] for k in ('Bragg','fixed','tripletExcess','r5.6_6.4.connected6')])

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    ap=argparse.ArgumentParser()
    ap.add_argument('reps',type=int,nargs='+')
    args=ap.parse_args()
    for r,n,p,t in product(args.reps,(64,128),'GC',(0,1)):
        run(n,p,t,r)
