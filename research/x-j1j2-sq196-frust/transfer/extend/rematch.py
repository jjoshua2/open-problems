"""Independent, matched-kernel first-order control on all hosts, in transfer/."""
from pathlib import Path
import time,ctypes as ct
import numpy as np
import pair,geometry
from extend.linear import report

def run(p,seed,mix=.05,label='mixed1'):
    z=np.load(p)
    a,b,edges,j=geometry.cell(str(z['name']))
    n=a*b
    c=pair.Cell(n,edges,j,z['f'])
    steps=256 if n<=216 else 128 if n<=256 else 96
    if label.startswith("ab") and n==192: steps=128
    m=16
    fn=ct.CDLL('extend/first.so').first
    i,ip,dp=ct.c_int,pair.ip,pair.dp
    fn.argtypes=[i,i,ip,ip,dp,dp,dp,i,ct.c_long,i,i,ip,dp,ip,dp,ct.c_double]
    fn.restype=None
    x=np.concatenate([z['x'][:8],c.start(8,seed)]).astype(np.int32)
    assert x.shape==(m,n) and np.all(x.sum(1)==0) and np.all(abs(x)==1)
    o=np.full((m,steps,4),np.nan)
    xs=np.zeros((m,steps,n),np.int32)
    acceptance=np.zeros(m)
    start=time.process_time()
    fn(n,len(j),c.bi,c.bj,c.J,c.f,z['oldtw'],m,seed,400,steps,x,o,xs,acceptance,mix)
    assert np.isfinite(o).all() and (abs(xs)==1).all() and (xs.sum(2)==0).all()
    out=Path('out')/(label+'-'+p.stem+'-'+str(seed)+'.npz')
    with out.open('xb') as f:
        np.savez_compressed(f,o=o,xs=xs.astype(np.int8),a=acceptance,seed=seed,
                            tw=z['oldtw'],cpu=time.process_time()-start)
    d=report(out)
    print(out,d['all']['mean'],d['all']['sigma'],d['start_z'],d['cpu'],flush=True)

if __name__=='__main__':
    for p in sorted(Path('extend').glob('*.npz')):
        if 'oldtw' in np.load(p): run(p,928703)
