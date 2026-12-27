"""Search for a second direction after harmonics.py. Uses only old parent configurations."""
from itertools import product
from pathlib import Path
import sys, json
import numpy as np
from closure import L, tilt
from triangles import orbits

OUT = Path('followup/evidence')
BASE = json.loads(Path('closure-frozen.json').read_text())
Q = np.array([(a,b) for a,b in product(range(-8,9),repeat=2)
              if (a,b)>(0,0) and a*a+b*b<=68])
LOOKUP = {tuple(q):i for i,q in enumerate(Q)}
def label(q):
    a,b = sorted(abs(q))
    return f'{a}{b}'
ORBIT = {k:np.array([i for i,q in enumerate(Q) if label(q)==k])
         for k in sorted(set(map(label,Q)))}
def key(t):
    area, sq = t
    return f'T{area}_'+'_'.join(map(str,sq))
TRI = {key(k):np.array([t for t in v if tuple(t[0])<tuple(-i for i in t[2])])
       for k,v in orbits().items()}
TRI_IX = {k:np.array([[LOOKUP[tuple(q)] if tuple(q)>(0,0) else
                       len(Q)+LOOKUP[tuple(-a for a in q)] for q in t]for t in v])
          for k,v in TRI.items()}

def features(x):
    z = (x.reshape(-1,21,2) * (2*np.pi/L)) @ Q.T
    rho = np.cos(z).sum(1) + 1j*np.sin(z).sum(1)
    power = (rho.real**2 + rho.imag**2)/21
    cols = {}
    for k, mask in ORBIT.items():
        p = power[:,mask]
        cols['P'+k] = p.mean(1)
        cols['R'+k] = (p*p).mean(1)
    r = np.hstack((rho,rho.conj()))
    for k,t in TRI_IX.items():
        values = r[:,t]
        cols[k] = (values.prod(2).real-(abs(values)**2).sum(2)+42).mean(1)/(21**1.5)
    return cols

def current(x,g,e):
    u,du,lu = tilt(x,BASE)
    return u,(e-.5*lu-(du*(g+.5*du)).sum(1))*1e6/21

def pilot(seed):
    z = np.load(f'39/{seed}.npz')
    e = z['e']
    x = z['x'].reshape(-1,42)
    g = z['g'].reshape(-1,42)
    vals,ens = [],[]
    for start in range(0,len(x),256):
        ix = slice(start,start+256)
        cols = features(x[ix])
        vals.append(np.column_stack(list(cols.values())))
        ens.append(np.column_stack(current(x[ix],g[ix],e.ravel()[ix])))
    f = np.vstack(vals)
    u,y = np.vstack(ens).T
    w = np.exp(2*u)
    w /= w.mean()
    df = f - w@f/len(w)
    dy = y - w@y/len(w)
    # Independent chain influence for a weighted covariance.
    slope = 2*(df.T@(w*dy))/len(w)
    raw = (2*df*dy[:,None]-slope)*w[:,None]
    err = raw.reshape(*e.shape,-1).mean(1).std(axis=0,ddof=1)/np.sqrt(len(e))
    result = {k:[v,s] for k,v,s in zip(cols,slope,err)}
    (OUT/f'scan-{seed}.json').write_text(json.dumps(result,indent=2)+'\n')
    print('Highest residual slopes by |z|',seed,
          [(k,round(float(v/s),2))for k,(v,s)in sorted(result.items(),key=lambda p:-abs(p[1][0]/p[1][1]))[:14]],flush=True)

if __name__=='__main__':
    for arg in sys.argv[1:]:
        pilot(int(arg))
