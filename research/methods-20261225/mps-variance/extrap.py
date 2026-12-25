import numpy as np, json, glob
from scipy.optimize import brentq
def rows(f): return [json.loads(l) for l in open(f) if '"path"' in l]
def poly2(V,E): return np.polyfit(V[-3:],E[-3:],2)[-1]
def lin(V,E): return np.polyfit(V[-2:],E[-2:],1)[-1]
def law(V,E,kind):                                   # three last points, E0 such that the law is exact
    v,e=V[-3:],E[-3:]
    def f(E0):
        d=e-E0; y=np.log(d) if kind=='pow' else v/d; x=np.log(v)
        return (y[2]-y[1])/(x[2]-x[1])-(y[1]-y[0])/(x[1]-x[0])
    g=e[-1]-np.geomspace(1e-7,3*(e[0]-e[-1])+1e-3,4000)[::1]; s=[f(x) for x in g]
    for a,b,p,q in zip(g,g[1:],s,s[1:]):
        if p*q<0 and abs(p)<1e6: return brentq(f,a,b)
    return np.nan
def chi(C,E): return np.polyfit(1/C[-3:],E[-3:],2)[-1]
if __name__=='__main__':
    truth={'4x4':(-9.029868687223,'exact'),'4x6':(-15.380635416,'700 multiplets')}
    for s,(t,w) in truth.items():
        R=[r for r in rows(f'r_{s}.log') if r['var']>1e-4]; V=np.array([r['var'] for r in R]); E=np.array([r['E'] for r in R]); C=np.array([r['chi'] for r in R],float); print(s,'reference',t,w)
        for k in range(3,len(R)+1):
            v,e,c=V[:k],E[:k],C[:k]; gap=e[-1]-t
            print(f"  up to chi {int(c[-1]):5d} gap {gap:.5f} | error/gap: linear {(lin(v,e)-t)/gap:+.2f} quadratic {(poly2(v,e)-t)/gap:+.2f} power {(law(v,e,'pow')-t)/gap:+.2f} log-omega {(law(v,e,'log')-t)/gap:+.2f} 1/chi {(chi(c,e)-t)/gap:+.2f}  | omega=V/gap {v[-1]/gap:.2f}")
