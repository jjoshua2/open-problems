"""Exploratory N=14 cubic near-equilateral density correlations, charge and spin."""
from itertools import product
import numpy as np
import json, sys
from pathlib import Path
from modes import setup

N,dim,rs,L = setup(51)
# Use small integer orbits without length-9 degeneracy. One of each +/- triad.
grid = np.array([g for g in product(range(-3,4),repeat=3) if 3<=sum(x*x for x in g)<=12])
lookup = {tuple(g):i for i,g in enumerate(grid)}
ms = (grid**2).sum(1)
groups = {}
for i,u in enumerate(grid):
    for j,v in enumerate(grid):
        k = lookup.get(tuple(-u-v),-1)
        if not i<j<k or tuple(u)>tuple(u+v):
            continue
        lengths = [int(ms[g]) for g in [i,j,k]]
        if max(lengths)-min(lengths)>3 or 9 in lengths:
            continue
        key = 'ccc_'+'_'.join(map(str,sorted(lengths)))
        groups.setdefault(key,[]).append((i,j,k))
        for a,b,c in [(i,j,k),(j,k,i),(k,i,j)]:
            key = 'css_'+'_'.join(map(str,[int(ms[a])]+sorted([int(ms[b]),int(ms[c])])))
            groups.setdefault(key,[]).append((a,b+len(grid),c+len(grid)))
names = sorted(groups)

def values(r):
    # Charge weights +1, spin weights +/-1. Subtract self-contractions in both channels.
    ph = np.exp(1j*((r @ grid.T)*(2*np.pi/L)))
    up,down = ph[:,:7].sum(1), ph[:,7:].sum(1)
    rho = np.column_stack([up+down,up-down])
    p = np.abs(rho)**2
    cols = []
    for name in names:
        i,j,k = np.array(groups[name]).T
        t = (rho[:,i]*rho[:,j]*rho[:,k]).real - p[:,i]-p[:,j]-p[:,k]+2*N
        cols.append(t.mean(1)/N**1.5)
    return np.column_stack(cols)

def stats(seed):
    z = np.load(f"51/{seed}.npz")
    x = z['x'].reshape(-1,N,3)
    e = z['e']
    f = np.vstack([values(x[s:s+256]) for s in range(0,len(x),256)])
    sd = f.std(0)
    infl = (2*(f-f.mean(0))/sd*(e.ravel()-e.mean())[:,None]*1e6/N).reshape(len(e),-1,len(names)).mean(1)
    y = infl.mean(0)
    se = infl.std(0,ddof=1)/np.sqrt(len(e))
    print(seed,len(names),[(names[i],round(float(y[i]/se[i]),2)) for i in np.argsort(-abs(y/se))[:6]],flush=True)
    out = {name:dict(gradient=float(v),chain_se=float(t),sd=float(s)) for name,v,t,s in zip(names,y,se,sd)}
    Path(f"{seed}-sc.json").write_text(json.dumps(out,indent=2)+"\n")
if __name__ == "__main__":
    for arg in sys.argv[1:]:
        stats(int(arg))
