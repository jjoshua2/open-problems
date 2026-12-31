"""Energies of partial symmetry sums from a finished symm run. usage: subs.py OUT.npz n SUBSET:CHI ..."""
import sys, numpy as np
z=np.load(sys.argv[1]); a,e,mul,nm=z['a'],z['e'],z['mul'],list(z['names']); n=int(sys.argv[2]); m,N=a.shape; w=(a**2).mean(0)
def pair(k): return (a*a[mul[k]]).mean(0)/w,(a*a[mul[k]]*e[mul[k]]).mean(0)/w
base=pair(0)[1]
for q in sys.argv[3:]:
    s,c=q.split(':'); s=[nm.index(v) for v in s.split(',')]; c=[float(v) for v in c.split(',')]; S=H=0
    for k,f in zip(s,c): x,y=pair(k); S,H=S+f*x,H+f*y
    v=H.mean()/S.mean(); d=(H-v*S)/S.mean()-(base-base.mean()); print(f'{q:28s} weight {S.mean()/len(s):.4f} energy {v:.5f} change {(v-base.mean())/n*1e6:+.1f}({d.std()/N**.5/n*1e6:.1f}) millionths per site, single state {base.mean()/n:.6f}')
