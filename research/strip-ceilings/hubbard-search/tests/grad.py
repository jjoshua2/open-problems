"""derivatives of the seam energy against finite differences, and the symmetric role of the path values"""
from common import *; import numpy as np, math
a=load(name='a'); th,st,A,C=a.unpack(); s=a.Half(a.strip_hamiltonian(st,.03),28); s.start(A,C); s.middle(12); s.cycle(200,60,2); Q=a.Proof(s.A,s.C,28,lambda *a:None); G=[a.gate(t) for t in th]
cl={c:Q.cluster(c) for c in ((0,1,2,3),(2,3,4,5),(4,5,6,7),(0,1,6,7))}; ve=Q.vertical()
for seed in (1,2):
    rng=np.random.default_rng(seed); dv={c:{p:rng.normal() for p in v} for c,v in {**cl,**ve}.items()}
    class Moved:
        def __init__(S,t): S.t=t; S.memo={}
        def cluster(S,c): return {p:(v+S.t*dv[c][p],0.) for p,(v,_) in cl[c].items()}
        def vertical(S): return {c:{p:(v+S.t*dv[c][p],0.) for p,(v,_) in x.items()} for c,x in ve.items()}
    for t in (1e-3,1e-2):
        _,_,g=a.seam_energy(G,Moved(0.)); up,dn=a.seam_energy(G,Moved(t))[0],a.seam_energy(G,Moved(-t))[0]; print('derivative along a random direction %.10f, from differences %.10f'%(sum(2*g[c][p]*dv[c][p]*(1 if len(c)==4 else 2) for c in g for p in g[c]),(up-dn)/(2*t)))
