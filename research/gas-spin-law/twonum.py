"""Liquid-crystal energy gap = a/rs^1.5 - b/rs. Fits, held-out tests, rivals. Energies in uHa per electron."""
import json,math,numpy as np
S=json.load(open('research/heg-periodic-fields/lattice/data/summary.json'))
D={c+' (our matched cells)':[(float(r),*v['gap']) for r,v in S[c].items()] for c in ('tri','bcc')}
D['2D DMC infinite, AF crystal - para fluid (Drummond Needs 2009)']=[(20,76,4.5),(25,23,3.6),(30,4,2.2),(35,-7,1.4),(40,-15,2.2)]
D['2D DMC infinite, F crystal - para fluid']=[(20,110,4.5),(25,43,2.8),(30,9,2.2),(35,-4,1.4),(40,-16,1.4)]
D['2D DMC infinite, F fluid - para fluid']=[(20,92,5),(25,34,2.8),(30,13,1.4),(35,8,1.4),(40,0,1.4)]
D['2D DMC infinite, F crystal - AF crystal']=[(20,34,2.8),(25,20,3.6),(30,5,2.8),(35,3,1.4),(40,-1,2.2),(45,-6,2.2),(50,-3,2.8)]
D['3D DMC infinite, F fluid - para fluid (Azadi Drummond 2022)']=[(30,136.6,8),(40,57,4.5),(60,12.7,3),(80,.8,.9),(100,-1.5,1)]
F={'a/rs^1.5 - b/rs':(lambda r:r**-1.5,lambda r:-1/r),'a/rs^2 - b/rs':(lambda r:r**-2.,lambda r:-1/r),'a/rs^2 - b/rs^1.5':(lambda r:r**-2.,lambda r:-r**-1.5),'line in rs':(lambda r:1.,lambda r:-r),'line in 1/rs':(lambda r:1/r,lambda r:-1.),'line in ln rs':(lambda r:1.,lambda r:-math.log(r))}
def fit(q,f):
    X=np.array([[f[0](r)/s,f[1](r)/s] for r,g,s in q]);y=np.array([g/s for r,g,s in q]);C=np.linalg.inv(X.T@X);return C@X.T@y,C
def root(p,f):
    from math import log
    g=lambda r:p[0]*f[0](r)+p[1]*f[1](r);lo,hi=5,400;x=np.geomspace(lo,hi,4000);v=np.array([g(r) for r in x]);i=np.where(v[:-1]*v[1:]<0)[0];return x[i[0]] if len(i) else float('nan')
for k,d in D.items():
    print('\n'+k)
    for n,f in F.items():
        p,C=fit(d,f);chi=sum(((g-p[0]*f[0](r)-p[1]*f[1](r))/s)**2 for r,g,s in d)
        rng=np.random.default_rng(0);rt=[root(fit([(r,g+s*rng.normal(),s) for r,g,s in d],f)[0],f) for _ in range(200)]
        half=d[:(len(d)+1)//2] if len(d)>5 else d[:3];q,Cq=fit(half,f);rest=d[len(half):]
        z=[((g-q[0]*f[0](r)-q[1]*f[1](r))/math.sqrt(s*s+np.array([f[0](r),f[1](r)])@Cq@np.array([f[0](r),f[1](r)]))) for r,g,s in rest]
        print(f'  {n:18s} chi2 {chi:7.1f}/{len(d)-2}  rs* {np.nanmean(rt):6.1f}±{np.nanstd(rt):.1f}  a={p[0]:.0f} b={p[1]:.0f} | fit first {len(half)}, z of rest: '+' '.join('%+.1f'%x for x in z))
