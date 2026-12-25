"""Random positive Z and random multipliers on 8x8 with a reduced operator set: exercises every table entry."""
import sys; sys.dont_write_bytecode=True
sys.path.insert(0,'../..')
import pickle,certify,solve,numpy as np
from fractions import Fraction
for n,u,j in((100,2,1),(100,25,12),(144,25,12),(196,2,1)):   # energy vector c at 10x10..14x14: 2n equal terms added one by one
    t=.75*(u if j is None else u)/(n*u); s=np.bincount(np.zeros(2*n,int),np.full(2*n,t))[0]; e=Fraction(3,4)*2
    print('c at',n,'sites: relative error %.1f u'%(abs(Fraction(float(s))-e)/e*2**53))
opts=dict(triples=2,quads=2); rng=np.random.default_rng(5)
P=certify.problem('square',8,'12/25',log=lambda *a,**k:None,**opts); Z=[]
for b in P.blocks:
    Z.append([]); 
    for _ in b.k: a=rng.normal(size=(b.n,b.n+2))*1e-2; Z[-1].append(a@a.T)
lam=rng.normal(size=P.B.shape[0])*1e-4
pickle.dump(dict(Z=Z,lam=lam,bound=float('nan')),open('out/square8_12-25.pkl','wb')); print('n',[b.n for b in P.blocks],'keys',len(P.keys),'eq',P.B.shape[0])
r=solve.floor(P,Z,lam)[1]; f=P.most>1; print('author: value %.12f sum3 %.12f sum4 %.12f'%(r[0],abs(r[1:][~f[1:]]).sum(),abs(r[f]).sum()))
import resource; print(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e3,'MB')
