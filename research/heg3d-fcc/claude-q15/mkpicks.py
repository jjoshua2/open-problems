# open shells: choose the +-k pairs of the last shell that give the lowest exchange energy (pairwise sum, exhaustive or swap search)
import numpy as np, heg, itertools, json
from math import comb
A,_,_=heg.cell('fcc',1,1.); G,e=heg.halfset(A); out={}
for ns in (85,105,35,133,19,161,23,189,141,47,183,61,115,69,145,87):
    nk=(ns-1)//2; lo=np.flatnonzero(e<e[nk]); sh=np.flatnonzero(e==e[nk]); q=nk-len(lo)
    core=np.r_[np.zeros((1,3)),G[lo],-G[lo]]; S=G[sh]; iv=lambda d:1/np.maximum((d**2).sum(-1),1e-30)
    a=np.array([2*iv(s-core).sum()+iv(2*s) for s in S]); W=2*(iv(S[:,None]-S[None])+iv(S[:,None]+S[None])); np.fill_diagonal(W,0)   # each pair holds +-k
    f=lambda c:a[list(c)].sum()+.5*W[np.ix_(c,c)].sum()
    if comb(len(sh),q)<2e4: v=sorted((-f(c),c) for c in itertools.combinations(range(len(sh)),q))
    else:
        r=np.random.default_rng(0); best=[]
        for t in range(200):
            c=list(r.choice(len(sh),q,replace=False)); F=f(c)
            while 1:
                z=[(f(c[:i]+[j]+c[i+1:]),i,j) for i in range(q) for j in range(len(sh)) if j not in c]; m=max(z)
                if m[0]<=F+1e-12: break
                F=m[0]; c[m[1]]=m[2]
            best.append((-F,tuple(sorted(c))))
        v=sorted(set(best))
    out[str(ns)]=[int(i) for i in v[0][1]]; tot=[sum(1 for x in v if abs(x[0]-v[0][0])<1e-9)]; print(ns,'pairs',q,'of',len(sh),'best',v[0][1],'k',np.round(S[list(v[0][1])]@np.linalg.inv(2*np.pi*np.linalg.inv(A).T)).astype(int).tolist()[:4],'spread rel',(v[-1][0]-v[0][0])/abs(v[0][0]),'ties',tot,'sum k^2 anisotropy',np.round(np.linalg.eigvalsh(sum(np.outer(k,k) for k in S[list(v[0][1])]))/q,3))
json.dump(out,open('picks.json','w'))
