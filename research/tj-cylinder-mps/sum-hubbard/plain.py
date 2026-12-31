"""single and summed energy on the same samples of the single state, 4x4"""
import numpy as np, sys; sys.path.insert(0,'..')
from hubsum import Hub, One
S=Hub('t44s.npz',8.); n=S.n; r=np.random.default_rng(5); x=np.repeat(np.load('../x44.npy')[:16],32,0).astype(np.int8); one=lambda y: One.logpsi(S,y); la,_=one(x); A=[]; k=np.arange(len(x)); rows=[]
for s in range(3200):
    q=n*r.integers(2,size=len(x)); a,b=r.integers(n,size=(2,len(x))); y=x.copy(); y[k,q+a],y[k,q+b]=x[k,q+b],x[k,q+a]; lb,_=one(y); g=np.log(r.random(len(x)))<2*(lb-la); x[g]=y[g]; la[g]=lb[g]
    if s>=400 and s%20==0: f,e=S.act(x); l,sg=S.logpsi(x); E=S.eloc(x); w=np.exp(2*(l-la)); rows.append((e/f, w, w*E))
R=np.array([[c for c in q] for q in rows]); a,w,we=R[:,0].ravel(),R[:,1].ravel(),R[:,2].ravel(); v=we.mean()/w.mean(); print('single',a.mean()/n,a.std()/len(a)**.5/n,'sum',v/n,((we-v*w)/w.mean()).std()/len(a)**.5/n,'errors ignore correlation')
