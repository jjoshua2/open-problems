"""Carry a doubled-cell pair function to a larger box: python growwide.py small.npz box out.npz.  f(i, j) = f_small at the same displacement if that is also a shortest one in the small box, else 0."""
import sys, itertools, numpy as np; from wide import Box
z=np.load(sys.argv[1]); s=Box(str(z['box'])); B=Box(sys.argv[2]); sh=np.array(list(itertools.product((-1,0,1),repeat=3))); f=z['f'].astype(float); g=np.zeros((B.N,B.N)); m=np.array([s.ix[s.key(p)] for p in B.pos])
for i in range(B.N):
    d=B.pos-B.pos[i]; im=d[None]+(sh@B.L)[:,None]; n=np.linalg.norm(im,axis=2); r=n.min(0); near=n<r+1e-6; e=np.zeros(B.N)
    for t in range(len(sh)):
        k=near[t]; v=im[t][k]; w=np.linalg.norm(v[None]+(sh@s.L)[:,None],axis=2); ok=np.linalg.norm(v,axis=1)<w.min(0)+1e-6; ties=(w<w.min(0)+1e-6).sum(0); J=np.flatnonzero(k)[ok]; e[J]+=f[m[i],[s.ix[s.key(p)] for p in B.pos[i]+v[ok]]]/ties[ok]/near[:,J].sum(0)
    g[i]=e
g=(g+g.T)/2; np.fill_diagonal(g,0); x=np.array([np.random.default_rng(q).permutation(np.repeat([1,-1],B.N//2)) for q in range(16)],np.int32); np.savez(sys.argv[3],f=g,x=x,hist=[],box=sys.argv[2]); print('kept',(np.abs(g)>0).mean().round(3))
