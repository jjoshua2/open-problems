"""Exact 4x4 energies (own Hamiltonian, Sz=0), independent of the author's files."""
import sys,json
import numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import eigsh
L=4;N=16
st=np.array([s for s in range(1<<N) if bin(s).count('1')==8]); pos=np.full(1<<N,-1); pos[st]=np.arange(len(st))
def part(vecs):
    H=sp.csr_matrix((len(st),)*2)
    for x in range(L):
        for y in range(L):
            for dx,dy in vecs:
                a=x*L+y; b=((x+dx)%L)*L+(y+dy)%L
                za=(st>>a)&1; zb=(st>>b)&1; d=za!=zb
                H=H+sp.diags(np.where(d,-.25,.25))+sp.csr_matrix((np.full(d.sum(),.5),(pos[st[d]^(1<<a)^(1<<b)],np.where(d)[0])),shape=H.shape)
    return H
H1=part([(1,0),(0,1)]);H2=part([(1,1),(1,-1)])
out={}
for v in ['0','1/10','1/5','3/10','2/5','9/20','1/2','11/20','3/5','7/10','4/5','1','3/2','5','50']:
    a,*b=v.split('/'); j=float(a)/float(b[0]) if b else float(a)
    w=eigsh(H1+j*H2,k=3,which='SA',tol=1e-12)[0]; w.sort(); out[v]=w[0]/N; print(v,w[:3]/N)
json.dump(out,open('out/ed4.json','w'))
