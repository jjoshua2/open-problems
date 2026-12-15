"""Full Sz=0 exact diagonalisation (no spatial symmetry) of the 4x4 J1-J2 torus, to check that the
symmetry sector used by ed_j1j2.py contains the true ground state there. Apache-2.0."""
import sys, itertools, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla
L=4; N=16; J2=float(sys.argv[1])
bonds=[]
for x in range(L):
    for y in range(L):
        i=x*L+y
        for dx,dy,J in ((1,0,1.0),(0,1,1.0),(1,1,J2),(1,-1,J2)):
            j=((x+dx)%L)*L+(y+dy)%L
            bonds.append((i,j,J))
states=[sum(1<<b for b in c) for c in itertools.combinations(range(N),N//2)]
idx={s:k for k,s in enumerate(states)}
r=[];c=[];v=[]
for k,s in enumerate(states):
    d=0.0
    for i,j,J in bonds:
        if ((s>>i)&1)==((s>>j)&1): d+=0.25*J
        else:
            d-=0.25*J; t=s^(1<<i)^(1<<j); r.append(idx[t]); c.append(k); v.append(0.5*J)
    r.append(k);c.append(k);v.append(d)
H=sp.csr_matrix((v,(r,c)),shape=(len(states),)*2)
w=sla.eigsh(H,k=3,which='SA')[0]; w.sort()
print("J2",J2,"full Sz=0 lowest 3 E/site:",w/N)
