"""W = 3: the ring hops. Search and `rows` against exact diagonalisation of the 4 x 3 strip closed in x, 8 or 10 electrons"""
from common import *; import numpy as np, math
import scipy.sparse as sp, scipy.sparse.linalg as sla
from ed import ed
import small_tools as T
m=load(); m.W=W=3; N=int(sys.argv[1]); t0=time.time()
def hops(rows,vert): 
    h={(3*y+a,3*y+b):-1. for y in rows for a,b in ((0,1),(1,2),(0,2))}; h.update({(3*y+x,3*y+3+x):-1. for y in vert for x in range(3)}); return h
H=ed(12,hops(range(4),range(3)),8.,N//2,N//2).tocsr(); w,v=sla.eigsh(H,k=2,which='SA',tol=1e-10); o=np.argsort(w); w=w[o]; v=v[:,o[0]]; print('exact',w,f'{time.time()-t0:.0f}s',flush=True)
K=ed(12,hops((1,2),(1,)),0.,N//2,N//2).tocsr()
import itertools
st=lambda k:[sum(1<<i for i in c) for c in itertools.combinations(range(12),k)]
A=st(N//2); d=np.array([[bin(a&b&(63<<3)).count('1') for b in A] for a in A],float).ravel()*8; exact12=float(v@(K@v)+v@(d*v))
out={((i,2,0),):8. for i in range(W)}
for i,j in [(0,1),(1,2),(0,2)]+[(x,W+x) for x in range(W)]:
    for a,b in ((4,6),(4,7),(5,6),(5,7),(6,4),(6,5),(7,4),(7,5)): out[(i,a,1),(j,b,0)]=T.two(m,a,b)
s=m.Half(m.strip_hamiltonian(out,1e-9),N); s.start(*T.random_left(m,N,int(sys.argv[2]))); s.middle(40)
for i in range(int(sys.argv[3])): x=s.cycle(1800,400,4); print('search',x,s.size(6),f'{time.time()-t0:.0f}s',flush=True)
P=m.Proof(s.A,s.C,N,lambda *a: None); er,xr=P.rows(); print('N',N,'energy: exact %.8f search %.8f'%(w[0],x[0]),'rows one and two: exact %.8f, proof code %.8f, difference %.1e'%(exact12,er,exact12-er),f'{time.time()-t0:.0f}s')
