# Transfer doubled tetra variance witnesses to square checkerboard and crossed-ruby S=1.
# All connected supports through 4, actual cycle types, exact new triangle cuts,
# imported independently audited local checkerboard ring functional, entropy.
from itertools import product,permutations,combinations
from collections import Counter,defaultdict
from fractions import Fraction as F
from math import factorial,isqrt,ceil,floor
import numpy as np
from scipy.linalg import cholesky
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
D=((1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1))
def move(p,d,L):return ((p[0]+d[0])%L,(p[1]+d[1])%L)
def adjacency(kind,L):
    roots=list(product(range(L),repeat=2));adj={}
    if kind=='CB':
        for p in roots:
            a=(-1)**sum(p)
            adj[p]={move(p,d,L)for d in ((1,0),(-1,0),(0,1),(0,-1),(1,a),(-1,-a))}
    else:
        for p in roots:
            for j in range(6):
                q={(p,(j-1)%6),(p,(j+1)%6)}
                for k in (j,(j-1)%6):
                    r=move(p,D[k],L);q.update({(r,(k+3)%6),(r,(k+4)%6)})
                adj[p,j]=q
    assert all(len(x)==6 for x in adj.values())and all(p in adj[q]for p in adj for q in adj[p])
    return adj
def tetra(adj):
    tets={frozenset((p,)+a)for p in adj for a in combinations(adj[p],3)if all(y in adj[x]for x,y in combinations(a,2))}
    E={frozenset((p,q))for p in adj for q in adj[p]}
    assert len(tets)*2==len(adj)and len(E)==3*len(adj)
    assert Counter(frozenset(e)for t in tets for e in combinations(t,2))==Counter({e:1 for e in E})
    own={p:[t for t in tets if p in t]for p in adj};assert all(len(z)==2 for z in own.values())
    return tets,own,E
def canon(inc,n):
    deg=[sum(len(x)-1 for x in inc if i in x)for i in range(n)]
    groups=[[i for i,d in enumerate(deg)if d==v]for v in sorted(set(deg))]
    out=[]
    for seq in product(*(permutations(g)for g in groups)):
        order=sum((list(x)for x in seq),[]);p={i:j for j,i in enumerate(order)}
        out.append(tuple(sorted(tuple(sorted(p[i]for i in x))for x in inc)))
    return min(out)


from scipy.sparse import eye,diags
def matrices(inc):
    n=max(sum(inc,[]))+1
    ms=[x for x in product((-1,0,1),repeat=2*n)if sum(x)==0];N=len(ms);ix={x:i for i,x in enumerate(ms)}
    def xmat(i,j):
        r=[];c=[];v=[]
        for a,x in enumerate(ms):
            if x[i]*x[j]:r.append(a);c.append(a);v.append(x[i]*x[j])
            if x[i]<1 and x[j]>-1:
                y=list(x);y[i]+=1;y[j]-=1;b=ix[tuple(y)]
                r.extend((a,b));c.extend((b,a));v.extend((1,1))
        return coo_matrix((v,(r,c)),shape=(N,N),dtype=np.int64).tocsc()
    links=Counter()
    for t in inc:
        for i,j in combinations(t+[n+i for i in t],2):links[tuple(sorted((i,j)))]+= -1 if (i<n)!=(j<n)else 1
    mats={e:xmat(*e)for e in links}
    A=4*n*eye(N,dtype=np.int64,format='csc')+sum(w*mats[e]for e,w in links.items())

    ee=[(0,1),(1,3),(3,2),(2,0)]  # consistent cyclic orientation
    terms={}
    for p,(i,j) in enumerate(ee):
        for q,(k,l) in enumerate(ee):
            X=xmat(i,n+k);L=xmat(i,j);R=xmat(n+k,n+l)
            C=L@X-X@L;C=-(R@C-C@R);C.eliminate_zeros()
            assert (C-C.T).nnz==0
            terms[p,q]=C
    # Same-copy-symmetric states suffice; use rational unnormalized basis.
    representatives=[min(i,ix[x[n:]+x[:n]])for i,x in enumerate(ms)]
    keys=sorted(set(representatives));ki={r:i for i,r in enumerate(keys)}
    M=coo_matrix((np.ones(N,dtype=np.int64),(np.arange(N),[ki[r]for r in representatives])),shape=(N,len(keys))).tocsc()
    metric=np.asarray(M.sum(axis=0)).ravel();assert set(metric)<={1,2}
    A=M.T@A@M;terms={e:M.T@C@M for e,C in terms.items()}
    assert (A-A.T).nnz==0 and all((C-C.T).nnz==0 for C in terms.values())
    return A,terms,metric,N

inc=[[0,1],[0,2],[1,3],[2,3]]
A,C,d,N=matrices(inc);Z=diags(1/np.sqrt(d));A=(Z@A@Z).toarray()
# orthogonal PSD mode sums, unnormalized integer; factors below absolute.
modes=[[1,1,1,1],[1,-1,1,-1],[1,0,-1,0],[0,1,0,-1]]
K=[]
for v in modes:
    K.append((Z@sum(v[i]*v[j]*C[i,j]for i,j in product(range(4),repeat=2))@Z).toarray())
Ks=[K[0],K[1],K[2]+K[3]]
from scipy.linalg import eigh
from scipy.optimize import minimize
v,z=eigh(A,subset_by_index=(0,0));z=z[:,0];print('raw',v,'slopes',[-z@x@z for x in Ks],flush=True)
def fun(q):
    vals,vec=eigh(A-sum(x*y for x,y in zip(q,Ks)),subset_by_index=(0,0));z=vec[:,0]
    return -vals[0],np.array([z@x@z for x in Ks])
opt=minimize(fun,[.1,.1,.2],jac=True,bounds=[(0,2)]*3,method='L-BFGS-B',options={'ftol':1e-13});print(opt.x,-opt.fun,-2-opt.fun/8,flush=True)
for q in ([.1,.1,.2],opt.x,[.12,0,.2],[0,0,.25]):
    print(q,-fun(q)[0],flush=True)
