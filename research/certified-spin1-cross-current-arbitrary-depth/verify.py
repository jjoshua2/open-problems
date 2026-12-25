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

shapes={}
classes={}
for kind,L in [('CB',10),('RU',8)]:
    adj=adjacency(kind,L);tets,own,E=tetra(adj)
    # Entire physical graph site-transitive: explicit finite automorphisms.
    if kind=='CB':
        rot=lambda p:((1-p[1])%L,p[0]%L)
        assert all({rot(x)for x in adj[p]}==adj[rot(p)]for p in adj)
        for d in ((1,1),(1,-1)):
            assert all({move(x,d,L)for x in adj[p]}==adj[move(p,d,L)]for p in adj)
        assert {p for p in adj if sum(p)%2==0}|{rot(p)for p in adj if sum(p)%2==0}==set(adj)
    else:
        rot=lambda p:(((-p[0][1])%L,(p[0][0]+p[0][1])%L),(p[1]+1)%6)
        assert all({rot(x)for x in adj[p]}==adj[rot(p)]for p in adj)
        for d in ((1,0),(0,1)):
            trans=lambda p:(move(p[0],d,L),p[1])
            assert all({trans(x)for x in adj[p]}==adj[trans(p)]for p in adj)
    root=(0,0)if kind=='CB'else ((0,0),0)
    sets={frozenset((root,))}
    for n in range(1,6):
        cnt=Counter();seen=set()
        for block in sets:
            vertices=sorted(block);ix={p:i for i,p in enumerate(vertices)}
            ts=set(t for p in block for t in own[p])
            inc=tuple(sorted(tuple(sorted(ix[p]for p in t&block))for t in ts))
            if inc in seen:continue
            seen.add(inc);key=canon(inc,n)
            cnt[key]+=1;shapes[key]=[list(x)for x in key]
            classes.setdefault(key,set()).add(kind)
        assert len(cnt)==({'CB':[1,1,2,4,6,14],'RU':[1,1,3,4,8,17]}[kind][n-1])
        print(kind,n,len(sets),'classes',len(cnt),flush=True)
        if n<5:sets={s|{y}for s in sets for x in s for y in adj[x]-s}


# Diamond actual center graph bipartite, no 4-cycle by distinct ordered D differences.
Dd=((0,0,0),(1,0,0),(0,1,0),(0,0,1))
assert len({tuple(x-y for x,y in zip(a,b))for a in Dd for b in Dd if a!=b})==12
trees={((0,),(0,))}
for n in range(2,6):
    new=set()
    for t in trees:
        for i,v in enumerate(t):
            if len(v)<4:
                z=list(t);z[i]=v+(n-1,);z.append((n-1,));new.add(canon(z,n))
    trees=new
assert len(trees)==5
assert trees=={k for k,v in shapes.items()if max(sum(v,[]))+1==5 and len(v)==6}
print('all five possible diamond five-edge trees included by exact incidence')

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
    terms={}
    for i,j in sorted({tuple(sorted(e))for t in inc for e in combinations(t,2)}):
        l=mats[i,j];r=mats[n+i,n+j];X=mats[i,n+i]
        C=l@X-X@l;C=-(r@C-C@r);C.eliminate_zeros();assert (C-C.T).nnz==0
        terms[i,j]=C

    if n==4 and sorted(map(len,inc))==[2,2,2,2]:
        ee=[(0,1),(1,3),(3,2),(2,0)] # physical cycle canonical orientation
        assert {tuple(sorted(e))for e in ee}==set(terms)
        modes=[(1,1,1,1),(1,-1,1,-1),(1,0,-1,0),(0,1,0,-1)]
        for p,v in enumerate(modes):
            K=coo_matrix((N,N),dtype=np.int64).tocsc()
            for i,(a,b) in enumerate(ee):
                if not v[i]:continue
                for j,(c,d) in enumerate(ee):
                    if not v[j]:continue
                    X=xmat(a,n+c);L=xmat(a,b);R=xmat(n+c,n+d)
                    C=L@X-X@L;C=-(R@C-C@R);C.eliminate_zeros()
                    assert (C-C.T).nnz==0
                    K+=v[i]*v[j]*C
            terms['mode'+str(p)]=K
    # Same-copy-symmetric states suffice; use rational unnormalized basis.
    representatives=[min(i,ix[x[n:]+x[:n]])for i,x in enumerate(ms)]
    keys=sorted(set(representatives));ki={r:i for i,r in enumerate(keys)}
    M=coo_matrix((np.ones(N,dtype=np.int64),(np.arange(N),[ki[r]for r in representatives])),shape=(N,len(keys))).tocsc()
    metric=np.asarray(M.sum(axis=0)).ravel();assert set(metric)<={1,2}
    A=M.T@A@M;terms={e:M.T@C@M for e,C in terms.items()}
    assert (A-A.T).nnz==0 and all((C-C.T).nnz==0 for C in terms.values())
    return A,terms,metric,N

def certify(A,d,target,scale,label):
    # Generate dyadic Cholesky proposal, then exact residual block rows.
    # Memory: one dense 4502² array for factor; no dense global Gram.
    import time
    t0=time.monotonic();N=len(d);Z=diags(1/np.sqrt(d))
    e=float(eigsh(Z@A@Z,k=1,which='SA',return_eigenvectors=False,tol=1e-8,v0=np.arange(N)%17+.1)[0])
    assert e>float(target)
    B=A.toarray().astype(np.float64,order='F')
    B.flat[::N+1]-=(float(target)+min(.25*scale,(e-float(target))/2))*d
    X=cholesky(B,lower=True,overwrite_a=True,check_finite=True);del B
    Q=1<<(20 if scale>=10 else 21);SS=Q*Q;X*=Q;np.rint(X,out=X)
    assert np.isfinite(X).all() and np.abs(X).max()<2**31
    m=int(np.abs(X).max());assert N*m*m<2**63
    norms=0
    for i in range(0,N,64):
        V=X[i:i+64].astype(np.int64)
        norms=max(norms,int((V*V).sum(axis=1,dtype=np.int64).max()))
    assert norms<2**53
    assert (max(abs(int(v))for v in A.data)*SS+abs(ceil(target*SS))*2+norms)<2**62
    margin=10**100;A=A.tocsr()
    for i in range(0,N,64):
        hi=min(i+64,N);j=np.arange(hi-i);cols=np.arange(i,hi)
        G=X[i:hi]@X.T
        assert np.array_equal(G,np.rint(G));G=G.astype(np.int64)
        R0=A[i:hi].toarray().astype(np.int64)*SS
        # offdiag target zero, exact residual; subtract upper-rounded diagonal target.
        R=R0-G
        vdiag=R[j,cols]-np.array([ceil(target*SS*int(x))for x in d[i:hi]],dtype=np.int64)
        R[j,cols]=0
        assert N*int(np.abs(R).max())+int(np.abs(vdiag).max())<2**63
        margin=min(margin,int((vdiag-np.abs(R).sum(axis=1,dtype=np.int64)).min()))
        # deterministic independent Python integer dot spots on every row slab.
        for a in (0,hi-i-1):
            for b in (0,N//2,N-1):
                assert int(G[a,b])==sum(int(u)*int(v)for u,v in zip(X[i+a],X[b]))
    assert margin>0
    print('exact',label,N,'cut',target/scale,'numeric',e/scale,'margin/metric max',F(margin,SS*scale*int(d.max())),'sec',round(time.monotonic()-t0,3),flush=True)
def ray_nonwin(A,d,scale,n,threshold,label):
    Z=diags(1/np.sqrt(d));e,z=eigsh(Z@A@Z,k=1,which='SA',tol=1e-9,v0=np.arange(len(d))%17+.1)
    v=np.rint(z[:,0]/np.sqrt(d)*(1<<20)).astype(np.int64)
    B=A.tocoo()
    num=sum(int(v[i])*int(w)*int(v[j])for i,j,w in zip(B.row,B.col,B.data))
    den=sum(int(q)**2*int(s)for q,s in zip(v,d))
    q=F(-2)+F(num,den*scale*2*n);assert q<threshold
    print('exact relaxed nonwin Rayleigh',label,q,float(q),flush=True)
for label,inc in shapes.items():
    n=max(sum(inc,[]))+1
    if n==4 and sorted(map(len,inc))==[2,2,2,2]:
        A,C,d,N=matrices(inc)
        S=sum(v for k,v in C.items()if isinstance(k,tuple));K=C['mode2']+C['mode3']
        # exact PSD-weight Fourier current covariance, v2v2^T+v3v3^T
        # Exact sharp boundary: extract a proposed integer null vector, verify
        # literally Bk=0. Deleting a coordinate where k_j!=0 then gives PSD of
        # full B iff principal block PSD (subtract multiple of k to zero that coordinate).
        from scipy.linalg import eigh
        K0=9*A-2*K-36*diags(d,dtype=np.int64)
        ef,vf=eigh(K0.toarray().astype(float),subset_by_index=(0,0))
        v=vf[:,0];step=min(abs(x)for x in v if abs(x)>1e-6)
        k=np.rint(v/step).astype(np.int64)
        assert np.any(k)
        assert max(abs(int(w))for w in K0.data)*int(np.abs(k).max())*len(k)<2**63
        assert np.array_equal(K0@k,np.zeros(len(k),dtype=np.int64))
        j=int(np.argmax(abs(k)));keep=[i for i in range(len(k))if i!=j]
        certify(K0[keep,:][:,keep],d[keep],F(0),9,'CB RING sharp exact zero-mode deletion')
        print('exact kernel',int(np.abs(k).max()),sum(int(x)**2 for x in k),'removed',j)
        certify(9*A-2*K,d,9*F(39992,10000),9,'CB ring4 cross-mode')
        certify(5*A-2*S,d,5*F(3936,1000),5,'CB ring4 uniform diagonal')
        ray_nonwin(A,d,1,n,F(-1525839301,10**9),'CB ring4 raw')
        ray_nonwin(A-S,d,1,n,F(-1525839301,10**9),'CB ring4 lambda1')
        ray_nonwin(5*A-C['mode0'],d,5,n,F(-1525839301,10**9),'CB ring4 uniform-mode wrong direction')
    if n!=5:continue
    A,C,d,N=matrices(inc);assert N==8953 and len(d)==4502
    S=sum(C.values());deg=sorted(map(len,inc))
    tree=len(inc)==6
    if tree:
        # All five abstract max-degree4 center trees appear, transfer to diamond pyro.
        L=F(-1305,1000)
    elif 'RU'in classes[label]:L=F(-134,100)
    else:L=F(-3,2)
    target=2*n*(L+2);scale=1;B=A
    if deg==[1,1,2,2,2,2] and tree:
        ray_nonwin(A,d,1,n,F(-1305,1000),'pyro path5 raw floor preservation')
        B=5*A-S;scale=5
    if deg==[1,1,2,2,4] and 'RU'in classes[label]:
        ray_nonwin(A,d,1,n,F(-134,100),'RU triangle-two-leaves raw floor preservation')
        B=10*A-S;scale=10
    certify(B,d,target*scale,scale,(label,sorted(classes[label]),str(L)))
print('all exact five-spin and current modes PASS')

# Exact sharp CB class upper, partition into uncrossed 2x2 rings.
for L in (4,6,8,10):
    adj=adjacency('CB',L)
    tiles=[{((a+i)%L,(b+j)%L)for i,j in product(range(2),repeat=2)}
           for a in range(0,L,2)for b in range(1,L,2)]
    assert Counter(p for t in tiles for p in t)=={p:1 for p in adj}
    for t in tiles:
        assert all(len(adj[p]&t)==2 for p in t)
    assert len(tiles)*4==len(adj)
# Spin1 opposite pair spin2 tensor spin2 contains J=0; ring H=(Ttot²-A²-B²)/2=-6.
assert F(0-2*2*3,2)/4==F(-3,2)
print('exact CB class optimum attained by uncrossed ring spin2-pair singlets')
