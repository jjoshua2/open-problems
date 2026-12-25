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
    for n in range(1,7):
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
        if n<6:sets={s|{y}for s in sets for x in s for y in adj[x]-s}
for label,inc in shapes.items():
    n=max(sum(inc,[]))+1;links=Counter()
    for t in inc:
        for i,j in combinations(t+[n+i for i in t],2):links[tuple(sorted((i,j)))]+= -1 if (i<n)!=(j<n)else 1
    ms=[x for x in product((-1,1),repeat=2*n)if sum(x)==0];ix={x:i for i,x in enumerate(ms)};N=len(ms)
    r=[];c=[];v=[]
    for i,x in enumerate(ms):
        r.append(i);c.append(i);v.append(6*n+sum(w*x[a]*x[b]for(a,b),w in links.items()))
        for(a,b),w in links.items():
            if w and x[a]<1 and x[b]>-1:
                y=list(x);y[a]+=2;y[b]-=2;j=ix[tuple(y)]
                r.extend((i,j));c.extend((j,i));v.extend((2*w,2*w))
    H=coo_matrix((v,(r,c)),shape=(N,N)).tocsc();assert (H-H.T).nnz==0


    a=H.toarray()
    def swap(i,j):
        assert i<j
        return np.array([ix[x[:i]+(x[j],)+x[i+1:j]+(x[i],)+x[j+1:]]for x in ms])
    def Heis4(i,j):
        p=swap(i,j);X=2*np.eye(N,dtype=int)[p]-np.eye(N,dtype=int);return X
    C=np.zeros((N,N),dtype=int);terms={}
    for i,j in sorted({tuple(sorted(x))for t in inc for x in combinations(t,2)}):
        s=swap(i,j);t=swap(n+i,n+j);X=Heis4(i,n+i)
        comm=X[s,:]-X[:,s]
        V=-(comm[t,:]-comm[:,t]);assert np.array_equal(V,V.T)
        C+=V;terms[i,j]=V



    assert Counter(i for t in inc for i in t)=={i:2 for i in range(n)}
    if n==1:
        assert np.array_equal((a-4*np.eye(N,dtype=int))@(a-12*np.eye(N,dtype=int)),np.zeros((N,N),dtype=int));continue
    # One fixed rational choice per problem motif, no floating optimizer in proof.
    deg=sorted(map(len,inc))
    pair=n==2
    p3=n==3 and deg==[1,1,2,2]
    square=n==4 and deg==[2,2,2,2]
    tritail=n==4 and deg==[1,2,2,3] # triangle plus leaf
    hex6=n==6 and deg==[2]*6
    bow=n==6 and deg==[2,2,2,2,4] # two triangles meet at shared center
    scale=4;B=a
    if pair:B=2*a-C;scale=8
    if p3 or square:B=4*a-C;scale=16
    if tritail:B=20*a-3*C;scale=80
    if hex6:B=5*a-C;scale=20
    if bow:
        assert set(terms)=={(0,2),(0,3),(1,4),(1,5),(2,3),(2,4),(2,5),(3,4),(3,5),(4,5)}
        P=sum(terms[e]for e in terms if e[0]<2)
        S=sum(terms[e]for e in ((2,3),(4,5)))
        X=C-P-S
        # q_side .272, q_within-central triangle 0, q_cross-central .098
        B=500*a-136*P-49*X;scale=2000
    cuts=[]
    if 'CB'in classes[label]:cuts.append(F(-384,1000) if n<=3 else F(-504,1000))
    if 'RU'in classes[label]:cuts.append(F(-384,1000) if n<=3 else F(-446,1000)if n<=5 else F(-4905,10000))
    Lclass=max(cuts);cut=2*n*(Lclass+F(3,4));target=scale*cut
    e=float(np.linalg.eigvalsh(B)[0]);assert e>float(target)
    Q=1<<(18 if bow else 20 if tritail else 22);SS=Q*Q
    a0=B.astype(float);a0.flat[::N+1]-=float(target)+min(.125*scale,(e-float(target))/2)
    V0=np.rint(cholesky(a0,lower=True)*Q);assert np.isfinite(V0).all()and np.abs(V0).max()<2**31
    V=V0.astype(np.int64);m=int(np.abs(V).max());assert N*m*m<2**63
    norms=int((V*V).sum(axis=1,dtype=np.int64).max());assert norms<2**53
    G=V0@V0.T;assert np.array_equal(G,np.rint(G))and np.array_equal(G,G.T);G=G.astype(np.int64)
    assert int(np.abs(B).max())*SS+abs(ceil(target*SS))<2**62
    lo=B.astype(np.int64)*SS;hi=lo.copy();sc=target*SS
    lo.flat[::N+1]-=ceil(sc);hi.flat[::N+1]-=floor(sc)
    assert norms+max(int(np.abs(lo).max()),int(np.abs(hi).max()))<2**62
    if N<=70:assert np.array_equal(G,V.astype(object)@V.T.astype(object))
    else:
        for i,j in product((0,N//3,N//2,N-1),repeat=2):assert int(G[i,j])==sum(int(a)*int(b)for a,b in zip(V[i],V[j]))
    d=np.diag(lo-G).copy();R=np.maximum(np.abs(lo-G),np.abs(hi-G));R.flat[::N+1]=0
    assert N*int(R.max())+int(np.abs(d).max())<2**63
    margin=int((d-R.sum(axis=1,dtype=np.int64)).min());assert margin>0
    print('exact',label,sorted(classes[label]),N,Lclass,'proposal',e/scale,'margin',F(margin,SS*scale),flush=True)

    if bow:
        B=20*a-3*C;scale=80;Lclass=F(-985,2000)
        cut=2*n*(Lclass+F(3,4));target=scale*cut
        e=float(np.linalg.eigvalsh(B)[0]);assert e>float(target)
        Q=1<<(18 if bow else 20 if tritail else 22);SS=Q*Q
        a0=B.astype(float);a0.flat[::N+1]-=float(target)+min(.125*scale,(e-float(target))/2)
        V0=np.rint(cholesky(a0,lower=True)*Q);assert np.isfinite(V0).all()and np.abs(V0).max()<2**31
        V=V0.astype(np.int64);m=int(np.abs(V).max());assert N*m*m<2**63
        norms=int((V*V).sum(axis=1,dtype=np.int64).max());assert norms<2**53
        G=V0@V0.T;assert np.array_equal(G,np.rint(G))and np.array_equal(G,G.T);G=G.astype(np.int64)
        assert int(np.abs(B).max())*SS+abs(ceil(target*SS))<2**62
        lo=B.astype(np.int64)*SS;hi=lo.copy();sc=target*SS
        lo.flat[::N+1]-=ceil(sc);hi.flat[::N+1]-=floor(sc)
        assert norms+max(int(np.abs(lo).max()),int(np.abs(hi).max()))<2**62
        if N<=70:assert np.array_equal(G,V.astype(object)@V.T.astype(object))
        else:
            for i,j in product((0,N//3,N//2,N-1),repeat=2):assert int(G[i,j])==sum(int(a)*int(b)for a,b in zip(V[i],V[j]))
        d=np.diag(lo-G).copy();R=np.maximum(np.abs(lo-G),np.abs(hi-G));R.flat[::N+1]=0
        assert N*int(R.max())+int(np.abs(d).max())<2**63
        margin=int((d-R.sum(axis=1,dtype=np.int64)).min());assert margin>0
        print('exact',label,sorted(classes[label]),N,Lclass,'proposal',e/scale,'margin',F(margin,SS*scale),flush=True)
    
    # Exact nonwin Rayleigh witness: raw square and bowtie class floor cannot
    # beat unrestricted U by this relaxation; overly large multiplier also loses.
    for case,M,den,UC in ([('raw',a,4,F(-510783873,10**9)),('lambda1',a-C,4,F(-510783873,10**9))] if square else
                          [('raw',a,4,F(-493540241,10**9)),('lambda1',a-C,4,F(-493540241,10**9))] if bow else []):
        zz=np.linalg.eigh(M.astype(float))[1][:,0]
        v=np.rint(zz*(1<<18)).astype(np.int64)
        # exact direct Python integers, no dependence on floating eigenestimate
        norm=sum(int(x)**2 for x in v)
        energy=sum(int(v[i])*int(M[i,j])*int(v[j])for i,j in zip(*np.nonzero(M)))
        q=F(-3,4)+F(energy,den*norm*2*n)
        assert q<UC
        print('exact relaxation nonwin Rayleigh',case,label,q,float(q))
print('all current-covariance motif certificates PASS')
# Exact checkerboard conditional reference: select maximal top-right root of each
# nonwrap crossed square. Average translated+90 degree rotations about crossed-square center.
for L in (6,8,10):
    adj=adjacency('CB',L);tets,own,E=tetra(adj);N=len(adj)
    good=[]
    for a,b in product(range(L-1),repeat=2):
        if (a+b)%2:continue
        q=(a+1,b+1);B={(a,b),(a+1,b),(a,b+1)}
        assert frozenset(B|{q})in tets and all((x[1],x[0])<(q[1],q[0])for x in B)
        good.append((q,B))
    assert len({q for q,B in good})==len(good)==((L-1)**2+1)//2
    translations=[p for p in adj if sum(p)%2==0]
    def rot(p,r):
        x,y=p
        for _ in range(r):x,y=1-y,x
        return x%L,y%L
    C=Counter();P=Counter();G=Counter();orders=4*len(translations)
    for r in range(4):
        for d in translations:
            def T(x):return move(rot(x,r),d,L)
            assert {frozenset(T(x)for x in e)for e in E}==E
            for q,B in good:
                q=T(q);B={T(x)for x in B}
                G[q]+=1
                for x in B:C[frozenset((q,x))]+=1
                for x,y in combinations(B,2):P[frozenset((x,y))]+=1
    # Uniform edge statistics despite side/diagonal distinction.
    assert set(C)==set(P)==E
    fL=F(2*len(good),N)
    assert set(C.values())==set(P.values())=={orders*fL/2}
    assert set(G.values())=={orders*fL/2}
    print('checkerboard exact translated/rotated conditional root/leaf weights',L,len(good),fL)
S=10**30
def root(x):
    x=F(x); l=isqrt(x.numerator*S*S//x.denominator)
    return F(l,S), F(l+1,S)
def exp_point(x):
    x=F(x); assert x>=0
    k=0
    while x>F(1,2):x/=2;k+=1
    a=term=F(1)
    for j in range(1,48):term*=x/j;a+=term
    tail=term*x/48/(1-x/49)
    l=floor(a*S);u=ceil((a+tail)*S)
    for _ in range(k):l=l*l//S;u=ceil(F(u*u,S))
    return F(l,S),F(u,S)
def cosh_point(x):
    l,u=exp_point(x);return (l+1/u)/2,(u+1/l)/2
def cosh_root(b,s):
    a,c=root(s)
    return cosh_point(b*a)[0], cosh_point(b*c)[1]
def log_unit(x):
    assert 1<=x<=2
    z=(x-1)/(x+1);m=48
    a=2*sum(z**(2*j+1)/(2*j+1) for j in range(m))
    return a,a+2*z**(2*m+1)/((2*m+1)*(1-z*z))
def log_point(x):
    k=0
    while x>2:x/=2;k+=1
    while x<1:x*=2;k-=1
    a,b=log_unit(x);c,d=log_unit(F(2))
    return (a+k*c,b+k*d) if k>=0 else (a+k*d,b+k*c)
def logs(x,y):
    return log_point(x)[0],log_point(y)[1]



ln2l,ln2u=log_point(F(2))
UC=F(-510783873,10**9);UR=F(-493540241,10**9)
for n,L,b,k,T in [(3,F(-384,1000),F(875,1000),F(108196,10**6),F(209,1000)),(6,F(-504,1000),F(1317,1000),F(255147,10**6),F(13,1000))]:
    for j in (F(1,2),F(3,2)):
        p=exp_point(b*(j+1)/2);q=exp_point(b*j/2)
        z=(2*j*p[1]+(2*j+2)/q[0])/(2*j+1)
        assert log_point(z)[1]-ln2l<k*j*(j+1)
    A=ln2u+F(9,8)*k;c=b/2+k
    assert T*c<1 and A+c*L>0
    margin=L-UC-T*(A+c*L);assert margin>0
    print('CB conditional exact',n,T,'margin',F(floor(margin*10**12),10**12))
count=Counter(sum(x)for x in product((-1,1),repeat=4));mult={j:count[2*j]-count[2*j+2]for j in range(3)}
assert mult=={0:2,1:3,2:1}
def tetra_A(x):
    lo=hi=F(0)
    for j,m in mult.items():
        h=-x*F(j*(j+1)-3,2)
        u=exp_point(h)[1]if h>=0 else 1/exp_point(-h)[0]
        l=exp_point(h)[0]if h>=0 else 1/exp_point(-h)[1]
        lo+=(2*j+1)*m*l;hi+=(2*j+1)*m*u
    a,b=logs(lo,hi);return a/4,b/4
for n,L,b,T in [(3,F(-384,1000),F(995,1000),F(179,1000)),(5,F(-446,1000),F(1293,1000),F(824,10000)),(6,F(-4905,10000),F(155,100),F(55,10000))]:
    A=tetra_A(b)[1];c=b/2
    margin=L-UR-T*(A+c*L);assert T*c<1 and A+c*L>0 and margin>0
    print('RU tetra exact',n,T,'margin',F(floor(margin*10**12),10**12))
print('all finite entropy constraints PASS')
