# Independent weighted spin1 pyrochlore cactus verification: actual coordinates, all sectors,
# independent ordering/scale/signed-limb row Gram. Fixed certified lower cuts, not optimizer truth.
from itertools import product,combinations,combinations_with_replacement
from collections import Counter
from fractions import Fraction as F
from math import isqrt,prod
import numpy as np
from scipy.linalg import cholesky
from scipy.sparse.linalg import eigsh
from scipy.sparse import coo_matrix
W,U,V=1364,438,200;NORM=5280;TARGET=F(-3293,2000)
assert W+2*U+2*V==2640 and NORM==2*(W+2*U+2*V) and 3*W//4==1023 and 4*1023==3*W
assert TARGET>F(-413,250)
offsets=((0,0,0),(0,1,1),(1,0,1),(1,1,0))
for L in (2,3,4):
    M=4*L
    pts={tuple((2*x+j)%M for x,j in zip(v,b))for v in product(range(2*L),repeat=3)if sum(v)%2==0 for b in offsets}
    assert len(pts)==16*L**3
    shifts=[d for d in product((-1,0,1),repeat=3)if sum(x*x for x in d)==2]
    adj={p:{tuple((x+y)%M for x,y in zip(p,d))for d in shifts}&pts for p in pts}
    assert all(len(x)==6 for x in adj.values())
    E={frozenset((p,q))for p in pts for q in adj[p]};assert len(E)==3*len(pts)
    tets={frozenset((p,)+t)for p in pts for t in combinations(adj[p],3)if all(y in adj[x]for x,y in combinations(t,2))}
    assert len(tets)*2==len(pts)
    own={p:[t for t in tets if p in t]for p in pts};assert all(len(t)==2 for t in own.values())
    assert Counter(frozenset(e)for t in tets for e in combinations(t,2))==Counter({e:1 for e in E})
    total=Counter()
    for t in tets:
        arms=[];outer=[]
        central=Counter({frozenset(e):W for e in combinations(t,2)})
        for p in t:
            o=next(z for z in own[p]if z!=t)-{p}
            assert len(o)==3 and not(o&t)
            assert all(not(o&z)for z in outer);outer.append(o)
            arm=Counter({frozenset((p,z)):U for z in o})
            arm.update({frozenset(e):V for e in combinations(o,2)})
            arms.append(arm)
        full=central+sum(arms,Counter());assert len(set().union(t,*outer))==16 and len(full)==30
        total.update(full)
        three=Counter()
        for k in range(4):
            piece=Counter({e:1023 for e in central})+sum((z for j,z in enumerate(arms)if j!=k),Counter())
            assert len(piece)==24
            three.update(piece)
        assert three==Counter({e:3*w for e,w in full.items()})
    assert total==Counter({e:2640 for e in E})
    print('literal FCC pyrochlore',L,len(pts),len(tets),'2640H and arm identity PASS')
# All ordered and irreducible spin count, independent generating function.
hist=Counter(sum(x)for x in product((-1,0,1),repeat=3));mult={a:hist[a]-hist[a+1]for a in range(4)};assert mult=={0:1,1:3,2:2,3:1}
def basis(sp):return list(reversed([x for x in product(*(range(-a,a+1)for a in sp))if sum(x)==0]))
def m0count(n):
    D={0:1}
    for _ in range(n):
        new=Counter()
        for k,v in D.items():
            for j in (-1,0,1):new[k+j]+=v
        D=new
    return D[0]
for k in (3,4):
    orb=Counter(tuple(sorted(x))for x in product(range(4),repeat=k))
    assert len(orb)=={3:20,4:35}[k] and sum(orb.values())==4**k
    assert sum(orb[a]*prod(mult[x]*(2*x+1)for x in a)*3**4 for a in orb)==3**(4+3*k)
    assert sum(orb[a]*prod(mult[x]for x in a)*len(basis([1]*4+list(a)))for a in orb)==m0count(4+3*k)
    print('full physical and Mz0 dimensions PASS',k,3**(4+3*k),m0count(4+3*k))
# Exact fixed weighted three-arm cuts from author; deliberately NOT old unweighted floors.
cuts=dict(zip(combinations_with_replacement(range(4),3),[-5894,-5943,-5889,-5671,-6301,-6266,-6054,-6352,-6151,-6016,-6545,-6533,-6332,-6548,-6359,-6186,-6556,-6362,-6188,-6003]))
assert len(cuts)==20
target=NORM*TARGET;assert target==F(-217338,25)
Q=1<<18;S=Q*Q # independent exact shift/proposal, limb decomposition
R=1<<14
def ceilF(x):return -((-x.numerator)//x.denominator)
def floorF(x):return x.numerator//x.denominator
def build(abc,cut):
    k=len(abc);sp=[1]*4+list(abc);ms=basis(sp);idx={m:i for i,m in enumerate(ms)}
    links=[(i,j,1023 if k==3 else 1364)for i,j in combinations(range(4),2)]+[(i,4+i,438)for i in range(k)]
    const=sum(100*a*(a+1)-600 for a in abc)-F(cut)
    data={}
    for i,x in enumerate(ms):
        d=S*(const+sum(w*x[p]*x[q]for p,q,w in links))
        data[i,i]=(floorF(d),ceilF(d))
        for p,q,w in links:
            # Only generate S_p+ S_q-; Hermitian reverse independently included.
            if x[p]==sp[p] or x[q]==-sp[q]:continue
            y=list(x);y[p]+=1;y[q]-=1;j=idx[tuple(y)]
            a=(sp[p]-x[p])*(sp[p]+x[p]+1)
            b=(sp[q]+x[q])*(sp[q]-x[q]+1)
            assert S*w%2==0
            rad=(S*w//2)**2*a*b;l=isqrt(rad);h=l+(l*l!=rad)
            assert (i,j)not in data and (j,i)not in data
            data[i,j]=data[j,i]=(l,h)
    assert all(data[j,i]==v for (i,j),v in data.items())
    r,c,lo,hi=map(np.asarray,zip(*[(i,j,l,h)for (i,j),(l,h)in data.items()]))
    return len(ms),r,c,lo,hi
def exactdot(A,B):
    C=A@B.T
    assert np.isfinite(C).all()and np.array_equal(C,np.rint(C))
    return C.astype(np.int64)
def certify(abc,cut):
    n,r,c,lo,hi=build(abc,cut)
    H=coo_matrix(((lo.astype(float)+hi.astype(float))/(2*S),(r,c)),shape=(n,n)).tocsc()
    e=float(eigsh(H,k=1,which='SA',return_eigenvectors=False,tol=1e-8,v0=np.ones(n))[0]);assert e>0
    A=H.toarray(order='F');del H
    A.flat[::n+1]-=min(40.,e*.4)
    X=cholesky(A,lower=True,overwrite_a=True,check_finite=True);del A
    np.multiply(X,Q,out=X);np.rint(X,out=X);assert np.isfinite(X).all()and np.abs(X).max()<2**31
    maxabs=int(np.abs(X).max());assert n*maxabs*maxabs<2**63
    maxnorm=0
    for st0 in range(0,n,96):
        vi=X[st0:st0+96].astype(np.int64);maxnorm=max(maxnorm,int((vi*vi).sum(axis=1,dtype=np.int64).max()))
    assert maxnorm<2**53
    B=np.floor(X/R);X-=R*B;A=X
    assert A.min(initial=0)>=0 and A.max(initial=0)<R and np.array_equal(A,np.rint(A))
    l=int(np.abs(A).max());h=int(np.abs(B).max())
    assert n*max(l,h)**2<2**53
    bound=n*(l+R*h)**2
    assert bound<2**63
    maxentry=max(int(np.abs(lo).max()),int(np.abs(hi).max()))
    assert maxnorm+maxentry<2**62
    minmargin=2**63-1;spots=0
    for st in range(0,n,96):
        en=min(st+96,n)
        aa=exactdot(A[st:en],A)
        bb=exactdot(B[st:en],A)+exactdot(A[st:en],B)
        cc=exactdot(B[st:en],B)
        G=aa+R*bb+R*R*cc
        # Alternate pure Python arbitrary-precision exact dot chosen rows/cols.
        for i in sorted({0,n//3,n//2,n-1}&set(range(st,en))):
            a=[int(x)+R*int(y)for x,y in zip(A[i],B[i])]
            for j in sorted({0,i,n//5,n//2,n-1}):
                b=[int(x)+R*int(y)for x,y in zip(A[j],B[j])]
                assert int(G[i-st,j])==sum(x*y for x,y in zip(a,b));spots+=1
        sel=(r>=st)&(r<en);rr=r[sel]-st;cc=c[sel];d=r[sel]==c[sel]
        p=G[rr,cc].copy();ld=np.empty(en-st,dtype=np.int64);ld[rr[d]]=lo[sel][d]-p[d]
        assert d.sum()==en-st and set(rr[d])==set(range(en-st))
        np.abs(G,out=G)
        G[rr[~d],cc[~d]]=np.maximum(np.abs(lo[sel][~d]-p[~d]),np.abs(hi[sel][~d]-p[~d]))
        G[np.arange(en-st),np.arange(st,en)]=0
        assert n*int(G.max(initial=0))+int(np.abs(ld).max())<2**63
        margin=int((ld-G.sum(axis=1,dtype=np.int64)).min());minmargin=min(minmargin,margin)
    assert minmargin>0,(abc,minmargin)
    print('independent exact weighted sector',abc,n,'cut',cut,'margin',F(minmargin,S),'direct bigint spots',spots,flush=True)
    return F(cut)
for a,c in cuts.items():assert certify(a,c)==c
direct=[];transfer=[]
for a in combinations_with_replacement(range(4),4):
    p=F(sum(cuts[a[:i]+a[i+1:]]for i in range(4)),3)
    if p>=target:transfer.append(a);print('independent omitted-arm transfer',a,p/NORM)
    else:direct.append(a);assert certify(a,target)==target
assert len(transfer)==30 and direct==[(1,1,1,1),(1,1,1,2),(1,1,2,2),(1,2,2,2),(2,2,2,2)]
print('ALL35 weighted cactus exact PASS',TARGET,4*TARGET,'transfer30 direct5')
