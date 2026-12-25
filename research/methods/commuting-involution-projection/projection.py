"""Exact real-rational commuting involution projectors and screening safeguards.

For external overlap tables, summary verifies arithmetic only; actual symmetry,
sector and contraction qualification remain caller evidence. No floats accepted.
"""
from fractions import Fraction as Q
from collections import Counter
from itertools import combinations
def need(ok,msg):
    if not ok:raise ValueError(msg)
def q(x):
    need(type(x) in (int,str,Q),"non-exact scalar")
    try:return Q(x)
    except (ValueError,ZeroDivisionError) as err:raise ValueError("invalid rational") from err
def dot(a,b):
    need(len(a)==len(b),"vector shape")
    return sum((x*y for x,y in zip(a,b)),Q(0))
def transpose(A):return tuple(zip(*A))
def matrix(A,n=None):
    A=tuple(tuple(q(x)for x in row)for row in A)
    n=len(A) if n is None else n
    need(n>0 and len(A)==n and all(len(row)==n for row in A),"matrix shape")
    return A
def mm(A,B):return tuple(tuple(dot(a,b)for b in transpose(B))for a in A)
def mv(A,v):return tuple(dot(a,v)for a in A)
def identity(n):return tuple(tuple(Q(i==j)for j in range(n))for i in range(n))
def checked_operators(H,Rs,sector=None):
    H=matrix(H);n=len(H);I=identity(n)
    need(H==transpose(H),"H not symmetric")
    Rs=tuple(matrix(R,n)for R in Rs)
    for i,R in enumerate(Rs):
        need(R==transpose(R),"involution not Hermitian(real symmetric)")
        need(mm(R,R)==I,"not involution")
        need(mm(R,H)==mm(H,R),"generator does not commute with H")
        for S in Rs[:i]:need(mm(R,S)==mm(S,R),"generators do not commute")
    if sector is not None:
        P=matrix(sector,n);need(P==transpose(P) and mm(P,P)==P,"invalid sector projector")
        need(mm(P,H)==mm(H,P),"sector not H invariant")
        for R in Rs:need(mm(P,R)==mm(R,P),"generator not sector preserving")
    else:P=None
    return H,Rs,P
def walsh(x):
    a=[q(v)for v in x];n=len(a)
    need(n>0 and n&(n-1)==0,"overlap count not a power of two")
    s=1
    while s<n:
        for i in range(0,n,2*s):
            for j in range(i,i+s):
                x,y=a[j],a[j+s];a[j],a[j+s]=x+y,x-y
        s*=2
    return tuple(a)
def summarize_overlaps(ns,hs,scale=1):
    """Arithmetic-only transform of separately certified orbit overlaps.
    scale converts raw H expectation to desired energy (positive).
    Mask i indexes generator subset. Character c uses (-1)^popcount(c&i).
    """
    ns=tuple(q(x)for x in ns);hs=tuple(q(x)for x in hs)
    need(len(ns)==len(hs) and len(ns)>0 and ns[0]>0,"overlap/norm")
    scale=q(scale);need(scale>0,"positive scale")
    u,v=walsh(ns),walsh(hs);n=len(u);r=[]
    for c,(a,b)in enumerate(zip(u,v)):
        need(a>=0,"negative character norm")
        need(a or b==0,"zero norm with nonzero H")
        r.append(dict(character=c,norm=a/n,numerator=b/n,probability=a/(n*ns[0]),
                      energy=(b/(a*scale)if a else None)))
    need(sum(x["norm"]for x in r)==ns[0] and sum(x["numerator"]for x in r)==hs[0],
         "projector completeness")
    e0=hs[0]/(ns[0]*scale)
    need(sum(x["probability"]for x in r)==1 and
         sum(x["probability"]*x["energy"]for x in r if x["energy"]is not None)==e0,"energy mixture")
    return dict(baseline=e0,branches=r,best=min((x for x in r if x["energy"]is not None),
         key=lambda x:x["energy"])["character"])
def certify_dense(H,Rs,psi,sector=None,scale=1):
    H,Rs,P=checked_operators(H,Rs,sector);v=tuple(q(x)for x in psi)
    need(len(v)==len(H) and dot(v,v)>0,"bad input norm/shape")
    if P is not None:need(mv(P,v)==v,"input outside sector")
    orbit=[v]
    for R in Rs:orbit += [mv(R,x)for x in orbit]
    hv=mv(H,v)
    ns,hs=tuple(dot(v,x)for x in orbit),tuple(dot(hv,x)for x in orbit)
    ans=summarize_overlaps(ns,hs,scale)
    # direct projectors: independent full action (normalization included), detects convention mistakes.
    for b in ans["branches"]:
        c=b["character"];u=v
        for i,R in enumerate(Rs):
            z=mv(R,u);sg=-1 if c&(1<<i) else 1
            u=tuple((x+sg*y)/2 for x,y in zip(u,z))
        need(dot(u,u)==b["norm"] and dot(u,mv(H,u))==b["numerator"],"direct projector mismatch")
        for i,R in enumerate(Rs):
            sg=-1 if c&(1<<i) else 1;need(mv(R,u)==tuple(sg*x for x in u),"projected eigencharacter")
        if P is not None:need(mv(P,u)==u,"projected sector leak")
    return ns,hs,ans
def extend_one(n,h,r,s,scale=1):
    """Existing projected state overlap n,h, and new commuting R overlap r,s.
    D=n*s-h*r is exact covariance numerator. No norm renormalization needed.
    """
    n,h,r,s=(q(x)for x in (n,h,r,s))
    a=summarize_overlaps([n,r],[h,s],scale)
    d=n*s-h*r
    for z in a["branches"]:
        if z["energy"]is None:continue
        sg=(-1)**z["character"]
        need(z["energy"]-a["baseline"]==sg*d/(n*(n+sg*r)*q(scale)),"ratio identity")
    a.update(covariance_num=d,overlap=r/n,covariance=d/(n*n*q(scale)),
             plus_norm_ratio=(n+r)/(2*n),minus_norm_ratio=(n-r)/(2*n))
    return a
def extend_character(ns,hs,character,scale=1):
    """Existing lower-bit character, append new highest-bit generator.
    Inputs overlap arrays include both halves in mask order. Common factors cancel.
    """
    n=len(ns);need(n==len(hs) and n>=2 and n&(n-1)==0,"shape")
    m=n//2;need(type(character)is int and 0<=character<m,"invalid character")
    a,b=walsh(ns[:m]),walsh(hs[:m]);r,s=walsh(ns[m:]),walsh(hs[m:])
    return extend_one(a[character],b[character],r[character],s[character],scale)
def interval(x):
    need(len(x)==2,"interval shape");a,b=map(q,x);need(a<=b,"inverted interval");return a,b
def iadd(a,b):return a[0]+b[0],a[1]+b[1]
def ineg(a):return -a[1],-a[0]
def imul(a,b):
    v=[x*y for x in a for y in b];return min(v),max(v)
def interval_screen(n,h,r,s):
    """Given independently outward intervals, sufficient sign test; NOT a
    certificate when intervals are guessed or symmetry assumptions unverified."""
    n,h,r,s=map(interval,(n,h,r,s));need(n[0]>0,"baseline norm uncertain")
    D=iadd(imul(n,s),ineg(imul(h,r)));plus=iadd(n,r);minus=iadd(n,ineg(r))
    pv="improves" if plus[0]>0 and D[1]<0 else "no_improvement" if plus[0]>0 and D[0]>=0 else "inconclusive"
    mv="improves" if minus[0]>0 and D[0]>0 else "no_improvement" if minus[0]>0 and D[1]<=0 else "inconclusive"
    return dict(covariance_num=D,plus_norm=plus,minus_norm=minus,
        plus_verdict=pv,minus_verdict=mv,plus_improves=pv=="improves",minus_improves=mv=="improves")
def edge_multiset(vertices,edges):
    V=set(vertices);out=Counter()
    for a,b,w in edges:
        need(a in V and b in V and a!=b,"bad edge")
        w=q(w);out[frozenset((a,b)),w]+=1
    return out
def geometry_involutions(vertices,edges,ps,onsite=None):
    """Exact weighted undirected graph check. Edge labels are rational weights.
    Supply actual periodic edges (including wraps); never silently omit them.
    General anisotropic tensors/directed/oriented/fermionic terms need extra operator checks.
    """
    vertices=tuple(vertices);V=set(vertices);need(V and len(V)==len(vertices),"empty/duplicate vertices");C=edge_multiset(V,edges)
    if onsite is not None:need(set(onsite)==V,"onsite labels incomplete")
    ps=tuple(ps)
    for j,p in enumerate(ps):
        need(set(p)==V and set(p.values())==V,"not vertex bijection")
        need(all(p[p[a]]==a for a in V),"not site involution")
        R=Counter({(frozenset(p[a]for a in e),w):c for (e,w),c in C.items()})
        need(R==C,"not weighted graph automorphism")
        if onsite is not None:need(all(onsite[a]==onsite[p[a]]for a in V),"onsite not invariant")
        for f in ps[:j]:need(all(p[f[a]]==f[p[a]]for a in V),"site maps do not commute")
    return True
def dense_overlap_peak(dims,permutation):
    """Dense overlap-network binary subset planner (no energy MPO, sparsity,
    recomputation or arithmetic costs model). Order reversal or symmetry is NOT
    asserted merely by this resource calculation."""
    n=len(permutation);need(1<=n<=16,"dense subset planner limited to 1..16 tensors")
    need(len(dims)==n-1 and all(type(d)is int and d>0 for d in dims),"bond dims")
    need(set(permutation)==set(range(n)),"invalid tensor permutation")
    from math import prod
    E=[(i,i+1,dims[i])for i in range(n-1)]+[(permutation[i],permutation[i+1],dims[i])for i in range(n-1)]
    B=[prod(d for a,b,d in E if ((s>>a)^(s>>b))&1)for s in range(1<<n)]
    peak={s:B[s]for s in range(1<<n)if s.bit_count()==1};cost={s:0 for s in peak}
    for k in range(2,n+1):
        for s in range(1<<n):
            if s.bit_count()!=k:continue
            a=(s-1)&s;rows=[]
            while a:
                b=s^a
                if b and a<b:
                    shared=prod(d for i,j,d in E if (((a>>i)&1 and (b>>j)&1)or ((b>>i)&1 and (a>>j)&1)))
                    need(B[a]*B[b]==B[s]*shared*shared,"network edge account")
                    rows.append((max(peak[a],peak[b],B[s]),cost[a]+cost[b]+B[s]*shared))
                a=(a-1)&s
            peak[s]=min(x[0]for x in rows);cost[s]=min(x[1]for x in rows)
    return dict(peak_entries=peak[(1<<n)-1],min_scalar_products=cost[(1<<n)-1])
