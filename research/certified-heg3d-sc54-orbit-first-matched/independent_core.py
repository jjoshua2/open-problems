
from collections import deque
from bisect import bisect_left
from itertools import product,combinations
# n,D,K,C given independently in runner
points=sorted([v for v in product(range(-isqrt(C),isqrt(C)+1),repeat=D)if sum(x*x for x in v)<=C],key=lambda v:(sum(x*x for x in v),v))
assert len(points)==K
orb=[(s,p)for s in (0,1)for p in points];idx={q:i for i,q in enumerate(orb)}
ref=tuple(list(range(N//2))+list(range(K,K+N//2)));assert old[0]==ref
def permute(s,p,g):
 if g==0:return (s,(-p[0],)+p[1:])
 if g==D:return (1-s,p)
 t=list(p);t[g-1],t[g]=t[g],t[g-1];return s,tuple(t)
gens=[tuple(idx[permute(s,p,g)]for s,p in orb)for g in range(D+1)]
assert all(len(set(g))==2*K for g in gens)
# Enumerate the group by BFS generators, no direct signed-permutation enumeration.
idmap=tuple(range(2*K));group={idmap};queue=deque([idmap])
while queue:
 p=queue.popleft()
 for g in gens:
  q=tuple(g[i]for i in p)
  if q not in group:group.add(q);queue.append(q)
assert len(group)==(96 if D==3 else 16)
def wedge(S,g):
    dest=[];sign=1
    for i in S:
        x=g[i];loc=bisect_left(dest,x);assert loc==len(dest)or dest[loc]!=x
        if (len(dest)-loc)%2:sign=-sign
        dest.insert(loc,x)
    return tuple(dest),sign
chars=[]
for g in gens:
    q,s=wedge(ref,g);assert q==ref;chars.append(s)
# independently verify group character on all generator transitions via ref wedge.
char={g:wedge(ref,g)[1]for g in group}
assert all(wedge(ref,g)[0]==ref for g in group)
for p in group:
    for g,ch in zip(gens,chars):assert char[tuple(g[i]for i in p)]==char[p]*ch
oldmap=dict(zip(old,c));assert len(oldmap)==12001
base_asymmetric=0
for d,amp in oldmap.items():
    for g,ch in zip(gens,chars):
        u,s=wedge(d,g)
        if oldmap.get(u,0)!=amp*s*ch:base_asymmetric+=1
print("old asymmetry generator violations",base_asymmetric)
g=gens[1];ch=chars[1];missing=mismatch=0
for d,w in oldmap.items():
    e,s=wedge(d,g);missing+=e not in oldmap;mismatch+=oldmap.get(e,0)!=w*s*ch
assert missing==sel["old_missing"] and mismatch==sel["old_mismatch"]
print("literal xy old missing/mismatch",missing,mismatch)
selected=set(map(tuple,SELECTED));assert len(selected)==8 and selected==set(tuple(z["rep"])for z in R)

newmap={};counts=[];orst=[];seen=set()
for z,Amp in zip(R,AMPS[tag]):
    S=tuple(z["rep"]);d={S:1};queue=deque([S])
    while queue:
        w=queue.popleft()
        for g,ch in zip(gens,chars):
            x,s=wedge(w,g);phase=d[w]*s*ch
            if x in d:assert d[x]==phase
            else:d[x]=phase;queue.append(x)
    assert len(d)==z["orbit"] and not set(d)&set(oldmap) and not set(d)&seen
    assert all(len(set(x)-set(ref))==z["rank"]for x in d)
    # all group stabilizers explicitly checked by character relative phase
    mult=Counter()
    for g in group:
        x,s=wedge(S,g);assert d[x]==s*char[g];mult[x]+=1
    assert set(mult.values())=={len(group)//len(d)}
    o=set(d);seen|=o;counts.append(len(o&selected));orst.append(len(d))
    for x,s in d.items():newmap[x]=s*Amp
assert selected<=seen and len(seen)==(720 if name=="control" else 768) and len(orst)==8
assert orst.count(48)==(1 if name=="control" else 0)
print("orbit sizes",orst,"directions",1+len(orst),"support",len(seen))
if tag=="1" and name=="best":
    candidates=SELECTION["candidates"];allseen=set()
    for row in candidates:
        S=tuple(row["rep"]);d={}
        for g in group:
            x,sg=wedge(S,g);sg*=char[g]
            assert x not in oldmap
            if x in d:assert d[x]==sg
            else:d[x]=sg
        assert len(d)==row["orbit"] and not set(d)&allseen and all(len(set(x)-set(ref))==row["rank"]for x in d)
        allseen|=set(d)
    assert len(candidates)==64
    assert [x["rep"]for x in sorted(candidates,key=lambda x:-x["score"])[:8]]==SELECTION["best"]
    assert [x["rep"]for x in sorted(candidates,key=lambda x:-x["individual"])[:8]]==SELECTION["control"]
    assert [x["rep"]for x in sorted([x for x in candidates if x["orbit"]==96],key=lambda x:-x["individual"])[:8]]==SELECTION["equal"]
    assert len(set(map(tuple,SELECTION["best"]))&set(map(tuple,SELECTION["control"])))==7
    assert len(set(map(tuple,SELECTION["best"]))&set(map(tuple,SELECTION["equal"])))==7
    print("all64 proposal orbit support/stabilizer and exact frozen ranking comparison PASS (numeric proposal scores only)")

def occupation(S):
    assert len(S)==N and S==tuple(sorted(set(S))) and all(0<=i<2*K for i in S)
    assert sum(orb[i][0]for i in S)==N//2 and not any(sum(orb[i][1][j]for i in S)for j in range(D))
for S in [*oldmap,*newmap]:occupation(S)
def norm2(a):return sum(x*x for x in a)
def q(i,j):return norm2(tuple(a-b for a,b in zip(orb[i][1],orb[j][1])))
def mask(o):return sum(1<<i for i in o)
oldrows=[(d,mask(d),w)for d,w in oldmap.items()];newrows=[(d,mask(d),w)for d,w in newmap.items()]
# Check literal old norm and kinetic against prior full exact old-old contraction.
dim,Z,T=map(int,contract.splitlines()[0].split())
assert dim==len(oldrows) and Z==sum(w*w for _,__,w in oldrows) and T==sum(w*w*sum(norm2(orb[i][1])for i in d)for d,_,w in oldrows)
V=Counter({int(k):int(v)for k,v in (x.split()for x in contract.splitlines()[1:])});cross=internal=0
Z0,T0,V0=Z,T,V.copy()
def merge_pair(source,target,am):
    d,b,co=source;e,c,ct=target
    if (b^c).bit_count()!=4:return 0
    i,j=sorted(set(d)-set(e));a,b=sorted(set(e)-set(d))
    if any(orb[i][1][t]+orb[j][1][t]!=orb[a][1][t]+orb[b][1][t]for t in range(D)):return 0
    direct=q(a,i)if orb[a][0]==orb[i][0]and orb[b][0]==orb[j][0]else 0
    exch=q(a,j)if orb[a][0]==orb[j][0]and orb[b][0]==orb[i][0]else 0
    if direct==exch:return 0
    # Literal ordered wedge delete then insert, bisect action independently of prefix bit parity.
    y=list(d);sign=1
    for t in (i,j):
        p=bisect_left(y,t);assert y[p]==t
        sign*=(-1)**p;y.pop(p)
    for t in (b,a):
        p=bisect_left(y,t);sign*=(-1)**p;y.insert(p,t)
    assert tuple(y)==e
    if direct:V[direct]+=2*am*sign
    if exch:V[exch]-=2*am*sign
    return 1
for j,row in enumerate(newrows):
    d,_,w=row;Z+=w*w;T+=w*w*sum(norm2(orb[i][1])for i in d)
    for a,b in combinations(d,2):
        if orb[a][0]==orb[b][0]:V[q(a,b)]-=w*w
    for other in oldrows:cross+=merge_pair(other,row,other[2]*w)
    for other in newrows[:j]:internal+=merge_pair(other,row,other[2]*w)
assert (Z,T,cross,internal)==tuple(int(EXPECTED[k])for k in ("Z","T","cross","internal"))
assert {str(k):str(v)for k,v in V.items()if v}==EXPECTED["V"]
# Independent rational Machin intervals using 48 and24 terms, root bisection exact, inherited audited Madelung.
def atan(x,n):
    p=sum((-1)**j*x**(2*j+1)/(2*j+1)for j in range(n))
    return p,p+x**(2*n+1)/(2*n+1) # n even
l,h=atan(F(1,5),48);a,b=atan(F(1,239),24);pi=(16*l-4*b,16*h-4*a)
def root(x,p):
    S=10**42;l=0;h=S
    while F(h,S)**p<=x:h*=2
    while h-l>1:
        m=(h+l)//2
        if F(m,S)**p<=x:l=m
        else:h=m
    return F(l,S),F(h,S)
def quo(a,b):
    assert b[0]>0
    z=[x/y for x in a for y in b];return min(z),max(z)
rs=F("0.5" if tag=="05" else tag)
def enclose(z,t,v):
    if D==3:
        L=(rs*root(4*pi[0]*N/3,3)[0],rs*root(4*pi[1]*N/3,3)[1])
        k=(2*pi[0]**2*F(t,z)/L[1]**2,2*pi[1]**2*F(t,z)/L[0]**2)
        qsum=sum(F(x,z*m)for m,x in v.items());iv=quo((qsum,qsum),(pi[0]*L[0],pi[1]*L[1]))
        se=quo((F("-2.837297480"),F("-2.837297479")),(2*L[0],2*L[1]))
    else:
        L=(rs*root(pi[0]*N,2)[0],rs*root(pi[1]*N,2)[1])
        k=tuple(F(2,N)*x*t/z/rs**2 for x in pi)
        iq=[quo((F(x,z),F(x,z)),root(F(m),2))for m,x in v.items()if x]
        iv=quo(tuple(sum(x[i]for x in iq)for i in (0,1)),L)
        se=quo((F("-3.900264921"),F("-3.900264919")),(2*L[0],2*L[1]))
    return tuple((k[i]+iv[i])/N+se[i]for i in (0,1))
lo,hi=enclose(Z,T,V)
assert F(EXPECTED["lower"])<=lo<=hi<=F(EXPECTED["upper"])
assert hi<F(PREVLOW) # prior residual state (not original CID)
assert hi<F(PREVUP)
oldlo,oldhi=enclose(Z0,T0,V0)
assert oldlo-hi>=F(EXPECTED["strict_gain"])
print("new minus exact reconstructed old gain lower",float(oldlo-hi))
print("exact literal wedge CAR and directed energy PASS",D,tag,Z,T,cross,internal,"new",float(lo),float(hi),"gain vs prior lower",float(F(PREVLOW)-hi))
