"""Low shell particle/hole test of frozen states. No dependence on target energies in the calculation."""
from functools import lru_cache
from pathlib import Path
import os, json, time, itertools, hashlib, math
import numpy as np

start=time.monotonic()
job=os.environ["CELL"]
parent=json.loads(Path("parents.json").read_text())[job]
def note(*t):
    print(round(time.monotonic()-start,1), *t,flush=True)
hub=job=="421"
dim=3 if job in ("340","602") else 2
n=25 if hub else (7 if dim==3 else 9)
N=2*n
sites=64 if hub else N
rs=1. if hub else float(parent["id"].split("_")[-1])
L=8. if hub else rs*(N*(np.pi if dim==2 else 4*np.pi/3))**(1/dim)
dk=2*np.pi/L
gapcap=2.344 if hub else (4 if dim==3 else 8)*dk**2/2
spin=(0,1)
perm=list(itertools.permutations(range(dim)))
axes=list(itertools.product([-1,1],repeat=dim))
@lru_cache(None)
def kinetic(k):
    return -2*sum(math.cos(dk*i) for i in k) if hub else .5*dk**2*sum(i*i for i in k)
def grid():
    modes=itertools.product(range(8) if hub else range(-4,5),repeat=dim)
    return sorted(modes,key=lambda k:(round(kinetic(k),9),k))
K=grid()
occ=tuple(K[:n]);occset=set(occ)
assert kinetic(K[n])>kinetic(K[n-1])+1e-6
vir=tuple(k for k in K[n:] if kinetic(k)-kinetic(occ[-1])<=gapcap-2*(kinetic(K[n])-kinetic(occ[-1]))+1e-7)
def canon(a): return tuple(i%8 for i in a) if hub else tuple(a)
def minus(a,b):return canon(x-y for x,y in zip(a,b))
def plus(a,b):return canon(x+y for x,y in zip(a,b))
@lru_cache(None)
def coul(q):
    if hub:return 8/64
    w=sum(i*i for i in q)
    return 0. if not w else (1/(L*np.sqrt(w)) if dim==2 else 1/(np.pi*L*w))

# Spin-block label is a tuple of two [(hole,particle),...] tuples.
# Each new particle replaces the old column in place.
def transitions(count,group):
    for a in itertools.combinations(group,count):
        k=canon(map(sum,zip(*a))) if count else (0,)*dim
        yield a,k,sum(map(kinetic,a))
def triples():
    for cnt in ([1,2] if hub else [0,1,2,3]):
        def combos(group):
            for u,k,e in transitions(cnt,group):
                for v,l,f in transitions(3-cnt,group):
                    yield u,v,plus(k,l),e+f
        particles={}
        for u,v,k,e in combos(vir):
            if e<=3*kinetic(occ[-1])+gapcap+1e-7:
                particles.setdefault(k,[]).append((u,v,e))
        for a,b,k,t in combos(occ):
            for u,v,e in particles.get(k,()):
                if e-t<=gapcap+1e-7:
                    yield (tuple(zip(sorted(a),sorted(u))),tuple(zip(sorted(b),sorted(v))))
T=list(triples())
note("triples",len(T),n,len(vir),gapcap)
assert len(T)==(2128 if hub else (8616 if dim==3 else 2008))
@lru_cache(None)
def shift(q):
    if hub:return 0.
    s=sum(plus(k,q) not in occset for k in occ)/n
    q2=dk**2*sum(x*x for x in q)
    omega2=3/rs**3 if dim==3 else 2*math.sqrt(q2)/rs**2
    e=q2/(2*s)
    return math.sqrt(e*e+omega2)-e
def parity(v):
    return (-1)**sum(b<a for i,a in enumerate(v) for b in v[i+1:])

# Compile the connected prescription and its controls into two pair lookups
# per scattering path. Include exchange by permuting identical final spins.
pairs={}
def pair(i,j,b):
    a=plus(i,minus(j,b))
    assert i in occset and j in occset and a not in occset and b not in occset
    z=(((i,a),),((j,b),))
    return pairs.setdefault(z,len(pairs))
def paths(z):
    h=[q for w in z for q,_ in w]
    D=sum(kinetic(p)-kinetic(o) for w in z for o,p in w)
    assert D>1e-8
    for up in itertools.permutations([p for i,p in z[0]]):
        for dn in itertools.permutations([p for i,p in z[1]]):
            sign=parity(up)*parity(dn)
            f=up+dn
            E3=D+sum(shift(minus(i,p)) for i,p in zip(h,f))
            for c in ([0 if len(up)==1 else 2] if hub else range(3)):
                j=(c+1)%3;k=(c+2)%3
                a,b,d=h[c],h[j],h[k]
                B,C=f[j],f[k]
                G,H=minus(b,B),minus(d,C)
                m,r=plus(a,G),plus(a,H)
                vg,vh=coul(G),coul(H)
                # Band mixed difference. In the gas this is G dot H.
                mixed=kinetic(f[c])+kinetic(a)-kinetic(m)-kinetic(r)
                g,hole=m in occset,r in occset
                i1=pair(m,d,C) if g else pair(a,b,B)
                i2=pair(r,b,B) if hole else pair(a,d,C)
                l1=(vg if g else -vh)/D
                l2=(vh if hole else -vg)/D
                if not g and not hole:
                    u=1.;v=-mixed
                elif g and hole:
                    u=-1.;v=-mixed
                elif g:
                    u=0.;v=mixed*vg/vh
                else:
                    u=0.;v=mixed*vh/vg
                yield i1,i2,sign*u,sign*v/E3,sign*v/D,sign*l1,sign*l2
a=np.array([(k,*p) for k,z in enumerate(T) for p in paths(z)])
it,i1,i2=a[:,:3].T.astype(int)
u,v,bare,l1,l2=a[:,3:].T
def coefficients(amplitude):
    w=amplitude[i1];y=amplitude[i2]
    def add(x):return np.bincount(it,weights=x,minlength=len(T))
    return add(u*w*y),add(v*w*y),add(bare*w*y),add(l1*w+l2*y)
for z in list(pairs):pairs.setdefault(z[::-1],len(pairs))
D2=np.array([sum(kinetic(p)-kinetic(h) for w in z for h,p in w) for z in pairs])
barepair=-np.array([coul(minus(z[0][0][0],z[0][0][1])) for z in pairs])/D2
U,_,V,F=coefficients(barepair)
error=float(np.max(abs(U+V-F)))
note("pairs",len(pairs),"bare path residual",error)
assert error<1e-10

# Symmetry average signed determinant coefficients. Do not assume
# that any two configurations have the same measured amplitude.
allmom=sorted({k for z in list(pairs)+T for w in z for h,p in w for k in (h,p)}|occset)
maps=[{k:canon(k[i]*s for i,s in zip(order,signs)) for k in allmom} for order in perm for signs in axes]
def orbit(table):
    lookup={z:i for i,z in enumerate(table)}
    group=np.full(len(table),-1,int)
    weighting=np.ones(len(table))
    num=0
    for i,z in enumerate(table):
        if group[i]>=0:continue
        found={};zero=False
        for g in maps:
            key=[];sign=1
            for w in z:
                h=[g[o] for o,p in w];p=[g[q] for o,q in w]
                sign*=parity(h)*parity(p)
                key.append(tuple(zip(sorted(h),sorted(p))))
            for alt in (tuple(key),tuple(key[::-1])):
                j=lookup[alt]
                if j in found and found[j]!=sign:zero=True
                found[j]=sign
        for j,s in found.items():
            group[j]=num;weighting[j]=s if not zero else 0.
        num+=1
    assert group.min()>=0
    sizes=np.bincount(group)
    def avg(x):
        return weighting*(np.bincount(group,weights=x*weighting)/sizes)[group]
    note("orbits",len(table),num)
    return avg
avg2=orbit(list(pairs));avg3=orbit(T)
assert np.max(abs(avg2(barepair)-barepair))<1e-10
assert np.max(abs(avg3(F)-F))<1e-10

# Project onto normalized free determinants by integration against |parent|^2.
# Use explicit small determinants, including at singular free-sea rows.
source=Path("sample.npz")
digest=hashlib.sha256(source.read_bytes()).hexdigest()
data=np.load(source)
B=int(data["B"]); assert int(data["seed"])==(490000 if os.getenv("INDEPENDENT") else 390000)+int(job)
X,S,A,E=[data[k] for k in ("X","S","A","E")]
if hub:
    pts=np.array([(i%8,i//8) for i in range(64)])
    X=pts[np.nonzero(X.reshape(-1,64))[1].reshape(-1,N)]
fit=np.arange(len(E))%B < B//3
if os.getenv("INDEPENDENT"):fit[:]=False
test=~fit
