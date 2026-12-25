import itertools,time,collections
from functools import lru_cache
OPS=[(p,s) for p in itertools.permutations(range(4)) for s in(-1,1)]
def nei(v):
 i=next(i for i,x in enumerate(v) if x%2);out=[]
 for s in(-1,1):
  for j in range(4):
   if j==i:continue
   q=list(v);q[i]-=s;q[j]+=s;out.append(tuple(q))
 return tuple(out)
@lru_cache(None)
def nn(v):return nei(v)
def trans(v):
 t=tuple(2*(x//2) for x in v[:3])
 return t+(-sum(t),)
def canon(S):
 best=None
 for p,s in OPS:
  Y=sorted((s*v[p[0]]+1-s,s*v[p[1]],s*v[p[2]],s*v[p[3]]) for v in S)
  T=trans(Y[0]);q=tuple(tuple(x-y for x,y in zip(v,T)) for v in Y)
  if best is None or q<best:best=q
 return best

import base64,hashlib,json,math,resource
import numpy as np
# Nearest-neighbour spin-1/2 pyrochlore, exact induced-cluster floors.
# 4H is integer. For every cluster with n<=10 show 250*(4H)+468*n I>=0.
@lru_cache(None)
def graph_order(n,E):
    # Relabel by invariant colour refinement, breaking remaining ties by index.
    # Any identical result is an explicit graph isomorphism; dedup needs no
    # assumption that refinement separates all isomorphism classes.
    nb=[[] for _ in range(n)]
    for a,b in E:nb[a].append(b);nb[b].append(a)
    c=tuple(len(z) for z in nb)
    while True:
        keys=[(c[i],tuple(sorted(c[j] for j in nb[i]))) for i in range(n)]
        d={k:i for i,k in enumerate(sorted(set(keys)))}
        cc=tuple(d[k] for k in keys)
        if len(set(cc))==len(set(c)):c=cc;break
        c=cc
    order=sorted(range(n),key=lambda i:(c[i],i));at={i:j for j,i in enumerate(order)}
    return tuple(sorted(tuple(sorted((at[a],at[b]))) for a,b in E))
@lru_cache(None)
def sector(n):
    v=np.array([sum(1<<i for i in p) for p in itertools.combinations(range(n),n//2)],np.int64)
    lookup=np.full(1<<n,-1,np.int64);lookup[v]=np.arange(len(v))
    return v,lookup
proofs={}
def certify(n,E):
    k=(n,graph_order(n,E))
    if k in proofs:return proofs[k]
    E=k[1];v,lookup=sector(n);m=len(v)
    H=np.zeros((m,m),np.int64);rows=np.arange(m)
    for a,b in E:
        mask=((v>>a)^(v>>b))&1
        H[rows,rows]+=1-2*mask
        chosen=mask!=0;ix=lookup[v[chosen]^((1<<a)+(1<<b))]
        assert (ix>=0).all()
        H[rows[chosen],ix]+=2
    assert np.array_equal(H,H.T)
    A=250*H;A[rows,rows]+=468*n
    # Float Cholesky only proposes an integer factor (shift one unit).
    # Every product/summation below is EXACT: absolute dot sums <= max row
    # squared norm <2^53 by integer Cauchy-Schwarz; float64 multiplication
    # and summation therefore exact for these integer operands/results.
    L=np.linalg.cholesky(A.astype(float)-np.eye(m))
    SCALE=1<<18;U=np.rint(L*SCALE).astype(np.int64)
    assert np.isfinite(L).all() and m*int(np.abs(U).max())**2<2**63
    norm=int((U*U).sum(1).max());assert norm<2**53
    F=U.astype(float);G=F@F.T;assert np.array_equal(G,np.rint(G)) and np.abs(G).max()<2**53
    G=G.astype(np.int64);assert int(np.abs(A).max())*SCALE**2<2**62
    R=A*SCALE**2-G
    assert np.array_equal(R,R.T) and m*int(np.abs(R).max())<2**63
    diag=np.diag(R);gap=int((2*diag-np.abs(R).sum(1)).min());assert gap>0
    proofs[k]=gap
    return gap

def graph():
    labels = [(0, 0), (1, 1), (3, 9), (2, 5), (2, 11), (1, 4), (3, 6), (0, 6)]

    def tag(x):
        return 6 * (x[3] % 2) + (x[1] + 3 * x[2] + x[3]) % 6

    def cycle(k):
        c = []
        a = [0] * 4
        dirs = list(combinations(range(4), 3))[k] * 2
        for i, d in enumerate(dirs):
            c.append(tuple(a))
            a[d] += (-1) ** i
        assert not any(a)
        return c, dirs

    sites = []
    inc = {}
    for i, (k, l) in enumerate(labels):
        c, dirs = cycle(k)
        for j, p in enumerate(c):
            s = ((l // 6 + tag(p) // 6) % 2) * 6 + (l + tag(p)) % 6
            inc.setdefault((s, j % 2), []).append((i, j, p))
            if j % 2 == 0:
                sites.extend([(s, dirs[j]), (s, dirs[j - 1])])
    assert len(set(sites)) == len(sites) == 48 and len(inc) == 24
    adj = [[None] * 6 for _ in labels]
    for pair in inc.values():
        assert len(pair) == 2
        for (i, j, p), (k, l, q) in permutations(pair):
            adj[i][j] = k, l, tuple(a - b for a, b in zip(p, q))

    @lru_cache(None)
    def neighbors(v):
        i, x = v
        return {
            (k, tuple(a + b for a, b in zip(x, y))): (j, l)
            for j, (k, l, y) in enumerate(adj[i])
        }

    roots = [(i, (0,) * 4) for i in range(8)]
    for a in roots:
        n = neighbors(a)
        assert len(n) == 6 and a not in n
        for b in n:
            assert not (n.keys() & neighbors(b).keys())
            for c in neighbors(b):
                if a != c:
                    assert len(n.keys() & neighbors(c).keys()) <= 2
    return roots, neighbors, adj




from collections import Counter,defaultdict,deque
from fractions import Fraction as F
from itertools import product,combinations,permutations
def line(v):
 i=next(i for i,x in enumerate(v)if x%2)
 a=list(v);b=list(v);a[i]-=1;b[i]+=1
 out=set()
 for j in range(4):
  x=a.copy();x[j]+=1;y=b.copy();y[j]-=1
  out.update((tuple(x),tuple(y)))
 out.remove(v);return out
# All transformations preserve midpoint graph. Explicit BFS checks through radius four.
seen={(1,0,0,0)};front=seen.copy()
for d in range(4):
 front=set().union(*(set(nei(v)) for v in front))-seen;seen|=front
for v in seen:
 assert len(nei(v))==6 and set(nei(v))==line(v)
 for p,s in OPS:
  def f(x):
   q=[s*x[i]for i in p];q[0]+=1-s;return tuple(q)
  assert set(nei(f(v)))=={f(w)for w in nei(v)}
  assert sum(f(v))==1 and sum(x%2 for x in f(v))==1
  assert canon([v])==canon([f(v)])
print("LINE AND AFFINE POINT GROUP",len(seen),len(OPS),flush=True)
# Independently embed actual PEPS ring cover in periodic diamond line graph.
L=12
labels=[(0,0),(1,1),(3,9),(2,5),(2,11),(1,4),(3,6),(0,6)]
def cell(x):return tuple(a%L for a in x)
def tag(x):return 6*(x[3]%2)+(x[1]+3*x[2]+x[3])%6
def plus(a,i,k=1):
 b=list(a);b[i]=(b[i]+k)%L;return tuple(b)
A=[((-i-j-k)%L,i,j,k)for i,j,k in product(range(L),repeat=3)]
assert len(A)==L**3 and all(sum(a)%L==0 for a in A)
physical={(a,i)for a in A for i in range(4)}
tet=defaultdict(set)
for a,i in physical:
 tet[(a,0)].add((a,i));tet[(plus(a,i),1)].add((a,i))
assert len(tet)==2*L**3 and all(len(v)==4 for v in tet.values())
Hedges=set();cnt=Counter()
for T,sites in tet.items():
 for a,b in combinations(sorted(sites),2):
  e=(a,b);cnt[e]+=1;Hedges.add(e)
assert len(Hedges)==3*len(physical) and set(cnt.values())=={1}
# Check actual midpoint-neighbor graph exactly: v=2a+e_i on 2L torus.
def mid(s):
 a,i=s;return tuple((2*z+(k==i))%(2*L)for k,z in enumerate(a))
inverse={mid(s):s for s in physical};assert len(inverse)==len(physical)
Md=set()
for s in physical:
 v=mid(s);i=s[1]
 for j in range(4):
  if j==i:continue
  for e in [-1,1]:
   p=list(v);p[i]=(p[i]-e)%(2*L);p[j]=(p[j]+e)%(2*L)
   t=inverse[tuple(p)];Md.add(tuple(sorted((s,t))))
assert Md==Hedges
ringmap={};inc=defaultdict(list);inside=set();roots,N,adj=graph();nring=0
for rid,(k,l) in enumerate(labels):
 for a in A:
  if tag(a)!=l:continue
  nring+=1;v=a;edges=[];verts=[];ds=list(combinations(range(4),3))[k]*2
  for j,d in enumerate(ds):
   verts.append((v,j%2))
   if j%2==0:
    edge=(v,d);v=plus(v,d)
   else:
    v=plus(v,d,-1);edge=(v,d)
   assert edge in physical and edge not in ringmap
   ringmap[edge]=(rid,a,j);edges.append(edge)
  assert v==a and len(set(edges))==6
  for j in range(6):
   inside.add(tuple(sorted((edges[j-1],edges[j]))));inc[verts[j]].append(((rid,a),j,frozenset((edges[j-1],edges[j]))))
assert len(ringmap)==len(physical) and nring*6==len(physical)
assert len(inside)==len(physical) and inside<=Hedges
cross=set();ports=0
for T,pairs in inc.items():
 assert len(pairs)==2
 (r,j,X),(t,k,Y)=pairs;assert r!=t and X.isdisjoint(Y) and X|Y==tet[T]
 for a,b in product(X,Y):cross.add(tuple(sorted((a,b))))
 for (i,a),j,(p,b),k in [(r,j,t,k),(t,k,r,j)]:
  z,h,y=adj[i][j];assert (z,h)==(p,k) and cell(tuple(v+w for v,w in zip(a,y)))==b
  ports+=1
assert inside.isdisjoint(cross) and inside|cross==Hedges and len(cross)==2*len(physical)
assert ports==2*len(tet)==6*nring
print("UPPER MIDPOINT TORUS MATCH",L,len(physical),len(tet),nring,len(Hedges),len(inside),len(cross),ports,flush=True)
print("PHYSICAL PER SITE GAP",F(-117,250)-F(-4886423,10000000),"cross-edge mean at most",-(F(-117,250)-F(-4886423,10000000))/3)

# Additional independent fallback: tile the same ring graph with disjoint paired rings.
# Graph matching only on 8 ring types; distinct type pair and voltage shift define
# an involution over the whole translation lattice.
def matching(remaining):
 if not remaining:return []
 i=min(remaining)
 for j,(p,k,y) in enumerate(adj[i]):
  if p==i or p not in remaining:continue
  m=matching(remaining-{i,p})
  if m is not None:return [(i,j,p,k,y)]+m
 return None
m=matching(set(range(8)));assert len(m)==4
assert sorted([i for i,j,p,k,y in m]+[p for i,j,p,k,y in m])==list(range(8))
for i,j,p,k,y in m:
 assert adj[p][k]==(i,j,tuple(-x for x in y))
print("RING TYPE MATCH",m,flush=True)
# Check all rings paired exactly once in finite L=12 and matching edges physical.
partner={}
for i,j,p,k,y in m:
 for a in A:
  if tag(a)!=labels[i][1]:continue
  b=cell(tuple(v+w for v,w in zip(a,y)));assert tag(b)==labels[p][1]
  r=(i,a);s=(p,b);assert r not in partner and s not in partner
  partner[r]=s;partner[s]=r
assert len(partner)==nring
# Every pair has 2 ring cycles and exactly four crossing bonds from one common tetra.
group=defaultdict(set);members=defaultdict(list)
for e,(i,a,j) in ringmap.items():
 r=(i,a);s=partner[r];members[min(r,s)].append(e)
for a,b in Hedges:
 ra=ringmap[a][:2];rb=ringmap[b][:2]
 ka=min(ra,partner[ra]);kb=min(rb,partner[rb])
 if ka==kb:group[ka].add(tuple(sorted((a,b))))
assert len(members)==nring//2 and all(len(x)==12 for x in members.values())
assert len(group)==len(members) and all(len(x)==16 for x in group.values())
# Canonical ring positions to two ordered local cycles with shared tetra at (0,1) on each.
# The bond graph is 6-cycle on each ring, plus complete bipartite K2,2 at first adjacent pair.
E={tuple(sorted((i,(i+1)%6)))for i in range(6)}|{tuple(sorted((6+i,6+(i+1)%6)))for i in range(6)}|{(i,j)for i in [0,1]for j in [6,7]}
assert len(E)==16
# Explicit ordered mapping for every matched pair. Locate actual shared tetra via inc.
for T,pairs in inc.items():
 (ra,j,X),(rb,k,Y)=pairs
 if partner[ra]!=rb:continue
 key=min(ra,rb);assert key in group
 # local ring index relative to shared tetra's two incident spins (j-1,j)
 pos={}
 for s0 in members[key]:
  rr=ringmap[s0][:2];port=ringmap[s0][2]
  if rr==ra:z=(port-(j-1))%6
  else:assert rr==rb;z=6+(port-(k-1))%6
  pos[s0]=z
 assert sorted(pos.values())==list(range(12))
 EE={tuple(sorted((pos[a],pos[b])))for a,b in group[key]};assert EE==E
print("MATCHED PAIR GRAPH PASS",len(members),len(E),flush=True)
# Minimal Mz sector exact spin half. Proposal eigensolver only -> integer Rayleigh.
v,lookup=sector(12);d=len(v);K=np.zeros((d,d),np.int64);ix=np.arange(d)
for a,b in E:
 f=((v>>a)^(v>>b))&1;K[ix,lookup[v^(f*((1<<a)+(1<<b)))]]+=2;K[ix,ix]-=1
assert np.array_equal(K,K.T)
import zlib,base64,hashlib
q=np.frombuffer(zlib.decompress(base64.b85decode("c-qC8OGs5w6ozjqCM6^dj2=iqNZcMoDMds`l%psNiHZt)44efus8NF^5ri}=D5M8P^pL1g_9P;tBrHtAAS@(mQbN(wZh`;$4(ye(J)FValg+y4p0n3k>;M0?_d2<pM!U_s{%TArm%U<0_TwqCzx|ZmR?xg}LioRyyzDbC!}}P!KI`{aOJ#3<E_+R->^om%Us@!4UbpP_D%lTvW%oDbMjf>sy1r_@Z2ZGt{J}r`#ebf&phokIv--WOS@yt3*|V!<FTW!D{SMi^Z$tkk?FpaD_;xDvH&>+5HO=CB&EmGv-s^+xlKry#N@e%#mOZ;wbN-xuzdBQP^Pud$?Xnl2mOXGnbADLA7mnF_^|E``$zFWZ{COf9Jc3W~M;^%=crErI|KI_9fEVxsp1>D)0}tTC5AX!O$Xi2=fd1fZA;@Fyfb7~Wr6cCM>$1zwYaXuCeTOgTIfu6Dwz8+XUb8{he{Iv;e{ooNJvt%CTlbEV5xef}pCFG6_zR!mH++Zx=mGkGUcl$E_>#n<H^edVAU?zk|9Kz(p1eQtAU?#)$C3CFZ{DAH5Fg?Nzwi^k;3NEiFP=y63%<cW_~>~Gf8jIy!cY8ykHs3ZY#wyH_w@!{;J!^?WiOdy@iHE^RahPPZgDZ5J$obj^5hU_@Ng_%gJTBkJ!seUR>Mo-y~TUF?30F{hMnR1;2a(B>!Ks@hWvpua136)9+Z9Nu5f**NjCH2C%SLQ{H!v+R@9pgbm%&B%WC1e@<?G^>*F`^Cmyw?gEtJ{>ka??&0&1V4?2KO`hl*ZBj6hz!fW_LJWe)F9I;oHiI>ccU8Y|PP0wEFzRqR3{^+-^Gq>LQ5yU69K72$s&>MJ7e(-1N8riGYYF>U{_w^Zm@`ksr23`MjTi5S(76O0CBRYUyp>ya-TKs3_n;+Z<Z@@{T)%(u!5I69Ob*LZISO0wKFZCuC51$Y6Kwe_`AP?ll=Ocy(bewuaJwo^4F}TGa<~{a4`QuhE_UgXV_P+SZ49?Mk*!pR8E2~cOT<V<PuTTfkHF!*Zk~~>Fe$16!@j8qTd1OWh(8<{PX>}{BPBPNsKP%sI?%X(5efITy(EZN;{5h@N`OmuefnWHE-@FI!#d{{auO2-w#Em#Ih%<2~53J96<c&O%SMp5W|2uy*hxHB|`F$t21Bc+!;}sl(YjB?Efa3!^8FDxtYkda1gr~%Z{1AWQ0q@ZPbOD|416@I9&>eILT|%eOEp*K58@iY9+~R>wdi_LK(b?Gg=r%fzuA}qlK6Sv?Yy3>|XmQ0KzaOA3QKzU|)G_KBbuKObv+~Uk>OQ!ESFFQ*@CKZ)&tTudKEywteGB`TSUh|_e7%n4!|w-tK4N%aU&ua@eIxrw_Lb~2{r(f2qXY05-1_}3`(F0JvGvpHR#u(lxyd=g&J~<9ICpRkAwK@Rf)1dQ=o&os=ON<3xhb}OTHVU3lfHj4Ui@d}TW*~7+1K-8jaVPi_c76dgpZLvCVG<W&s`rg)<=!@$y}cfy+Su)eL8dwz43jzSf4O$Up;FdKj{-h`eeRO=if8dr}J_2eY#kmFl`?{>vw}<_pf8$ef)Q#SRc{%F+GoBeN4|&-^YygQHwRw_VKfRH(<oR!})Vs+P-?$K0eQleTVb)CidOOe<x!61KGgNN&")),dtype="<i8");assert len(q)==d
assert hashlib.sha256(q.astype('<i8').tobytes()).hexdigest()=="261e425a90b13d463a4ed794175cfe45a44c0ee02b01d6aeac44c7309f8a04a6"
assert np.array_equal(q,q[lookup[v^4095]])
norm=sum(int(x)**2for x in q);assert norm>0
# complement symmetry gives <Z>=0; fixed Mz gives <X>=<Y>=0 for each spin.
for i in range(12):assert sum(int(a)**2*int(1-2*((z>>i)&1))for a,z in zip(q,v))==0
num=sum(int(a)*int(b)for a,b in zip(q,K@q));U=F(num,4*12*norm)
assert U<F(-117,250)
# independent direct exchange permutation contraction.
chk=sum(2*sum(int(q[i])*int(q[lookup[int(z)^((((int(z)>>a)^(int(z)>>b))&1)*((1<<a)+(1<<b)))]])for i,z in enumerate(v))-norm for a,b in E)
assert chk==num
print("FALLBACK EXACT",U,float(U),"gap",F(-117,250)-U,float(F(-117,250)-U),flush=True)
import zlib,base64,hashlib
