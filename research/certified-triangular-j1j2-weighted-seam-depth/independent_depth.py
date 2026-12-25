from itertools import product,combinations,permutations
from collections import Counter,defaultdict
from fractions import Fraction as F
import numpy as np, math, json, time
from functools import lru_cache
t0=time.monotonic()
NN={(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)}
NNN={(1,1),(2,-1),(1,-2),(-1,-1),(-2,1),(-1,2)}
D=NN|NNN
def norm(S):
 a,b=min(S);return tuple(sorted((x-a,y-b) for x,y in S))
def wt(p,q):
 d=(p[0]-q[0],p[1]-q[1]);return 8 if d in NN else 1 if d in NNN else 0
def key(S):
 N=len(S);E=list(combinations(range(N),2));M=[[wt(p,q) for q in S] for p in S]
 classes=defaultdict(list)
 for i,row in enumerate(M):classes[(row.count(8),row.count(1))].append(i)
 return min(tuple(M[p[i]][p[j]] for i,j in E) for q in product(*(permutations(classes[c]) for c in sorted(classes))) for p in [sum(q,())])
# Literal rooted lex-normalized animals, independent translation representative.
animals={((0,0),)}
out=[];minimum=None
for N in range(2,7):
 animals={norm(tuple(S)+(p,)) for S in animals for x,y in S for dx,dy in D for p in [(x+dx,y+dy)] if p not in S}
 keys=set(map(key,animals));records={tuple(r["p"]):r for r in json.load(open(f"prod{N}.json"))}
 assert keys==set(records);print("census",N,len(animals),len(keys),flush=True)
 E=list(combinations(range(N),2));mask=(1<<N)-1;full=(1<<(2*N))-1
 states=[i for i in range(full,-1,-1) if i.bit_count()==N];lookup={s:i for i,s in enumerate(states)}
 def sw(s):return ((s&mask)<<N)|(s>>N)
 # Distinct descending basis, explicit signed symmetry projectors with orbit multiplicity.
 columns=[]
 for par in (1,-1):
  seen=set();ls=[]
  for s in states:
   if s in seen:continue
   v=Counter()
   for x,z in [(s,1),(sw(s),1),(s^full,par),(sw(s)^full,par)]:v[x]+=z
   seen.update(v)
   if not v[s]:continue
   m=abs(v[s]);ls.append({i:z//m for i,z in v.items()})
  idx={s:(j,z) for j,row in enumerate(ls) for s,z in row.items()}
  assert all(abs(z)==1 for j,z in idx.values())
  columns.append((ls,idx))
 I=[np.diag([len(v) for v in L]).astype(np.int64) for L,_ in columns]
 # Alternative Pauli word action on basis state, physical Y convention differs by sign harmless for dot/current squared.
 def pauli(s,word):
  q=s;phase=1;im=0
  for i,a in word:
   bit=(s>>i)&1
   if a==2:phase*=1-2*bit
   else:
    q^=1<<i
    if a==1:phase*=1-2*bit;im+=1
  assert im%2==0
  return q,phase*(-1 if im%4==2 else 1)
 @lru_cache(None)
 def C(word,k):
  L,idx=columns[k];A=np.zeros((len(L),len(L)),np.int64)
  for j,col in enumerate(L):
   for s,v in col.items():
    q,a=pauli(s,word)
    if q in idx:
     i,b=idx[q];A[i,j]+=a*b*v
  return A
 @lru_cache(None)
 def dot(i,j,k):return sum(C(((i,a),(j,a)),k) for a in range(3))
 # i[S_i.S_j,S_i] is ±ε σσ/4; overall sign irrelevant, keep orientation of first site.
 def cw(i,j,a):
  b=(a+1)%3;c=(a+2)%3
  return [(1,((i,b),(j,c))),(-1,((i,c),(j,b)))]
 def cross(W,k):
  M=np.zeros_like(I[k])
  for w in W:
   for (a,p),(b,q) in product(w,repeat=2):
    M+=a*b*C(p+tuple((i+N,s)for i,s in q),k)
  return M
 a=F(-89,200) if N<6 else F(-59,125)
 # Coefficient for local dot is J/8=(w/8)/8=w/64; cross reserve−c/4.
 basis=[[(dot(i,j,k)+dot(i+N,j+N,k)-dot(i,j+N,k)-dot(j,i+N,k)) for i,j in E] for k in (0,1)]
 cur={}
 if N<=4:
  cur={(i,j,k):cross([cw(i,j,s) for s in range(3)],k) for i,j in E for k in (0,1)}
 for p in sorted(keys):
  cf=records[p]["coeff"] if N<=4 else [0]*(len(E)+N)
  assert all(type(c)==int and c>=0 for c in cf)
  for k in (0,1):
   terms=[(-a*N,I[k]),(F(-9,32),sum(dot(i,i+N,k) for i in range(N)))]
   for v,(i,j),w,c in zip(basis[k],E,p,cf):
    if w:terms.append((F(w,64),v))
    if c:terms.append((F(-c,16000),cur[i,j,k]))
   for i,c in enumerate(cf[len(E):]):
    if not c:continue
    W=[[]for s in range(3)]
    for j in range(N):
     if i==j:continue
     w=p[E.index(tuple(sorted((i,j))))]
     if w:
      for s in range(3):W[s].extend((w*c,x)for c,x in cw(i,j,s))
    terms.append((F(-c,1024000),cross(W,k)))
   den=math.lcm(*(x.denominator for x,_ in terms));bound=sum(abs(int(x*den))*int(abs(v).max())for x,v in terms)
   assert bound<2**60
   M=sum(int(x*den)*v for x,v in terms);assert np.array_equal(M,M.T)
   # Different quantization and residual proposal, exact final check.
   n=len(M);lam=np.linalg.eigvalsh(M.astype(float))[0];assert lam>0
   P=np.linalg.cholesky(M.astype(float)-min(lam*.25,1.0)*np.eye(n))
   for bits in (8,10,12,14,16,18):
    s=1<<bits;Q=np.rint(P*s).astype(np.int64)
    mx=max(sum(int(z)**2 for z in row)for row in Q);mm=int(abs(M).max())*s*s
    assert (mx+mm)*n<2**63
    # Pure integer Gram; all products and partial sums Cauchy-bounded by mx.
    R=M*s*s-Q@Q.T
    d=2*np.diag(R)-np.abs(R).sum(axis=1)
    margin=int(d.min())
    if margin>0:break
   else:raise ArithmeticError((N,p,k))
   out.append((N,p,k,bits,margin));minimum=margin if minimum is None else min(minimum,margin)
 print("alternate integer PSD",N,len(keys)*2,"min margin",min(x[-1]for x in out if x[0]==N),"secs",time.monotonic()-t0,flush=True)
 C.cache_clear();dot.cache_clear()
assert len(out)==1270
print("ALL1270 PASS",minimum,"secs",time.monotonic()-t0,flush=True)
# rational upper dependency and temperature + mixture weights.
from pathlib import Path
assert Path("chain_rows.json").read_bytes()==Path("../qmbl_triangular_j2_seam/chain_rows.json").read_bytes()
R=json.load(open("transfer_rows.json"));S=json.load(open("chain_rows.json"))
assert R["source_sha"]==S["source_sha"]=="783862ff87f7eb6c718546135f47cf6588de19a4"
L=F(-5283923,10000000)
for r,u in zip(R["answers"],S["rows"]):
 U=F(u["site"]);assert U==F(r["U"])
 for k,a in (("6",F(-89,200)),("7",F(-59,125))):
  b=r["bounds"][k];gap=a-U;T=F(b["T_sufficient"])
  assert gap>0 and a==F(b["class_lower"]) and gap==F(b["gap"]) and T==F(math.floor(gap*F(10,7)*10**6),10**6)
  assert U+F(7,10)*T<a and F(b["conditional_nonclass_weight"])==gap/(a-L)
  print("transfer",r["degree"],k,float(T),float(gap/(a-L)))
print("all exact transfers PASS",flush=True)
