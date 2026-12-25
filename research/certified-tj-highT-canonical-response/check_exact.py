"""Exact local projected CAR/projector, Euler multiset, canonical trace coefficient, source threshold checks."""
from fractions import Fraction as F
from itertools import product,combinations,combinations_with_replacement
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np,json,math,subprocess
from geometry import graph,QH
if not __debug__:raise RuntimeError('exact assertions required')
def basis(N):
 return [sum((0 if s==0 else 1<<(2*i+s-1)) for i,s in enumerate(st))for st in product(range(3),repeat=N)]
def act(w,ops):
 s=1
 for m,c in ops:
  k=1<<m
  if bool(w&k)==c:return None
  s*=(-1)**((w&(k-1)).bit_count());w^=k
 return w,s
def operators(N,i,j):
 b=basis(N);idx={v:k for k,v in enumerate(b)};n=len(b)
 A=np.zeros((n,n),np.int64);X=np.zeros_like(A)
 for k,w in enumerate(b):
  n_i=((w>>(2*i))&1)+((w>>(2*i+1))&1);n_j=((w>>(2*j))&1)+((w>>(2*j+1))&1)
  z_i=((w>>(2*i))&1)-((w>>(2*i+1))&1);z_j=((w>>(2*j))&1)-((w>>(2*j+1))&1)
  for s in(0,1):
   v=act(w,[(2*j+s,False),(2*i+s,True)])
   if v is not None and v[0] in idx:A[idx[v[0]],k]+=v[1]
  X[k,k]+=z_i*z_j-n_i*n_j
  for a,c in ((i,j),(j,i)):
   v=act(w,[(2*c,False),(2*c+1,True),(2*a+1,False),(2*a,True)])
   if v is not None and v[0]in idx:X[idx[v[0]],k]+=2*v[1]
 assert np.all(X%2==0);P2=-X//2
 diag=lambda k:np.diag([((w>>(2*k))&1)+((w>>(2*k+1))&1)for w in b])
 I=np.eye(n,dtype=np.int64);O=diag(i);R=diag(j)
 assert np.array_equal(A.T@A,(I-O)@R) and np.array_equal(A@A.T,O@(I-R))
 assert np.any(A) and np.any(P2)and np.array_equal(P2,P2.T) and np.array_equal(P2@P2,2*P2)
 assert np.array_equal(O@A-A@O,A) and np.array_equal(R@A-A@R,-A)
 assert np.array_equal(P2@O,O@P2) and np.array_equal(P2@R,R@P2)
 for s in(0,1):
  D=np.diag([sum((w>>(2*k+s))&1 for k in range(N))for w in b])
  assert np.array_equal(D@A,A@D) and np.array_equal(D@P2,P2@D)
 return A,P2
operators(2,0,1);operators(3,0,2);operators(4,1,3)
print('PASS projected literal CAR directed spin-summed norm1; exchange projector norm1, local charge-neutral, global species neutral; noncontiguous spectator checks')
# Exact removal compression and PSD witness for all atomic P subsets on a 3-site chain.
B=basis(3);L=len(B)
for P in (set(s)for k in range(1,4)for s in combinations(range(3),k)):
 for i,j in ((0,1),(1,2)):
  if not ({i,j}&P):continue
  A,P2=operators(3,i,j)
  labels=[tuple((w>>(2*k))&3 for k in sorted(P))for w in B]
  for a,b in zip(*np.nonzero(A)):
   assert labels[a]!=labels[b] # removed directed hop has zero compression in fixed atomic occupations
  assert np.array_equal(P2,P2.T)and np.array_equal(P2@P2,2*P2) # removed -J P negative semidefinite
print('PASS removed-hop zero atomic compression and negative exchange projectors, all nonempty 3-site support choices')
# Exact tilted lattice displacement census: for closed walk, the first period winding is integer.
for a,b,R in ((3,3,1),(5,1,1),(4,4,2)):
 N=a*a+b*b
 dirs={(1,0),(-1,0),(0,1),(0,-1)}
 if R==2:dirs|={(1,1),(1,-1),(-1,1),(-1,-1),(2,0),(-2,0),(0,2),(0,-2)}
 c=F(max(abs(a*x+b*y)for x,y in dirs),N);l=-((-c.denominator)//c.numerator)
 reachable={(0,0)};found=False
 for m in range(1,l+1):
  reachable={(x+u,y+v)for x,y in reachable for u,v in dirs}
  for x,y in reachable:
   if (a*x+b*y)%N or (-b*x+a*y)%N:continue
   w=(a*x+b*y)//N
   assert abs(w)<=m*c
   if w:assert m>=l;found=True
 assert found
 print('PASS tilted period integer winding lower length',a,b,R,l)

# Coefficientwise canonical trace evenness, including AP seam signs and exchange factors.
# Exact integer matrix coefficients: multiply all perturbation factors by2; no β/!/positive claim.
N=3;B=basis(N);I=np.eye(len(B),dtype=np.int64)
terms=[]
for i,j in ((0,1),(1,2),(2,0)):
 A,P2=operators(N,i,j);w=1 if (i,j)==(2,0)else 0;sign=-1 if w else 1
 terms.extend([(2*sign*A,w),(2*sign*A.T,-w),(P2,0)])
sectors=defaultdict(list)
for i,w in enumerate(B):sectors[tuple(sum((w>>(2*k+s))&1 for k in range(N))for s in (0,1))].append(i)
for n in range(5):
 C=Counter()
 for word in product(range(len(terms)),repeat=n):
  A=I;w=0
  for a in word:
   M,u=terms[a];A=A@M;w+=u
  for sec,ix in sectors.items():
   c=int(np.trace(A[np.ix_(ix,ix)]));C[sec,w]+=c
 assert all(C[sec,w]==C[sec,-w]for sec,w in C)
 if n<3:assert all(c==0 for (sec,w),c in C.items()if w)
 print('canonical ring AP exact winding coefficients even',n,'sectors',len(sectors))
# Colored local arc encoding: H directed hop, E paired opposite artificial exchange arcs.
def components(arcs,marks=[]):
 adj=defaultdict(set)
 for a,b,c in arcs:adj[a].add(b);adj[b].add(a)
 for a in marks:adj[a]
 seen=set();out=[]
 for a in sorted(adj):
  if a in seen:continue
  Q=[a];S={a};seen.add(a)
  while Q:
   u=Q.pop()
   for v in adj[u]:
    if v not in seen:seen.add(v);S.add(v);Q.append(v)
  out.append(S)
 return out
def euler(arcs):
 A=defaultdict(list)
 for a,b,c in sorted(arcs,reverse=True):A[a].append((a,b,c))
 assert len(A) and Counter(a for a,b,c in arcs)==Counter(b for a,b,c in arcs)
 root=min(A);stk=[(root,None)];out=[]
 while stk:
  a,e=stk[-1]
  if A[a]:
   v=A[a].pop();stk.append((v[1],v))
  else:
   _,u=stk.pop()
   if u is not None:out.append(u)
 out=out[::-1]
 assert len(out)==len(arcs)and all(out[k][1]==out[(k+1)%len(out)][0]for k in range(len(out)))and Counter(out)==Counter(arcs)
 return out
def multsets(edges,maxm):
 H=[(a,b,'H')for i,j in edges for a,b in ((i,j),(j,i))]
 for he in range(maxm+1):
  for ee in range((maxm-he)//2+1):
   m=he+2*ee
   for x in combinations_with_replacement(range(len(H)),he):
    hh=[H[k]for k in x]
    for y in combinations_with_replacement(range(len(edges)),ee):
     art=[(a,b,'E')for k in y for a,b in (edges[k],edges[k][::-1])]
     yield sorted(hh+art),m
edges=[(0,1),(1,2),(2,3),(3,0)];rooted={};wind=Counter();n=0
for arcs,m in multsets(edges,6):
 if not arcs or len(components(arcs))!=1 or Counter(a for a,b,c in arcs)!=Counter(b for a,b,c in arcs):continue
 w=euler(arcs);k=tuple(w);assert k not in rooted;rooted[k]=tuple(arcs)
 # Artificial opposite arcs exactly cancel seam winding.
 t=lambda a,b:1 if (a,b)==(3,0)else(-1 if(a,b)==(0,3)else 0)
 real=sum(t(a,b)for a,b,c in arcs if c=='H');full=sum(t(a,b)for a,b,c in w)
 assert real==full and 4*abs(real)<=sum(c=='H'for a,b,c in arcs)<=m
 if m<4:assert real==0
 if m==4 and real:assert all(c=='H'for a,b,c in arcs);wind[real]+=1
 n+=1
assert wind=={-1:1,1:1}
print('PASS balanced connected colored multisets',n,'first winding pure hop m=L',dict(wind))
# Marked pair proof, disconnected and exchange-connected cases.
for edges,src,dst in [([(0,1),(1,2),(2,3),(3,0)],(0,1),(2,3)),([(0,1),(1,2),(3,4),(4,5),(0,3),(1,4),(2,5)],(0,3),(2,5))]:
 marks=list(src)+list(dst);div=Counter(src);div.subtract(dst)
 seen={};disc=0;paired=0
 for arcs,m in multsets(edges,6):
  if not arcs:continue
  q=Counter(a for a,b,c in arcs);q.subtract(b for a,b,c in arcs)
  if any(q[k]!=div[k]for k in set(q)|set(div)):continue
  C=components(arcs,marks)
  if any(not(S&set(marks)) or sum(div[k]for k in S)!=0 for S in C):continue
  walks=[]
  for S in C:
   B=[a for a in arcs if a[0]in S];u=[x for x in src if x in S];v=[x for x in dst if x in S];assert len(u)==len(v)>0
   Z=B+[(a,b,'M')for a,b in zip(sorted(v),sorted(u))];W=euler(Z)
   for k,a in enumerate(W):
    if a[2]!='M':continue
    T=[];j=(k+1)%len(W)
    while W[j][2]!='M':
     T.append(W[j]);j=(j+1)%len(W)
    assert T and T[0][0]==a[1] and T[-1][1]==W[j][0]
    walks.append(tuple(T))
  assert len(walks)==2 and Counter(w[0][0]for w in walks)==Counter(src)and Counter(w[-1][1]for w in walks)==Counter(dst)
  k=tuple(sorted(walks));assert k not in seen and Counter(a for w in walks for a in w)==Counter(arcs);seen[k]=arcs
  if len(C)>1:disc+=1
  if any(c=='E'for a,b,c in arcs):paired+=1
 assert disc>0 and paired>0
 print('PASS marked colored multiset injection',len(seen),'disconnected',disc,'exchange-containing',paired)
# Finite exact source metadata thresholds. Q=max_i sum(β|t_e|+sqrt(βJ_e)).
def sqrt_upper(x,den=10**6):
 x=F(x);k=math.isqrt((x.numerator*den*den)//x.denominator)
 if F(k*k,den*den)<x:k+=1
 z=F(k,den);assert z*z>=x and (k==0 or F((k-1)**2,den**2)<x)
 return z
def q_upper(N,E,H,J,T):
 d=Counter(v for e in E for v in e);x=Counter()
 for (a,b),w in H.items():x[a]+=w;x[b]+=w
 return max(F(x[i],QH*T)+d[i]*sqrt_upper(J/T)for i in range(N))
def tail(Q,l):
 assert 0<=Q<1 and l>=1
 return Q**l*(F(l*l,1-Q)+F(2*l)*Q/(1-Q)**2+Q*(1+Q)/(1-Q)**3)
out=[]
for r in json.load(open('source_receipts.json')):
 f=Path('official')/r['file'];assert subprocess.check_output(['git','hash-object',str(f)],text=True).strip()==r['pin']==r['current']
 d=json.loads(f.read_text(),parse_float=F);N,E,H,P,C,g=graph(d);p=d['params'];J=F(p['J'])
 assert J>=0 and p['N_up']>=0 and p['N_dn']>=0 and p['N_up']+p['N_dn']<=N
 T=next(t for t in range(1,101)if q_upper(N,E,H,J,t)<1);Q=q_upper(N,E,H,J,T)
 # Positive winding bound only where a physical cycle direction is identified.
 # For square tilted T1=(a,b), max of |d·T1|/N over allowed hop & exchange displacements.
 c=None;physL2=None
 if g['kind']=='tilted':
  a,b=g['a'],g['b'];v=[abs(a),abs(b)]
  if 't2'in p:v += [abs(a+b),abs(a-b)]
  if 't3'in p:v += [2*abs(a),2*abs(b)]
  c=F(max(v),N);physL2=N
 elif g['kind']=='rect':
  if g['px']:L=g['L'];c=F(1,L);physL2=L*L
  elif g['py']:L=g['M'];c=F(1,L);physL2=L*L
 lo=None if c is None else -((-c.denominator)//c.numerator)
 finite=None if c is None else T*physL2*c*c*tail(Q,lo)
 out.append(dict(instance=d['instance_id'],source_sha=r['pin'],J=str(J),N=N,T_sufficient=T,Q_upper=str(Q),Q_decimal=float(Q),
                 periodic_direction_c=str(c)if c is not None else None,minimum_winding_arc_length=lo,
                 finite_stiffness_upper_at_round_T=str(finite)if finite is not None else None))
 print('actual',d['instance_id'],'T',T,'Q',float(Q),'minimum winding',lo,flush=True)
assert len(out)==33
# Explicit square NN J=.4 negative T=13 and sufficient T=14; sqrt lower check.
q13=4*(F(1,13)+sqrt_upper(F(2,5*13))-F(1,10**6));assert q13>1
for J,T in [(F(1,5),10),(F(3,10),12),(F(2,5),14),(F(1,2),16),(F(1),24)]:
 Q=4*(F(1,T)+sqrt_upper(J/T));assert Q<1
 print('generic square sufficient',str(J),T,str(Q),float(Q))
# Exact summation identity for winding tail: tail L - tail L+1 = L² Q^L.
for Q in (F(1,2),F(7,8),F(99,100)):
 for L in range(1,12):assert tail(Q,L)-tail(Q,L+1)==L*L*Q**L
 # geometric pair tail identity
 assert Q**8/(1-Q)**2== (Q**4/(1-Q))**2
R=dict(official_pin='8f93cdc52874c5da118c520485f6ce9b5d2eda16',rows=out)
p=Path('thresholds.json')
if '--verify' in __import__('sys').argv:assert json.loads(p.read_text())==R
else:p.write_text(json.dumps(R,indent=2)+'\n')
print('PASS all33 actual source/geometry threshold checks and exact tail identities, negative T=13 J=.4')
