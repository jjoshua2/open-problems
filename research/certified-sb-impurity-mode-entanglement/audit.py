from fractions import Fraction as F
from itertools import product,combinations
from math import isqrt,comb
import ast,json
from pathlib import Path
S=Path('source_upper.py').read_text()
A=next(n for n in ast.parse(S).body if isinstance(n,ast.Assign)and any(isinstance(t,ast.Name)and t.id=='DATA'for t in n.targets))
Data=json.loads(ast.literal_eval(A.value.args[0]))
raw={}
for l in Path('hdf_replay.log').read_text().splitlines():
 p,h,v=l.split(' ',2);raw[h]=json.loads(v)
R={}
U={}
for l in Path('source_refined.log').read_text().splitlines():
 if l.startswith('REFINED '):
  _,nm,d=l.split(' ',2);R[nm]={k:list(map(F,v))for k,v in ast.literal_eval(d).items()}
 elif ' raw 'in l:
  nm,_,exact,_,upper=l.split();U[nm]=F(upper);assert F(exact)<=U[nm] and U[nm]-F(exact)<F(1,10**9)
expected=json.loads(Path('result.json').read_text());source=json.loads(Path('source_metadata.json').read_text())
def dot(u,v):return sum(a*b for a,b in zip(u,v))
def matvec(A,v):return [dot(r,v)for r in A]
def chain(e,b):
 e=F(e);b=[(F(a),F(v),F(w))for a,v,w in b]
 assert len({a for a,v,w in b})==len(b) and all(v and w==0 for a,v,w in b)
 n=len(b)+1;A=[[F(0)]*n for _ in range(n)];A[0][0]=e
 for i,(a,v,w)in enumerate(b,1):A[i][i]=a;A[0][i]=A[i][0]=v
 # Exact unnormalized Lanczos. Starting p0=e_d, all later p_j impurity component0.
 P=[[F(1)]+[F(0)]*(n-1)];B=[F(1)];alpha=[]
 for j in range(n):
  v=P[j];u=matvec(A,v);a=dot(v,u)/B[j];alpha.append(a)
  r=[x-a*y for x,y in zip(u,v)]
  if j:r=[x-B[j]/B[j-1]*y for x,y in zip(r,P[j-1])]
  assert all(dot(r,v)==0 for v in P)
  if j+1<n:
   bb=dot(r,r);assert bb>0 and r[0]==0
   P.append(r);B.append(bb)
  else:assert not any(r)
 # Exact orthogonality and tridiagonal: H p_j couples adjacent, normalized offdiagonal sqrt(B_j/B_(j-1))>0.
 assert all(dot(P[i],P[j])==(B[i]if i==j else 0)for i in range(n)for j in range(n))
 assert all(dot(P[i],matvec(A,P[j]))==(alpha[j]*B[j]if i==j else B[max(i,j)]if abs(i-j)==1 else 0)for i in range(n)for j in range(n))
 return n
# Independently clip probability triangle in coordinates (N,D) rather than line-pair enumeration.
def poly(r):
 P=[(F(0),F(0)),(F(1),F(0)),(F(2),F(1))] # empty,single,double distribution simplex
 forms={'N':(0,1,0),'P2':(0,0,1),'P0':(1,-1,1),'P1':(0,1,-2)}
 for name,(c,a,b)in forms.items():
  for sg,L in ((1,r[name][1]),(-1,-r[name][0])):
   f=lambda p:sg*(c+a*p[0]+b*p[1])-L
   Q=[]
   for x,y in zip(P,P[1:]+P[:1]):
    z,w=f(x),f(y)
    if z<=0:Q.append(x)
    if (z<0<w)or(w<0<z):
     t=z/(z-w);Q.append(tuple((1-t)*a+t*b for a,b in zip(x,y)))
   P=list(dict.fromkeys(Q));assert P
 return sorted({(1-n+d,d)for n,d in P})
# Independently directed log with 100 positive atanh terms and explicit tail.
def ln_bounds(x):
 assert x>=1;k=0
 while x>2:k+=1;x/=2
 def part(x):
  z=(x-1)/(x+1);s=sum(z**(2*j+1)/F(2*j+1)for j in range(100));t=z**201/(201*(1-z*z))
  return 2*s,2*(s+t)
 l,h=part(x);p,q=part(F(2));return l+k*p,h+k*q
def S_b(p):
 assert all(x>=0 for x in p)and sum(p)==1
 out=[ln_bounds(1/x)for x in p if x];w=[x for x in p if x]
 return tuple(sum(x*z[j]for x,z in zip(w,out))for j in (0,1))
def gridfloor(x):return F(x.numerator*10**9//x.denominator,10**9)
for i,(q,res,N,meta)in enumerate(zip(Data,expected,[(5,5),(5,5),(4,4),(6,5)],source)):
 assert res['N']==list(N)
 assert meta['sha'] and q['source'] in raw
 assert meta['sector']['conserved'].startswith(f'N_up = {N[0]}, N_dn = {N[1]}')
 for s,n in zip(('up','dn'),N):
  e,b=q['spins'][s];[[rr,ii],dims],B=raw[q['source']][s]
  assert dims==[1,1,2] and ii==0 and F(rr)==F(e)
  assert len(B)==len(b) and all(F(a)==F(x[0][0][0]) and F(v)==F(x[1][0][0]) and F(w)==F(x[1][0][1])for (a,v,w),x in zip(b,B))
  nmode=chain(e,b);assert 0<n<nmode-1
 assert meta['sector']['dimension']==comb(nmode,N[0])*comb(nmode,N[1])
 assert q['name']==res['name']
 equal=N[0]==N[1] and q['spins']['up']==q['spins']['dn'];assert equal==res['equal_spin']
 # Diagonal minimum by literal lower-filled bath modes for each impurity mask.
 vals=[]
 for a,b in product((0,1),repeat=2):
  z=F(q['U'])*a*b
  for s,n,x in zip(('up','dn'),N,(a,b)):
   eps,V=q['spins'][s];z+=F(eps)*x+min(sum(F(V[i][0])for i in occ)for occ in combinations(range(len(V)),n-x))
  vals.append(z)
 gap=min(vals)-U[q['name']];assert gap==F(res['gap'])>0 and min(vals)==F(res['diag_min'])
 csq=sum(F(v)**2+F(w)**2 for s in ('up','dn')for a,v,w in q['spins'][s][1]);C=F(res['C'])
 assert C*C>csq and (C-F(1,10**9))**2<=csq
 ep=F(res['eps']);assert 0<ep<=F(1,2)
 def ex(e):
  z=gap/C-e
  return z>0 and z*z>4*e
 assert ex(ep)and not ex(ep+F(1,10**9))
 h=S_b([ep,1-ep]);assert gridfloor(h[0])==gridfloor(h[1])==F(res['energy_entropy'])
 V=poly(R[q['name']]);assert V==[tuple(map(F,v))for v in res['vertices']]
 b=[]
 for x,y in V:
  z=1-x-y;b.append(S_b([x,y,z/2,z/2]if equal else [x,y,z]))
 low=min(l for l,h in b);high=min(h for l,h in b)
 assert gridfloor(low)==gridfloor(high)==F(res['polygon_entropy'])
 assert F(res['selected_entropy'])==max(F(res['energy_entropy']),F(res['polygon_entropy']))
 print(q['name'],'exact HDF+chain',nmode,'vertices',len(V),'gap',float(gap),'entropy',float(F(res['selected_entropy'])),flush=True)
assert F(expected[3]['polygon_entropy'])==0 and F(expected[3]['energy_entropy'])>0
print('all4 exact HDF, Lanczos, diagonal minimum, alternative polygon/log and epsilon controls PASS')
