from itertools import combinations,product
from fractions import Fraction as F
from collections import Counter
from pathlib import Path
import json
W=next(z for z in json.loads(Path('tile_witness.json').read_text())if z['h']==14)
M=json.loads(Path('pair_matrices.json').read_text())
rows=json.loads(Path('trial_rows.json').read_text())
new=json.loads(Path('pairing_rows.json').read_text())
prior=next(x for x in json.loads(Path('physical_rows.json').read_text())['rows']if x['h']==14)
def assert_eq(a,b):assert a==b,(a,b)
def act(s,ops):
 p=1
 for i,create in ops:
  if bool(s&(1<<i))==create:return None,0
  p*=(-1)**((s&((1<<i)-1)).bit_count())
  s^=1<<i
 return s,p
# Recompute original tile integer Rayleigh by scalar CAR, no author's edge routine.
tv={}
E0=[(a,b)for a,b in combinations(range(8),2)if abs(a//4-b//4)+abs(a%4-b%4)==1]
assert len(E0)==10
for h in (0,2):
 n=(8-h)//2;q=W['tiles'][str(h)]['q'];states=[]
 for up in combinations(range(8),n):
  for dn in combinations(set(range(8))-set(up),n):
   states.append(sum(1<<(2*i)for i in up)+sum(1<<(2*i+1)for i in dn))
 # set ordering not relied upon: reenumerate sorted
 states=[]
 for up in combinations(range(8),n):
  for dn in combinations(sorted(set(range(8))-set(up)),n):
   states.append(sum(1<<(2*i)for i in up)+sum(1<<(2*i+1)for i in dn))
 d=dict(zip(states,q));assert len(d)==len(q)
 Z=sum(x*x for x in q);total=0;ns=[]
 for s,x in d.items():
  for i,j in E0:
   a=(s>>(2*i))&3;b=(s>>(2*j))&3
   if a+b==3 and a and b:
    total-=x*x
    if a==1:ops=[(2*i,False),(2*i+1,True),(2*j+1,False),(2*j,True)]
    else:ops=[(2*i+1,False),(2*i,True),(2*j,False),(2*j+1,True)]
    t,p=act(s,ops);total+=x*p*d.get(t,0)
   for a,b in ((i,j),(j,i)):
    if (s>>(2*a))&3:continue
    for sp in (0,1):
     t,p=act(s,[(2*b+sp,False),(2*a+sp,True)])
     total-=10*x*p*d.get(t,0)
 for i in range(8):
  up=sum(x*x for s,x in d.items()if (s>>(2*i))&1);dn=sum(x*x for s,x in d.items()if (s>>(2*i+1))&1)
  assert up==dn;ns.append(F(up+dn,Z))
 e=F(total,10*Z);assert e==F(W['tiles'][str(h)]['energy']);assert ns==list(map(F,W['tiles'][str(h)]['n']))
 tv[h]=(e,ns)
# Literal torus independent construction as unordered coordinate edges.
sites=list(product(range(8),repeat=2))
edges={frozenset((a,b)) for a,b in combinations(sites,2)if sum(min(abs(x-y),8-abs(x-y))for x,y in zip(a,b))==1}
assert len(edges)==128
own={(x,y):(x//4+2*(y//2),x%4+4*(y%2))for x,y in sites};h=[2 if i in W['layout']else 0 for i in range(8)]
outer=[]
for e in edges:
 a,b=sorted(e);i,p=own[a];j,q=own[b]
 if i!=j:outer.append((i,p,j,q))
assert len(outer)==48
E=sum(tv[x][0]for x in h)-F(1,20)*sum(tv[h[i]][1][a]*tv[h[j]][1][b]for i,a,j,b in outer)
assert E==F(W['U'])
def quad(m,q):
 a,b=q
 return int(m[0][0])*a*a+2*int(m[0][1])*a*b+int(m[1][1])*b*b
for orient,ref in zip(('H','V'),rows):
 R=[next(z for z in M if z['orient']==orient and z['h2']==h)for h in (2,2,2,0)]
 V=[(ref['scale'],z)for z in ref['coef']]
 own={}
 for i,z in enumerate(R):
  ox,oy=(0,2*i)if orient=='H'else (4*(i%2),4*(i//2))
  for s,(x,y)in enumerate(z['pos']):
   a=(x+ox,y+oy);assert a not in own;own[a]=(i,s)
 assert set(own)==set(sites);local=[[]for _ in R];outer=[]
 for e in edges:
  a,b=sorted(e);i,p=own[a];j,q=own[b]
  if i==j:local[i].append(tuple(sorted((p,q))))
  else:outer.append((i,p,j,q))
 assert len(outer)==32 and all(len(z)==24 for z in local)
 for i,z in enumerate(R):
  assert set(local[i])==set(map(tuple,z['E']))
  assert set(map(tuple,z['K']))=={(p,q)for p,q in local[i]if (p<8)!=(q<8)}
  assert len(z['K'])==4
 Z=[quad(z['G'],v)for z,v in zip(R,V)]
 n=[[F(quad(m,v),N)for m in z['D']]for z,v,N in zip(R,V,Z)]
 assert [sum(d)for d in n]==[12,12,12,14] and all(0<=x<=1 for d in n for x in d)
 e=sum(F(quad(z['H'],v),10*N)for z,v,N in zip(R,V,Z))-F(1,20)*sum(n[i][a]*n[j][b]for i,a,j,b in outer)
 assert e==F(ref['E']) and (e+F(657,10))/F(19,10)==F(ref['A'])
 print('exact literal 128 edges, 96+32 and fixed density',orient,float(e))
A=F(rows[0]['A']);oldA=F(prior['ground']['A'])
assert A<oldA<20 and F(rows[0]['E'])<F(rows[1]['E'])<E
# Independent DP: min sum b^2 for fixed occupation counts.
def dp(n):
 a={0:0}
 for _ in range(n):
  c={}
  for s,w in a.items():
   for b in range(5):c[s+b]=min(c.get(s+b,10**6),w+b*b)
  a=c
 return a
p,q=dp(50),dp(14)
def caps(cap,k):
 Fns=[[]for _ in range(7)]
 for a in range(21):
  b=56-2*a;c=2*a;u=p[b];v=q[c]
  g=F(250+9*b-2*u+8*c-2*v,4);o=F(10*b-2*u+8*c-2*v,4)
  r=F(a*(81+a)-v,128) if k==1 else F(a)
  w=F(k*(250*(a+1)+(9-a)*b-2*u),512)
  wo=F(k*(250*a+(10-a)*b-2*u),512)
  for L,x in zip(Fns,[a+F(k,128)*(g-a),a+F(k,128)*(o-a),r+F(k,128)*(g-a),r+F(k,128)*(o-a),w,wo,F(250-b,4)]):L.append(x)
 # independent LP dual: supporting affine slope>=0, optimum at crossing of active affine lines or zero.
 result=[]
 for fs in Fns:
  slopes={F(0)}|{(fs[j]-fs[i])/(j-i)for i,j in combinations(range(21),2) if fs[j]>=fs[i]}
  result.append(min(t*cap+max(f-t*a for a,f in enumerate(fs))for t in slopes))
 return min(result[i]for i in (0,2,4,6)),min(result[i]for i in (1,3,5))
for ca,expect in [(A,new),(oldA,prior['ground'])]:
 K={k:caps(ca,k)for k in (1,2,4,8,16)}
 assert K=={int(k):tuple(map(F,v))for k,v in expect['K'].items()}
 for r in (1,2,4,8):
  assert {k:F(v)for k,v in expect['orbit'][str(r)].items()}==dict(single=min(K[1][0],K[r][0]/r),trace=min(K[2][0],K[2*r][0]/r),offsingle=min(K[1][1],K[r][1]/r),offtrace=min(K[2][1],K[2*r][1]/r))
 assert F(expect['pi_single'])==min(K[1][0],K[2][0]/2)
 print('dual slopes exact all five ranks, orbit total/offdiag',float(ca),float(K[1][0]),float(K[8][0]/8))
# D4 orbits via all coordinate swap/sign flips on Z8x8.
orbits={frozenset((s*a%8,t*b%8)for a,b in ((x,y),(y,x))for s,t in product((-1,1),repeat=2))for x,y in sites}
assert Counter(map(len,orbits))=={1:2,2:1,4:9,8:3}
# For staggered (4,4), canonical +x/+y tails rotate to +y/-x, second receives minus sign.
# Amax20: if no full row/col, boundary>=2(r+c)>=16; if one full row, no full col because union size15>14. all eight cols partial. likewise full col.
assert min(r+c for r,c in product(range(1,9),repeat=2)if r*c>=14)==8
H={(x,y)for x in range(5)for y in range(3)}-{(0,0)}
assert len(H)==14 and sum(e<=H for e in edges)==20
assert all(F(new['K'][str(k)][i])<F(prior['ground']['K'][str(k)][i])for k in (1,2,4,8,16)for i in (0,1))
print('scalar CAR original, exact geometry, source constraints and strict rank improvements PASS')
