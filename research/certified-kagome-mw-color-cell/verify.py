from fractions import Fraction as F
from math import factorial,isqrt
from collections import Counter
from itertools import product,permutations,combinations
import json
def atan(q,k):
 s=sum((-1)**j*q**(2*j+1)/(2*j+1)for j in range(k));t=s+(-1)**k*q**(2*k+1)/(2*k+1)
 return min(s,t),max(s,t)
a,b=atan(F(1,5),32);c,d=atan(F(1,239),20);pl=16*a-4*d;ph=16*b-4*c
def ceil(x,n):return -(-x.numerator*n//x.denominator)
GRID=10**12
def omega(i,L):
 m=min(i%L,(-i)%L)
 if m==0:return F(0)
 if 2*m==L:return F(2)
 z=2*ph*m/L;assert z<pl
 t=sum(F((-1)**(j+1),factorial(2*j))*z**(2*j)for j in range(1,10));assert t>0
 return F(ceil(t,10**15),10**15)
DEL=[(0,0),(1,0),(0,1)]
PER=[]
for p in permutations(range(3)):
 a,b=(DEL[p[1]][i]-DEL[p[0]][i]for i in range(2))
 c,d=(DEL[p[2]][i]-DEL[p[0]][i]for i in range(2))
 det=a*d-b*c;assert abs(det)==1
 slope=(p[1]-p[0])%3;assert slope in (1,2)and p[2]==(p[0]+2*slope)%3
 PER.append((p,a,b,c,d,det,slope))
def ch(q,v,L):
 x,y,l=q;r,s,c=v
 return (3*x*r+3*y*s+L*l*c)%(3*L)
def orbit(q,L):
 out={q};todo=[q]
 for x,y,l in todo:
  opts=[((-x)%L,(-y)%L,(-l)%3)]
  for p,a,b,c,d,det,sign in PER:
   opts.append(((det*(d*x-b*y))%L,(det*(-c*x+a*y))%L,(l*sign)%3))
  if 3*x%L==0 and y==(2*x)%L:
   k=3*x//L;opts.append(((-x)%L,(-y)%L,(l-k)%3))
  for z in opts:
   if z not in out:out.add(z);todo.append(z)
 return out
def prepare(L):
 # Kagome as edges (r,c) joining honeycomb U_r to D_{r+delta_c}.
 S=list(product(range(L),range(L),range(3)));N=len(S)
 E=set()
 for x,y in product(range(L),repeat=2):
  for c,d in combinations(range(3),2):
   E.add(tuple(sorted(((x,y,c),(x,y,d)))))
   E.add(tuple(sorted((((x-DEL[c][0])%L,(y-DEL[c][1])%L,c),((x-DEL[d][0])%L,(y-DEL[d][1])%L,d)))))
 assert len(E)==2*N
 # literal graph automorphisms: six permutations and swap U,D; verify all edges.
 def mp(v,p,a,b,c,d):
  x,y,i=v;return ((a*x+c*y)%L,(b*x+d*y)%L,p[i])
 def sw(v):
  x,y,i=v;return ((-x-DEL[i][0])%L,(-y-DEL[i][1])%L,i)
 for p,a,b,c,d,det,sg in PER:
  assert {tuple(sorted((mp(x,p,a,b,c,d),mp(y,p,a,b,c,d))))for x,y in E}==E
 assert {tuple(sorted((sw(x),sw(y))))for x,y in E}==E
 # six cell edges and independent literal translation census.
 e0=[]
 for c,d in combinations(range(3),2):
  e0.append(((0,0,c),(0,0,d)))
  e0.append(((-DEL[c][0],-DEL[c][1],c),(-DEL[d][0],-DEL[d][1],d)))
 assert {tuple(sorted((((a+r)%L,(b+s)%L,c),((d+r)%L,(e+s)%L,f))))for ((a,b,c),(d,e,f))in e0 for r,s in product(range(L),repeat=2)}==E
 # explicit edge-transitivity by closure of one edge under all translations and automorphisms.
 edge=next(iter(E));orbitE=set();todo=[edge];orbitE.add(edge)
 for x,y in todo:
  opts=[tuple(sorted((sw(x),sw(y))))]+[tuple(sorted((mp(x,p,a,b,c,d),mp(y,p,a,b,c,d))))for p,a,b,c,d,det,sg in PER]
  for dx,dy in [(1,0),(0,1)]:
   opts.append(tuple(sorted((((x[0]+dx)%L,(x[1]+dy)%L,x[2]),((y[0]+dx)%L,(y[1]+dy)%L,y[2])))))
  for z in opts:
   if z not in orbitE:orbitE.add(z);todo.append(z)
 assert orbitE==E
 # exact directed dispersion in character basis Z_L^2 × Z_3, only complete-orthonormality needed.
 T=[omega(i,3*L)for i in range(3*L)]
 disp={q:L*L*sum(T[(ch(q,a,L)-ch(q,b,L))%(3*L)]for a,b in e0)for q in S}
 assert disp[(0,0,0)]==0 and all(v>0 for k,v in disp.items()if k!=(0,0,0))
 P=set(S);orbits=[]
 while P:
  q=min(P);O=orbit(q,L);assert O<=P;P-=O;orbits.append(O)
  # transformations of each character preserve dispersion on connected graph (rational rounded cos table invariant too).
  assert len({disp[x]for x in O})==1
 return S,disp,orbits
def groups(L,Q,pre):
 S,disp,orbits=pre;N=len(S)
 def diff(q):return ((Q[0]-q[0])%L,(Q[1]-q[1])%L,(Q[2]-q[2])%3)
 diret=Counter(disp[diff(q)]for q in S if q!=Q);orb=Counter()
 r=0
 for O in orbits:
  if Q in O:r=len(O);continue
  m=len(O);w=sum(1/disp[diff(q)]for q in O)
  dd=F(ceil(F(m)/w,10**12),10**12)
  orb[dd]+=m
 assert r and sum(diret.values())==N-1 and sum(orb.values())==N-r
 return diret,orb,r
def kkt(y,G,r,N):
 s=F(1,4)-r*y;assert 0<=s<=(N-r)*y
 count=0;D=F(0);inv=F(0);allinv=sum(F(n,d)for d,n in G)
 for i,(d,n)in enumerate(G):
  count+=n;D+=n*d;inv+=F(n,d);a=count*y-s
  if a<0:continue
  lam=a/D;assert lam*d<=y
  if i==len(G)-1 or lam*G[i+1][0]>=y:return lam*lam*D+y*y*(allinv-inv)
 raise AssertionError
def sqrtup(y):return F(isqrt(y.numerator*10**40//y.denominator)+1,10**20)
def solve(N,T,G,r,old):
 factor=min(F(1),F(4,3*T),F(2,3)*F(111499,250000));G=[(d*factor,n)for d,n in sorted(G.items())]
 def exc(q):
  y=F(q,GRID);return kkt(y,G,r,N)>F(1,2*T)*(y/2+sqrtup(y)/(2*N)+F(1,4*N*N))
 lo=GRID//(4*N)+1;hi=min(ceil(old,GRID),GRID//(4*r))
 if hi>lo and exc(hi):
  while hi-lo>1:
   mid=(hi+lo)//2
   if exc(mid):hi=mid
   else:lo=mid
  return min(old,F(hi,GRID))
 return old
rows=[]
for L in [6,12,18,24]:
 P=prepare(L);N=3*L*L
 for name,Q in [('G0',(0,0,0)),('Gcolor',(0,0,1)),('K0',(L//3,2*L//3,0)),('Kcolor1',(L//3,2*L//3,1)),('Kcolor2',(L//3,2*L//3,2)),('M0',(L//2,0,0))]:
  D,O,r=groups(L,Q,P)
  # phase rays of Q: one uniform, K or Gcolor equal 3-colors, M two colors.
  phase=sorted(Counter(ch(Q,v,L)for v in P[0]).values())
  k=len(phase);assert k in (1,2,3)and len(set(phase))==1
  u=(F(1,12)+F(1,6*N)if k==1 else F(1,12)+F(1,3*N)if k==2 else F(1,24)+F(1,4*N))
  # physical paired-norm universal and orbit-mass cap.
  for T in map(F,['.5','1','2','4','8','16']):
   pair=(F(3,4*N)+(1-F(1,N))*min(F(3,4),1/T))/3
   base=min(u,pair,F(1,4*r));a=solve(N,T,D,1,base);b=min(a,solve(N,T,O,r,base))
   rows.append(dict(L=L,mode=name,orbit_size=r,T=str(T),baseline=str(3*base),direct=str(3*a),orbit=str(3*b),strict=b<base,orbit_gain=b<a))
  print(L,name,r,[(z['T'],float(F(z['orbit'])),float(F(z['baseline'])))for z in rows if z['L']==L and z['mode']==name and z['strict']],flush=True)
# K0 and Kcolor1 are exactly the same orbit under subgroup + U-D exchange at K, enforce the stronger proven upper of both.
for L in [6,12,18,24]:
 q0=(L//3,2*L//3,0);q1=(L//3,2*L//3,1);q2=(L//3,2*L//3,2)
 assert orbit(q0,L)==orbit(q1,L) and q2 not in orbit(q0,L)
 for T in sorted({z['T']for z in rows}):
  a,b=(next(z for z in rows if z['L']==L and z['T']==T and z['mode']==m)for m in ['K0','Kcolor1'])
  v=min(F(a['orbit']),F(b['orbit']))
  for z in [a,b]:z['selected']=str(v)
for z in rows:
 z.setdefault('selected',z['orbit'])
 assert F(z['selected'])<=F(z['orbit'])<=F(z['direct'])<=F(z['baseline'])
 z['strict']=F(z['selected'])<F(z['baseline'])
 z['material']=F(z['baseline'])-F(z['selected'])>=F(1,1000)
 z['symmetry_gain']=F(z['selected'])<F(z['orbit'])
print('SUMMARY',sum(z['strict']for z in rows),sum(z['orbit_gain']for z in rows),len(rows))
print('ROWS',json.dumps(rows,separators=(',',':')))
