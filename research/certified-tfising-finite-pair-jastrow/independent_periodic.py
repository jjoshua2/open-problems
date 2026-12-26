from itertools import product,combinations
from fractions import Fraction as F
from pathlib import Path
from math import ceil
import json
D=Path("qmbl_tfi_pair_finite")
def readlog(f):
 p=(D/f).read_text().splitlines();L,*w=map(int,p[0].split()[1:]);S={z.split()[0]:int(z.split()[1])for z in p[1:]if not z.startswith("HOLE")};return L,w,S
def types(u,v):
 a,b=abs(u[0]-v[0]),abs(u[1]-v[1])
 if a+b==1:return 0
 if a==b==1:return 1
 if a+b==2 and (a==0 or b==0):return 2
 return None
def wired(f):
 L,w,S=readlog(f);assert L==5;N=1<<L;c=L//2;sites=set(product(range(L),repeat=2));ext=set(product(range(-2,L+2),repeat=2))-sites
 def part(wire,hole,zz=False):
  E=[[],[],[]]
  for u,v in combinations(sorted(sites),2):
   k=types(u,v)
   if k is not None and (not hole or (c,c)not in (u,v)):E[k].append((u,v))
  field=defaultdict(list)
  if wire:
   for u in sites:
    if hole and u==(c,c):continue
    for v in ext:
     k=types(u,v)
     if k is not None:field[u].append(k)
  def weight(x,y,k):return w[2*k+(x!=y)]**2
  def bit(x,j):return (x>>j)&1
  row=[]
  for i in range(L):
   rr=[]
   for x in range(N):
    z=1
    for k,e in enumerate(E):
     for u,v in e:
      if u[0]==v[0]==i:z*=weight(bit(x,u[1]),bit(x,v[1]),k)
    for j in range(L):
     for k in field[i,j]:z*=weight(bit(x,j),0,k)
    if zz and i==c:z*=1-2*(bit(x,c)^bit(x,c+1))
    rr.append(z)
   row.append(rr)
  def inter(i,j):
   e=[(u[1],v[1],k)for k,l in enumerate(E)for u,v in l if u[0]==i and v[0]==j]
   return [[prod(weight(bit(x,u),bit(y,v),k)for u,v,k in e)for y in range(N)]for x in range(N)]
  near=inter(0,1);A=[[row[0][s]*near[s][t]*row[1][t]for t in range(N)]for s in range(N)]
  for j in range(2,L):
   B=inter(j-2,j);C=inter(j-1,j)
   # literal direct triple contraction, no butterfly
   A=[[row[j][u]*C[t][u]*sum(A[s][t]*B[s][u]for s in range(N))for u in range(N)]for t in range(N)]
  return sum(map(sum,A))
 def prod(v):
  a=1
  for z in v:a*=z
  return a
 from collections import defaultdict
 z=part(False,False);zz=part(False,False,True);wz=part(True,False);h=part(True,True)
 assert S==dict(Zf=z,Zzz=zz,Zw=wz,Zh=h,Xnum=h*prod((w[2*k]*w[2*k+1])**4 for k in range(3)))
 print('literal dense wired/free/hole/ZZ five integers',f,'PASS',flush=True)
wired('baseline5.log');wired('axial2_exact5.log')
rows=json.loads((D/'rows.json').read_text());Nmap={64:('square_64',{}),256:('square_256',{})}
for r in rows:
 L,w,S=readlog(r['log']);id=r['instance_id'];o=json.loads((D/(id.split('/')[-1]+'.json')).read_text())
 assert id==o['instance_id']
 n=o['n_sites'];h=F(str(o['params']['h']))
 if o['boundary']=='O':
  assert L==8 and n==64 and len(S)==3 and abs(S['NN'])<=112*S['Z']and 0<=S['X']<=64*S['Z']
  raw=-(F(S['NN'],S['Z'])+h*F(S['X'],S['Z']))/n
 else:
  side=int(n**.5);assert side*side==n and h==F(61,20)
  P=set(product(range(L),repeat=2));R=2 if w[-2:]!=[1,1]else 1;c=L//2
  # Literal actual periodic graph induced edges exactly open ones; outside shell alias allowed only fixed plus, no duplicate pair.
  allsites=set(product(range(side),repeat=2))
  patch_edges=set();cross={u:[]for u in P}
  for u in P:
   for dx,dy in product(range(-R,R+1),repeat=2):
    k=types((0,0),(dx,dy))
    if k is None or (k==2 and R<2):continue
    v0=(u[0]+dx,u[1]+dy);v=(v0[0]%side,v0[1]%side)
    assert v!=u and v not in [a for a,b in cross[u]] # each physical neighbor unique
    cross[u].append((v,k))
    if v in P:assert v0==v;patch_edges.add((min(u,v),max(u,v),k))
  expect={(u,v,types(u,v))for u,v in combinations(sorted(P),2)if types(u,v)is not None and (types(u,v)!=2 or R==2)}
  assert patch_edges==expect
  for k in range(R+1):
   assert sum(k==t for v,t in cross[c,c])==4 and all(v in P for v,t in cross[c,c]if t==k)
  raw=-2*F(S['Zzz'],S['Zf'])-h*F(S['Xnum'],S['Zw'])
  print('literal periodic induced graph and complete external incidence',side,L,len(patch_edges),flush=True)
 u=F(ceil(raw*10**11),10**11);nom=min(F(str(x['energy']))/n for x in o['rows'])
 assert (raw,u,nom)==tuple(F(r[k])for k in ('exact_rational_bound','upper_outward','nominal_best')) and u>nom
print('all11 exact energy fractions, upward endpoints and nominal comparisons PASS',flush=True)
