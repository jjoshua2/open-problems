from fractions import Fraction as F
from itertools import product,combinations
from math import ceil
import json,hashlib
from pathlib import Path
def read(path):
 L,*weights=map(int,open(path).readline().split()[1:]);v={l.split()[0]:int(l.split()[1])for l in open(path)if not l.startswith('CASE')};return L,weights,v
# Independent brute literal graph on 3×3 diagonal-pair case, including wired exterior sites.
def edges(L,axial):
 P=list(product(range(L),repeat=2));cut=len(P)
 # pair interaction type from difference; exact unoriented internal edges and each incident outside edge once.
 es=[];ts=[(1,0),(0,1),(1,1),(1,-1)]+([(2,0),(0,2)]if axial else [])
 for i,j in P:
  for k,(a,b)in enumerate(ts):
   x,y=i+a,j+b
   typ=0 if k<2 else 1 if k<4 else 2
   if (x,y)in P:es.append(((i,j),(x,y),typ,False))
  for k,(a,b)in enumerate(ts):
   typ=0 if k<2 else 1 if k<4 else 2
   for sg in [-1,1]:
    x,y=i+sg*a,j+sg*b
    if (x,y)not in P:es.append(((i,j),(x,y),typ,True))
 return es
def brute(L,weights):
 P=list(product(range(L),repeat=2));center=(L//2,L//2);idx={p:i for i,p in enumerate(P)};es=edges(L,False)
 R={}
 for wire,hole in [(False,False),(True,False),(True,True)]:
  Z=Num=0
  for t in range(1<<(L*L)):
   w=1
   for a,b,k,ext in es:
    if ext and not wire or hole and center in (a,b):continue
    aa=t>>idx[a]&1;bb=0 if ext else t>>idx[b]&1
    w*=weights[2*k+(aa!=bb)]**2
   Z+=w;Num+=w*(1 if (t>>idx[center]&1)==(t>>idx[(center[0],center[1]+1)]&1)else -1)
  R[wire,hole]=Z,Num
 return {"Zf":R[False,False][0],"Zzz":R[False,False][1],"Zw":R[True,False][0],"Zh":R[True,True][0],"Xnum":R[True,True][0]*(weights[0]*weights[1]*weights[2]*weights[3])**4}
L,ws,v=read('exact3.log');assert brute(L,ws)==v;print('pair 3x3 literal all 512 masks free/wired/hole: PASS')
# Independently direct two-row transfer at axial L5, no butterfly and no row-count formulas.
def direct(L,weights,wire,hole,obs):
 P=list(product(range(L),repeat=2));center=(L//2,L//2);es=[(a,b,k,e)for a,b,k,e in edges(L,True)if (wire or not e)and (not hole or center not in (a,b))];N=1<<L
 row=[[]for i in range(L)];near=[[]for i in range(L)];far=[[]for i in range(L)]
 # use later row r (x coordinate); sort internal endpoints by row, outside ones anchored.
 for a,b,k,ext in es:
  if ext:row[a[0]].append((a[1],None,k));continue
  if a[0]==b[0]:row[a[0]].append((a[1],b[1],k));continue
  if a[0]>b[0]:a,b=b,a
  (near if b[0]-a[0]==1 else far)[b[0]].append((a[1],b[1],k))
 def rw(E,t,u=None):
  e=1
  for i,j,k in E:e*=weights[2*k+(((t>>i)&1)!= (0 if j is None else ((t if u is None else u)>>j)&1))]**2
  return e
 W=[[rw(row[i],t)for t in range(N)]for i in range(L)]
 A=[[[rw(near[i],t,u)for u in range(N)]for t in range(N)]for i in range(L)]
 B=[[[rw(far[i],t,u)for u in range(N)]for t in range(N)]for i in range(L)]
 V=[[W[0][s]*A[1][s][t]*W[1][t]for t in range(N)]for s in range(N)]
 for i in range(2,L):
  out=[[0]*N for _ in range(N)]
  for t in range(N):
   for u in range(N):
    x=sum(V[s][t]*B[i][s][u]for s in range(N))*A[i][t][u]*W[i][u]
    if obs and i==center[0]and (u>>center[1]&1)!=(u>>(center[1]+1)&1):x=-x
    out[t][u]=x
  V=out
 return sum(map(sum,V))
L,ws,v=read('axial2_exact5.log')
d={"Zf":direct(L,ws,False,False,False),"Zzz":direct(L,ws,False,False,True),"Zw":direct(L,ws,True,False,False),"Zh":direct(L,ws,True,True,False)}
d['Xnum']=d['Zh']*(ws[0]*ws[1]*ws[2]*ws[3]*ws[4]*ws[5])**4
assert d==v;print('axial2 5x5 literal dense two-row transfer all four sums PASS')
_,_,a=read('exact9.log');_,_,b=read('axial2_base9.log');assert a==b;print('axial2 weights1,1 exact reduction to diagonal pair 9x9 all four sums PASS')
# Literal source Hamiltonian and exact upper normalization.
raw=Path('official.json').read_bytes();assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()=='6f0f8a5aefd1d48ae2565491f455cd3354c4127a'
o=json.loads(raw);assert o['model']=='TFIsing'and o['lattice']=='square'and o['boundary']=='TDL'and F(str(o['params']['h']))==F(152219,50000)
rows=[]
for name in ['baseline11.log','exact9.log','exact11.log','axial2_exact9.log']:
 L,ws,v=read(name);zz=F(v['Zzz'],v['Zf']);x=F(v['Xnum'],v['Zw']);assert 0<zz<=1 and 0<x<=1
 E=-2*zz-F(152219,50000)*x;up=F(ceil(E*10**11),10**11)
 rows.append({'log':name,'L':L,'weights':ws,'ZZ_L':str(zz),'X_L':str(x),'energy_U_raw':str(E),'energy_U':str(up)})
 print(name,float(zz),float(x),float(E),str(up))
assert rows[0]['energy_U']==str(F(-322205744396,10**11))
assert F(rows[-1]['energy_U'])<F(rows[-2]['energy_U'])<F(rows[0]['energy_U'])
json.dump(rows,open('rows.json','w'),sort_keys=True)
