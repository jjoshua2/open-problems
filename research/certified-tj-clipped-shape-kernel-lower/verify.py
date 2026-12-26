import numpy as np, json,sys,time
from collections import Counter
from itertools import combinations
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from scipy.optimize import minimize
from pathlib import Path
# physical terms K=-c^dag c-h.c., X=4(S.S-nn/4)
pos=[divmod(i,3) for i in range(9)]
pairs=list(combinations(range(9),2))
dist=lambda i,j:tuple(sorted(abs(a-b)for a,b in zip(pos[i],pos[j])))
def orbitg(i,j):
 d=dist(i,j)
 if d==(0,1):return 0,2 if 4 in(i,j) else -1
 if d==(1,1):return 1,1 if 4 in(i,j) else -1
 if d==(0,2):return 2,-2 if all(sum(v==1 for v in pos[k])==1 for k in(i,j)) else 1
 return None
# each term tuple (coefficient,operator,i,j,spectator_sites)
base=[];G=[];names=[]
def add(name,terms):names.append(name);G.append(terms)
for i,j in pairs:
 if dist(i,j)==(0,1):base.extend([(1,'K',i,j,()),(1,'X',i,j,())])
# all scalar two-site gauges
for k in range(3):
 for op in ('K','X','HH'):
  add(op+str(k),[(g,op,i,j,())for i,j in pairs if orbitg(i,j) is not None for k0,g in [orbitg(i,j)] if k==k0])
# holes one site: shell contrast
add('hole center',[(8 if i==4 else -1,'H',i,i,())for i in range(9)])
add('hole side',[(1 if sum(v==1 for v in pos[i])==1 else -1,'H',i,i,())for i in range(9)if i!=4])
# opposite-edge spectator H_k+H_l on square edges
for op in ('K','X'):
 T=[]
 for x in range(2):
  for y in range(2):
   a=3*x+y;b=a+3;c=a+1;d=b+1
   for e,f in (((a,b),(c,d)),((c,d),(a,b)),((a,c),(b,d)),((b,d),(a,c))):
    for k in f:T.append((1 if 4 in e else -1,op,*sorted(e),(k,)))
 add(op+' opposite_edge',T)
# generic translated conditional hopping: all D4 symmetrical placement differences for each shape
def d4(q):
 x,y=q
 return [(x,y),(x,2-y),(2-x,y),(2-x,2-y),(y,x),(y,2-x),(2-y,x),(2-y,2-x)]
def rot_key(i,j,k,translate):
 out=[]
 for p,q,r in zip(d4(pos[i]),d4(pos[j]),d4(pos[k])):
  if translate:
   a=min(p[0],q[0],r[0]);b=min(p[1],q[1],r[1]);p,q,r=[(x-a,y-b)for x,y in(p,q,r)]
  out.append((*sorted((p,q)),r))
 return min(out)
D={}
for i,j in pairs:
 if dist(i,j)!=(0,1):continue
 for k in range(9):
  if k in(i,j):continue
  D.setdefault(rot_key(i,j,k,True),{}).setdefault(rot_key(i,j,k,False),[]).append((i,j,k))
for no,(d,orbits) in enumerate(sorted(D.items())):
 v=list(orbits.values())
 # skip square-neighbor shape duplicate with opposite edge
 if len(v)<2:continue
 for ix in range(1,len(v)):
  if no==0:pass
  g=np.gcd(len(v[0]),len(v[ix]))
  for op in ('K','X'):
   add(f'{op} H_shape{no}_{ix}',[(len(v[ix])//g,op,i,j,(k,))for i,j,k in v[0]]+[(-len(v[0])//g,op,i,j,(k,))for i,j,k in v[ix]])
def build(h,active=tuple(range(9))):
 N=len(active);ne=N-h;u=(ne+1)//2
 mask=lambda x:sum(1<<i for i in x)
 b=[(o,mask(a))for s in combinations(active,ne)for o in [mask(s)]for a in combinations(s,u)]
 idx={t:i for i,t in enumerate(b)}
 occ,up=np.array(b,dtype=np.int64).T
 hole=np.array([1-((occ>>i)&1)for i in range(9)])
 spin=np.array([2*((up>>i)&1)-((occ>>i)&1)for i in range(9)])
 pop=np.array([i.bit_count()for i in range(512)])
 ar=np.arange(len(b));out=[]
 def matrix(T):
  rr=[];cc=[];vv=[]
  def put(r,c,v):
   v=np.broadcast_to(v,r.shape);m=v!=0
   rr.extend(r[m]);cc.extend(c[m]);vv.extend(v[m])
  for g,op,i,j,extra in T:
   if any(k not in active for k in (i,j,*extra)):continue
   fac=np.full(len(b),g,np.int64)
   for k in extra:fac*=hole[k]
   if op=='H':put(ar,ar,fac*hole[i])
   elif op=='HH':put(ar,ar,fac*hole[i]*hole[j])
   elif op=='X':
    v=(spin[i]*spin[j]-(1-hole[i])*(1-hole[j]))
    put(ar,ar,fac*v)
    m=spin[i]*spin[j]==-1;dest=np.array([idx[(int(o),int(a)^((1<<i)|(1<<j)))]for o,a in zip(occ[m],up[m])],dtype=np.int64)
    put(dest,ar[m],2*fac[m])
   else:
    m=hole[i]!=hole[j];mm=(1<<i)|(1<<j);bt=((1<<j)-1)^((1<<(i+1))-1)
    dest=np.array([idx[(int(o)^mm,int(a)^mm if a&mm else int(a))]for o,a in zip(occ[m],up[m])],dtype=np.int64)
    put(dest,ar[m],-(-1)**pop[occ[m]&bt]*fac[m])
  A=coo_matrix((np.array(vv,dtype=np.int64),(np.array(rr,dtype=np.int64),np.array(cc,dtype=np.int64))),shape=(len(b),len(b))).tocsr()
  A.eliminate_zeros();assert (A-A.T).nnz==0
  return A
 K=matrix([t for t in base if t[1]=='K']);X=matrix([t for t in base if t[1]=='X'])
 return K,X,[matrix(T) for T in G]

from fractions import Fraction as F
from collections import Counter
from itertools import product
from scipy.sparse import eye
from math import floor
if not __debug__:raise RuntimeError('normal assertions required')
P=json.loads("[{\"Lx\":4,\"Ly\":8,\"J\":\"2/5\",\"q\":100000,\"mu\":-112116,\"weights\":{\"K0\":40827,\"X0\":8445,\"HH0\":78152,\"K1\":4954,\"X1\":-1063,\"HH1\":-31157,\"K2\":914,\"X2\":-782,\"HH2\":-27150,\"hole center\":26683,\"hole side\":28943,\"K opposite_edge\":13421,\"X opposite_edge\":-5338,\"K H_shape0_1\":-13066,\"X H_shape0_1\":36,\"K H_shape1_1\":-17313,\"X H_shape1_1\":2193,\"K H_shape1_2\":31265,\"X H_shape1_2\":-3827,\"K H_shape1_3\":-40288,\"X H_shape1_3\":4556,\"K H_shape2_1\":-3100,\"X H_shape2_1\":-5000,\"K H_shape3_1\":-7332,\"X H_shape3_1\":-1079,\"clipH0\":-46055,\"clipH1\":3603,\"clipH2\":51121,\"clipH3\":-8445,\"clipH4\":-72185,\"clipK0\":-6377,\"clipX0\":-778,\"clipHH0\":0,\"clipK1\":-23265,\"clipX1\":-759,\"clipHH1\":33691},\"cut\":{\"(1, 1)\":-100,\"(1, 2)\":-100,\"(1, 3)\":-323,\"(2, 2)\":-180105,\"(2, 3)\":-240730,\"(3, 3)\":-326685},\"PSD\":[{\"shape\":[1,1],\"h\":0,\"dim\":1,\"levels\":[{\"scale\":1,\"rowmax\":0,\"buffer\":0,\"margin\":100}],\"margin\":100},{\"shape\":[1,1],\"h\":1,\"dim\":1,\"levels\":[{\"scale\":1,\"rowmax\":0,\"buffer\":0,\"margin\":16740}],\"margin\":16740},{\"shape\":[1,2],\"h\":0,\"dim\":2,\"levels\":[{\"scale\":1,\"rowmax\":0,\"buffer\":0,\"margin\":100}],\"margin\":100},{\"shape\":[1,2],\"h\":1,\"dim\":2,\"levels\":[{\"scale\":16384,\"rowmax\":25646861018529,\"buffer\":10,\"margin\":2682054326}],\"margin\":2682054326},{\"shape\":[1,2],\"h\":2,\"dim\":1,\"levels\":[{\"scale\":1,\"rowmax\":0,\"buffer\":0,\"margin\":54966}],\"margin\":54966},{\"shape\":[1,3],\"h\":0,\"dim\":3,\"levels\":[{\"scale\":1,\"rowmax\":0,\"buffer\":0,\"margin\":27}],\"margin\":27},{\"shape\":[1,3],\"h\":1,\"dim\":6,\"levels\":[{\"scale\":16384,\"rowmax\":6480839843450,\"buffer\":10,\"margin\":2678404213}],\"margin\":2678404213},{\"shape\":[1,3],\"h\":2,\"dim\":3,\"levels\":[{\"scale\":16384,\"rowmax\":6785780132209,\"buffer\":10,\"margin\":2683116530}],\"margin\":2683116530},{\"shape\":[1,3],\"h\":3,\"dim\":1,\"levels\":[{\"scale\":1,\"rowmax\":0,\"buffer\":0,\"margin\":839}],\"margin\":839},{\"shape\":[2,2],\"h\":0,\"dim\":6,\"levels\":[{\"scale\":16384,\"rowmax\":32237219818227,\"buffer\":10,\"margin\":2674995634}],\"margin\":2674995634},{\"shape\":[2,2],\"h\":1,\"dim\":12,\"levels\":[{\"scale\":16384,\"rowmax\":139483894708900,\"buffer\":10,\"margin\":2631416481}],\"margin\":2631416481},{\"shape\":[2,2],\"h\":2,\"dim\":12,\"levels\":[{\"scale\":16384,\"rowmax\":215534615583690,\"buffer\":10,\"margin\":2636964708}],\"margin\":2636964708},{\"shape\":[2,2],\"h\":3,\"dim\":4,\"levels\":[{\"scale\":16384,\"rowmax\":311188369243024,\"buffer\":10,\"margin\":2657437103}],\"margin\":2657437103},{\"shape\":[2,2],\"h\":4,\"dim\":1,\"levels\":[{\"scale\":1,\"rowmax\":0,\"buffer\":0,\"margin\":1055331}],\"margin\":1055331},{\"shape\":[2,3],\"h\":0,\"dim\":20,\"levels\":[{\"scale\":16384,\"rowmax\":48511656830961,\"buffer\":10,\"margin\":2653734383}],\"margin\":2653734383},{\"shape\":[2,3],\"h\":1,\"dim\":60,\"levels\":[{\"scale\":16384,\"rowmax\":150028035053373,\"buffer\":10,\"margin\":2514578219}],\"margin\":2514578219},{\"shape\":[2,3],\"h\":2,\"dim\":90,\"levels\":[{\"scale\":16384,\"rowmax\":228656285851832,\"buffer\":10,\"margin\":2372564612}],\"margin\":2372564612},{\"shape\":[2,3],\"h\":3,\"dim\":60,\"levels\":[{\"scale\":16384,\"rowmax\":314472683803795,\"buffer\":10,\"margin\":2463936093}],\"margin\":2463936093},{\"shape\":[2,3],\"h\":4,\"dim\":30,\"levels\":[{\"scale\":16384,\"rowmax\":410475388055417,\"buffer\":10,\"margin\":2539278048}],\"margin\":2539278048},{\"shape\":[2,3],\"h\":5,\"dim\":6,\"levels\":[{\"scale\":16384,\"rowmax\":377342411214134,\"buffer\":10,\"margin\":2648356777}],\"margin\":2648356777},{\"shape\":[2,3],\"h\":6,\"dim\":1,\"levels\":[{\"scale\":1,\"rowmax\":0,\"buffer\":0,\"margin\":1256704}],\"margin\":1256704},{\"shape\":[3,3],\"h\":0,\"dim\":126,\"levels\":[{\"scale\":16384,\"rowmax\":80035380935428,\"buffer\":10,\"margin\":2436240112}],\"margin\":2436240112},{\"shape\":[3,3],\"h\":1,\"dim\":630,\"levels\":[{\"scale\":16384,\"rowmax\":128491742367663,\"buffer\":10,\"margin\":1010257344}],\"margin\":1010257344},{\"shape\":[3,3],\"h\":2,\"dim\":1260,\"levels\":[{\"scale\":16384,\"rowmax\":221753732570422,\"buffer\":10,\"margin\":-824958346},{\"scale\":1024,\"rowmax\":2483020759209557,\"buffer\":333385792,\"margin\":349564676599113}],\"margin\":349564676599113},{\"shape\":[3,3],\"h\":3,\"dim\":1680,\"levels\":[{\"scale\":16384,\"rowmax\":323338298394339,\"buffer\":10,\"margin\":-3015884440},{\"scale\":1024,\"rowmax\":2488083312517695,\"buffer\":332838821,\"margin\":348985770497801}],\"margin\":348985770497801},{\"shape\":[3,3],\"h\":4,\"dim\":1260,\"levels\":[{\"scale\":16384,\"rowmax\":427119215794941,\"buffer\":10,\"margin\":-2235337860},{\"scale\":1024,\"rowmax\":2488783310144819,\"buffer\":332482469,\"margin\":348617072328598}],\"margin\":348617072328598},{\"shape\":[3,3],\"h\":5,\"dim\":756,\"levels\":[{\"scale\":16384,\"rowmax\":545476159261384,\"buffer\":10,\"margin\":-573006125},{\"scale\":1024,\"rowmax\":2488942381916711,\"buffer\":332965585,\"margin\":349129988081679}],\"margin\":349129988081679},{\"shape\":[3,3],\"h\":6,\"dim\":252,\"levels\":[{\"scale\":16384,\"rowmax\":505114213041457,\"buffer\":10,\"margin\":1554966271}],\"margin\":1554966271},{\"shape\":[3,3],\"h\":7,\"dim\":72,\"levels\":[{\"scale\":16384,\"rowmax\":464752244171989,\"buffer\":10,\"margin\":2357336381}],\"margin\":2357336381},{\"shape\":[3,3],\"h\":8,\"dim\":9,\"levels\":[{\"scale\":16384,\"rowmax\":410653906498768,\"buffer\":10,\"margin\":2641960698}],\"margin\":2641960698},{\"shape\":[3,3],\"h\":9,\"dim\":1,\"levels\":[{\"scale\":1,\"rowmax\":0,\"buffer\":0,\"margin\":1328283}],\"margin\":1328283}],\"L\":\"-261143/400000\",\"Ltotal\":\"-261143/12500\",\"extra\":[[\"clipH0\",{\"(1, 1)\":[[4,\"H\",0,0,[]]],\"(1, 2)\":[[-1,\"H\",0,0,[]],[-1,\"H\",1,1,[]]],\"(1, 3)\":[[-1,\"H\",0,0,[]],[-1,\"H\",2,2,[]],[2,\"H\",1,1,[]]],\"(2, 2)\":[],\"(2, 3)\":[],\"(3, 3)\":[]}],[\"clipH1\",{\"(1, 1)\":[],\"(1, 2)\":[[2,\"H\",0,0,[]],[2,\"H\",1,1,[]]],\"(1, 3)\":[],\"(2, 2)\":[[-2,\"H\",0,0,[]],[-2,\"H\",1,1,[]],[-2,\"H\",3,3,[]],[-2,\"H\",4,4,[]]],\"(2, 3)\":[[-1,\"H\",0,0,[]],[-1,\"H\",2,2,[]],[-1,\"H\",3,3,[]],[-1,\"H\",5,5,[]],[2,\"H\",1,1,[]],[2,\"H\",4,4,[]]],\"(3, 3)\":[]}],[\"clipH2\",{\"(1, 1)\":[],\"(1, 2)\":[],\"(1, 3)\":[],\"(2, 2)\":[[1,\"H\",0,0,[]],[1,\"H\",1,1,[]],[1,\"H\",3,3,[]],[1,\"H\",4,4,[]]],\"(2, 3)\":[[-1,\"H\",0,0,[]],[-1,\"H\",2,2,[]],[-1,\"H\",3,3,[]],[-1,\"H\",5,5,[]]],\"(3, 3)\":[[1,\"H\",0,0,[]],[1,\"H\",2,2,[]],[1,\"H\",6,6,[]],[1,\"H\",8,8,[]]]}],[\"clipH3\",{\"(1, 1)\":[],\"(1, 2)\":[],\"(1, 3)\":[[2,\"H\",0,0,[]],[2,\"H\",2,2,[]]],\"(2, 2)\":[[2,\"H\",0,0,[]],[2,\"H\",1,1,[]],[2,\"H\",3,3,[]],[2,\"H\",4,4,[]]],\"(2, 3)\":[[-3,\"H\",0,0,[]],[-3,\"H\",2,2,[]],[-3,\"H\",3,3,[]],[-3,\"H\",5,5,[]]],\"(3, 3)\":[[2,\"H\",1,1,[]],[2,\"H\",3,3,[]],[2,\"H\",5,5,[]],[2,\"H\",7,7,[]]]}],[\"clipH4\",{\"(1, 1)\":[[-2,\"H\",0,0,[]]],\"(1, 2)\":[[1,\"H\",0,0,[]],[1,\"H\",1,1,[]]],\"(1, 3)\":[[1,\"H\",0,0,[]],[1,\"H\",2,2,[]]],\"(2, 2)\":[],\"(2, 3)\":[[-1,\"H\",0,0,[]],[-1,\"H\",2,2,[]],[-1,\"H\",3,3,[]],[-1,\"H\",5,5,[]]],\"(3, 3)\":[[2,\"H\",4,4,[]]]}],[\"clipK0\",{\"(1, 1)\":[],\"(1, 2)\":[[2,\"K\",0,1,[]]],\"(1, 3)\":[],\"(2, 2)\":[[-1,\"K\",0,1,[]],[-1,\"K\",0,3,[]],[-1,\"K\",1,4,[]],[-1,\"K\",3,4,[]]],\"(2, 3)\":[[-1,\"K\",0,3,[]],[-1,\"K\",2,5,[]],[2,\"K\",1,4,[]]],\"(3, 3)\":[]}],[\"clipX0\",{\"(1, 1)\":[],\"(1, 2)\":[[2,\"X\",0,1,[]]],\"(1, 3)\":[],\"(2, 2)\":[[-1,\"X\",0,1,[]],[-1,\"X\",0,3,[]],[-1,\"X\",1,4,[]],[-1,\"X\",3,4,[]]],\"(2, 3)\":[[-1,\"X\",0,3,[]],[-1,\"X\",2,5,[]],[2,\"X\",1,4,[]]],\"(3, 3)\":[]}],[\"clipHH0\",{\"(1, 1)\":[],\"(1, 2)\":[[2,\"HH\",0,1,[]]],\"(1, 3)\":[],\"(2, 2)\":[[-1,\"HH\",0,1,[]],[-1,\"HH\",0,3,[]],[-1,\"HH\",1,4,[]],[-1,\"HH\",3,4,[]]],\"(2, 3)\":[[-1,\"HH\",0,3,[]],[-1,\"HH\",2,5,[]],[2,\"HH\",1,4,[]]],\"(3, 3)\":[]}],[\"clipK1\",{\"(1, 1)\":[],\"(1, 2)\":[],\"(1, 3)\":[[2,\"K\",0,1,[]],[2,\"K\",1,2,[]]],\"(2, 2)\":[],\"(2, 3)\":[[-1,\"K\",0,1,[]],[-1,\"K\",1,2,[]],[-1,\"K\",3,4,[]],[-1,\"K\",4,5,[]]],\"(3, 3)\":[[-1,\"K\",0,1,[]],[-1,\"K\",0,3,[]],[-1,\"K\",1,2,[]],[-1,\"K\",2,5,[]],[-1,\"K\",3,6,[]],[-1,\"K\",5,8,[]],[-1,\"K\",6,7,[]],[-1,\"K\",7,8,[]],[2,\"K\",1,4,[]],[2,\"K\",3,4,[]],[2,\"K\",4,5,[]],[2,\"K\",4,7,[]]]}],[\"clipX1\",{\"(1, 1)\":[],\"(1, 2)\":[],\"(1, 3)\":[[2,\"X\",0,1,[]],[2,\"X\",1,2,[]]],\"(2, 2)\":[],\"(2, 3)\":[[-1,\"X\",0,1,[]],[-1,\"X\",1,2,[]],[-1,\"X\",3,4,[]],[-1,\"X\",4,5,[]]],\"(3, 3)\":[[-1,\"X\",0,1,[]],[-1,\"X\",0,3,[]],[-1,\"X\",1,2,[]],[-1,\"X\",2,5,[]],[-1,\"X\",3,6,[]],[-1,\"X\",5,8,[]],[-1,\"X\",6,7,[]],[-1,\"X\",7,8,[]],[2,\"X\",1,4,[]],[2,\"X\",3,4,[]],[2,\"X\",4,5,[]],[2,\"X\",4,7,[]]]}],[\"clipHH1\",{\"(1, 1)\":[],\"(1, 2)\":[],\"(1, 3)\":[[2,\"HH\",0,1,[]],[2,\"HH\",1,2,[]]],\"(2, 2)\":[],\"(2, 3)\":[[-1,\"HH\",0,1,[]],[-1,\"HH\",1,2,[]],[-1,\"HH\",3,4,[]],[-1,\"HH\",4,5,[]]],\"(3, 3)\":[[-1,\"HH\",0,1,[]],[-1,\"HH\",0,3,[]],[-1,\"HH\",1,2,[]],[-1,\"HH\",2,5,[]],[-1,\"HH\",3,6,[]],[-1,\"HH\",5,8,[]],[-1,\"HH\",6,7,[]],[-1,\"HH\",7,8,[]],[2,\"HH\",1,4,[]],[2,\"HH\",3,4,[]],[2,\"HH\",4,5,[]],[2,\"HH\",4,7,[]]]}]]},{\"Lx\":6,\"Ly\":8,\"J\":\"2/5\",\"q\":100000,\"mu\":-113389,\"weights\":{\"K0\":36488,\"X0\":8596,\"HH0\":95994,\"K1\":7742,\"X1\":-1336,\"HH1\":-20778,\"K2\":4516,\"X2\":-1585,\"HH2\":-21069,\"hole center\":23723,\"hole side\":29956,\"K opposite_edge\":2727,\"X opposite_edge\":-5727,\"K H_shape0_1\":-20462,\"X H_shape0_1\":-1416,\"K H_shape1_1\":-27550,\"X H_shape1_1\":2657,\"K H_shape1_2\":26722,\"X H_shape1_2\":-2668,\"K H_shape1_3\":-35288,\"X H_shape1_3\":4249,\"K H_shape2_1\":-5042,\"X H_shape2_1\":-5836,\"K H_shape3_1\":-1835,\"X H_shape3_1\":-640,\"clipH0\":-36245,\"clipH1\":2302,\"clipH2\":-8226,\"clipH3\":-27823,\"clipK0\":-1408,\"clipX0\":-703,\"clipHH0\":0,\"clipK1\":-18827,\"clipX1\":-702,\"clipHH1\":29552},\"cut\":{\"(1, 1)\":-100,\"(1, 2)\":-100,\"(1, 3)\":-102,\"(2, 2)\":-180107,\"(2, 3)\":-240806,\"(3, 3)\":-323693},\"PSD\":[{\"shape\":[1,1],\"h\":0,\"dim\":1,\"levels\":[{\"scale\":1,\"rowmax\":0,\"buffer\":0,\"margin\":100}],\"margin\":100},{\"shape\":[1,1],\"h\":1,\"dim\":1,\"levels\":[{\"scale\":1,\"rowmax\":0,\"buffer\":0,\"margin\":26122}],\"margin\":26122},{\"shape\":[1,2],\"h\":0,\"dim\":2,\"levels\":[{\"scale\":1,\"rowmax\":0,\"buffer\":0,\"margin\":100}],\"margin\":100},{\"shape\":[1,2],\"h\":1,\"dim\":2,\"levels\":[{\"scale\":16384,\"rowmax\":28162901038129,\"buffer\":10,\"margin\":2681736895}],\"margin\":2681736895},{\"shape\":[1,2],\"h\":2,\"dim\":1,\"levels\":[{\"scale\":1,\"rowmax\":0,\"buffer\":0,\"margin\":53844}],\"margin\":53844},{\"shape\":[1,3],\"h\":0,\"dim\":3,\"levels\":[{\"scale\":1,\"rowmax\":0,\"buffer\":0,\"margin\":102}],\"margin\":102},{\"shape\":[1,3],\"h\":1,\"dim\":6,\"levels\":[{\"scale\":16384,\"rowmax\":13527540101352,\"buffer\":10,\"margin\":2674562052}],\"margin\":2674562052},{\"shape\":[1,3],\"h\":2,\"dim\":3,\"levels\":[{\"scale\":1,\"rowmax\":0,\"buffer\":0,\"margin\":15955}],\"margin\":15955},{\"shape\":[1,3],\"h\":3,\"dim\":1,\"levels\":[{\"scale\":1,\"rowmax\":0,\"buffer\":0,\"margin\":99}],\"margin\":99},{\"shape\":[2,2],\"h\":0,\"dim\":6,\"levels\":[{\"scale\":16384,\"rowmax\":32237222359134,\"buffer\":10,\"margin\":2674531241}],\"margin\":2674531241},{\"shape\":[2,2],\"h\":1,\"dim\":12,\"levels\":[{\"scale\":16384,\"rowmax\":132462973673536,\"buffer\":10,\"margin\":2652805159}],\"margin\":2652805159},{\"shape\":[2,2],\"h\":2,\"dim\":12,\"levels\":[{\"scale\":1,\"rowmax\":0,\"buffer\":0,\"margin\":9615}],\"margin\":9615},{\"shape\":[2,2],\"h\":3,\"dim\":4,\"levels\":[{\"scale\":16384,\"rowmax\":321297092756644,\"buffer\":10,\"margin\":2665087751}],\"margin\":2665087751},{\"shape\":[2,2],\"h\":4,\"dim\":1,\"levels\":[{\"scale\":1,\"rowmax\":0,\"buffer\":0,\"margin\":1067098}],\"margin\":1067098},{\"shape\":[2,3],\"h\":0,\"dim\":20,\"levels\":[{\"scale\":16384,\"rowmax\":48532057346988,\"buffer\":10,\"margin\":2654290580}],\"margin\":2654290580},{\"shape\":[2,3],\"h\":1,\"dim\":60,\"levels\":[{\"scale\":16384,\"rowmax\":142909406984485,\"buffer\":10,\"margin\":2520016815}],\"margin\":2520016815},{\"shape\":[2,3],\"h\":2,\"dim\":90,\"levels\":[{\"scale\":16384,\"rowmax\":232517727351995,\"buffer\":10,\"margin\":2395317973}],\"margin\":2395317973},{\"shape\":[2,3],\"h\":3,\"dim\":60,\"levels\":[{\"scale\":16384,\"rowmax\":323969667669261,\"buffer\":10,\"margin\":2448865262}],\"margin\":2448865262},{\"shape\":[2,3],\"h\":4,\"dim\":30,\"levels\":[{\"scale\":16384,\"rowmax\":425003381696253,\"buffer\":10,\"margin\":2551295363}],\"margin\":2551295363},{\"shape\":[2,3],\"h\":5,\"dim\":6,\"levels\":[{\"scale\":16384,\"rowmax\":384192889503921,\"buffer\":10,\"margin\":2648723554}],\"margin\":2648723554},{\"shape\":[2,3],\"h\":6,\"dim\":1,\"levels\":[{\"scale\":1,\"rowmax\":0,\"buffer\":0,\"margin\":1261310}],\"margin\":1261310},{\"shape\":[3,3],\"h\":0,\"dim\":126,\"levels\":[{\"scale\":16384,\"rowmax\":80711836698613,\"buffer\":10,\"margin\":2446603860}],\"margin\":2446603860},{\"shape\":[3,3],\"h\":1,\"dim\":630,\"levels\":[{\"scale\":16384,\"rowmax\":129701573907526,\"buffer\":10,\"margin\":1015756454}],\"margin\":1015756454},{\"shape\":[3,3],\"h\":2,\"dim\":1260,\"levels\":[{\"scale\":16384,\"rowmax\":234468167241612,\"buffer\":10,\"margin\":-882864011},{\"scale\":1024,\"rowmax\":2486011911077821,\"buffer\":333102581,\"margin\":349267908942749}],\"margin\":349267908942749},{\"shape\":[3,3],\"h\":3,\"dim\":1680,\"levels\":[{\"scale\":16384,\"rowmax\":339899970711301,\"buffer\":10,\"margin\":-3169735727},{\"scale\":1024,\"rowmax\":2487784158675481,\"buffer\":333139733,\"margin\":349301304522342}],\"margin\":349301304522342},{\"shape\":[3,3],\"h\":4,\"dim\":1260,\"levels\":[{\"scale\":16384,\"rowmax\":447853427092469,\"buffer\":10,\"margin\":-2387832384},{\"scale\":1024,\"rowmax\":2489659921829926,\"buffer\":332768948,\"margin\":348917401720636}],\"margin\":348917401720636},{\"shape\":[3,3],\"h\":5,\"dim\":756,\"levels\":[{\"scale\":16384,\"rowmax\":567118243865393,\"buffer\":10,\"margin\":-570093154},{\"scale\":1024,\"rowmax\":2489915020319031,\"buffer\":332458905,\"margin\":348598749422879}],\"margin\":348598749422879},{\"shape\":[3,3],\"h\":6,\"dim\":252,\"levels\":[{\"scale\":16384,\"rowmax\":520350059637613,\"buffer\":10,\"margin\":1503706882}],\"margin\":1503706882},{\"shape\":[3,3],\"h\":7,\"dim\":72,\"levels\":[{\"scale\":16384,\"rowmax\":473581901527472,\"buffer\":10,\"margin\":2269372390}],\"margin\":2269372390},{\"shape\":[3,3],\"h\":8,\"dim\":9,\"levels\":[{\"scale\":16384,\"rowmax\":417204279860152,\"buffer\":10,\"margin\":2635857190}],\"margin\":2635857190},{\"shape\":[3,3],\"h\":9,\"dim\":1,\"levels\":[{\"scale\":1,\"rowmax\":0,\"buffer\":0,\"margin\":1344194}],\"margin\":1344194}],\"L\":\"-3238571/4800000\",\"Ltotal\":\"-3238571/100000\",\"extra\":[[\"clipH0\",{\"(1, 1)\":[[4,\"H\",0,0,[]]],\"(1, 2)\":[[-1,\"H\",0,0,[]],[-1,\"H\",1,1,[]]],\"(1, 3)\":[[-1,\"H\",0,0,[]],[-1,\"H\",2,2,[]],[2,\"H\",1,1,[]]],\"(2, 2)\":[],\"(2, 3)\":[],\"(3, 3)\":[]}],[\"clipH1\",{\"(1, 1)\":[],\"(1, 2)\":[[2,\"H\",0,0,[]],[2,\"H\",1,1,[]]],\"(1, 3)\":[],\"(2, 2)\":[[-2,\"H\",0,0,[]],[-2,\"H\",1,1,[]],[-2,\"H\",3,3,[]],[-2,\"H\",4,4,[]]],\"(2, 3)\":[[-1,\"H\",0,0,[]],[-1,\"H\",2,2,[]],[-1,\"H\",3,3,[]],[-1,\"H\",5,5,[]],[2,\"H\",1,1,[]],[2,\"H\",4,4,[]]],\"(3, 3)\":[]}],[\"clipH2\",{\"(1, 1)\":[],\"(1, 2)\":[],\"(1, 3)\":[[2,\"H\",0,0,[]],[2,\"H\",2,2,[]]],\"(2, 2)\":[],\"(2, 3)\":[[-1,\"H\",0,0,[]],[-1,\"H\",2,2,[]],[-1,\"H\",3,3,[]],[-1,\"H\",5,5,[]]],\"(3, 3)\":[[-2,\"H\",0,0,[]],[-2,\"H\",2,2,[]],[-2,\"H\",6,6,[]],[-2,\"H\",8,8,[]],[2,\"H\",1,1,[]],[2,\"H\",3,3,[]],[2,\"H\",5,5,[]],[2,\"H\",7,7,[]]]}],[\"clipH3\",{\"(1, 1)\":[[-4,\"H\",0,0,[]]],\"(1, 2)\":[[2,\"H\",0,0,[]],[2,\"H\",1,1,[]]],\"(1, 3)\":[[2,\"H\",0,0,[]],[2,\"H\",2,2,[]]],\"(2, 2)\":[[-1,\"H\",0,0,[]],[-1,\"H\",1,1,[]],[-1,\"H\",3,3,[]],[-1,\"H\",4,4,[]]],\"(2, 3)\":[[-1,\"H\",0,0,[]],[-1,\"H\",2,2,[]],[-1,\"H\",3,3,[]],[-1,\"H\",5,5,[]]],\"(3, 3)\":[[-1,\"H\",0,0,[]],[-1,\"H\",2,2,[]],[-1,\"H\",6,6,[]],[-1,\"H\",8,8,[]],[4,\"H\",4,4,[]]]}],[\"clipK0\",{\"(1, 1)\":[],\"(1, 2)\":[[2,\"K\",0,1,[]]],\"(1, 3)\":[],\"(2, 2)\":[[-1,\"K\",0,1,[]],[-1,\"K\",0,3,[]],[-1,\"K\",1,4,[]],[-1,\"K\",3,4,[]]],\"(2, 3)\":[[-1,\"K\",0,3,[]],[-1,\"K\",2,5,[]],[2,\"K\",1,4,[]]],\"(3, 3)\":[]}],[\"clipX0\",{\"(1, 1)\":[],\"(1, 2)\":[[2,\"X\",0,1,[]]],\"(1, 3)\":[],\"(2, 2)\":[[-1,\"X\",0,1,[]],[-1,\"X\",0,3,[]],[-1,\"X\",1,4,[]],[-1,\"X\",3,4,[]]],\"(2, 3)\":[[-1,\"X\",0,3,[]],[-1,\"X\",2,5,[]],[2,\"X\",1,4,[]]],\"(3, 3)\":[]}],[\"clipHH0\",{\"(1, 1)\":[],\"(1, 2)\":[[2,\"HH\",0,1,[]]],\"(1, 3)\":[],\"(2, 2)\":[[-1,\"HH\",0,1,[]],[-1,\"HH\",0,3,[]],[-1,\"HH\",1,4,[]],[-1,\"HH\",3,4,[]]],\"(2, 3)\":[[-1,\"HH\",0,3,[]],[-1,\"HH\",2,5,[]],[2,\"HH\",1,4,[]]],\"(3, 3)\":[]}],[\"clipK1\",{\"(1, 1)\":[],\"(1, 2)\":[],\"(1, 3)\":[[2,\"K\",0,1,[]],[2,\"K\",1,2,[]]],\"(2, 2)\":[],\"(2, 3)\":[[-1,\"K\",0,1,[]],[-1,\"K\",1,2,[]],[-1,\"K\",3,4,[]],[-1,\"K\",4,5,[]]],\"(3, 3)\":[[-1,\"K\",0,1,[]],[-1,\"K\",0,3,[]],[-1,\"K\",1,2,[]],[-1,\"K\",2,5,[]],[-1,\"K\",3,6,[]],[-1,\"K\",5,8,[]],[-1,\"K\",6,7,[]],[-1,\"K\",7,8,[]],[2,\"K\",1,4,[]],[2,\"K\",3,4,[]],[2,\"K\",4,5,[]],[2,\"K\",4,7,[]]]}],[\"clipX1\",{\"(1, 1)\":[],\"(1, 2)\":[],\"(1, 3)\":[[2,\"X\",0,1,[]],[2,\"X\",1,2,[]]],\"(2, 2)\":[],\"(2, 3)\":[[-1,\"X\",0,1,[]],[-1,\"X\",1,2,[]],[-1,\"X\",3,4,[]],[-1,\"X\",4,5,[]]],\"(3, 3)\":[[-1,\"X\",0,1,[]],[-1,\"X\",0,3,[]],[-1,\"X\",1,2,[]],[-1,\"X\",2,5,[]],[-1,\"X\",3,6,[]],[-1,\"X\",5,8,[]],[-1,\"X\",6,7,[]],[-1,\"X\",7,8,[]],[2,\"X\",1,4,[]],[2,\"X\",3,4,[]],[2,\"X\",4,5,[]],[2,\"X\",4,7,[]]]}],[\"clipHH1\",{\"(1, 1)\":[],\"(1, 2)\":[],\"(1, 3)\":[[2,\"HH\",0,1,[]],[2,\"HH\",1,2,[]]],\"(2, 2)\":[],\"(2, 3)\":[[-1,\"HH\",0,1,[]],[-1,\"HH\",1,2,[]],[-1,\"HH\",3,4,[]],[-1,\"HH\",4,5,[]]],\"(3, 3)\":[[-1,\"HH\",0,1,[]],[-1,\"HH\",0,3,[]],[-1,\"HH\",1,2,[]],[-1,\"HH\",2,5,[]],[-1,\"HH\",3,6,[]],[-1,\"HH\",5,8,[]],[-1,\"HH\",6,7,[]],[-1,\"HH\",7,8,[]],[2,\"HH\",1,4,[]],[2,\"HH\",3,4,[]],[2,\"HH\",4,5,[]],[2,\"HH\",4,7,[]]]}]]},{\"Lx\":4,\"Ly\":4,\"J\":\"2/5\",\"q\":100000,\"mu\":-100684,\"weights\":{\"K0\":36818,\"X0\":8140,\"HH0\":73360,\"K1\":-5630,\"X1\":-2727,\"HH1\":-33574,\"K2\":-5104,\"X2\":-2671,\"HH2\":-12844,\"hole center\":29925,\"hole side\":11406,\"K opposite_edge\":-25508,\"X opposite_edge\":-7147,\"K H_shape0_1\":13054,\"X H_shape0_1\":5023,\"K H_shape1_1\":-34796,\"X H_shape1_1\":-2399,\"K H_shape1_2\":27147,\"X H_shape1_2\":-7470,\"K H_shape1_3\":-14724,\"X H_shape1_3\":5415,\"K H_shape2_1\":-9529,\"X H_shape2_1\":-1425,\"K H_shape3_1\":1586,\"X H_shape3_1\":-1941,\"clipH0\":-5207,\"clipH1\":-39551,\"clipH2\":2747,\"clipH3\":-62384,\"clipH4\":104403,\"clipH5\":-13674,\"clipH6\":-19749,\"clipK0\":3912,\"clipX0\":4330,\"clipHH0\":35187,\"clipK1\":-47095,\"clipX1\":-1855,\"clipHH1\":33930,\"clipK2\":36795,\"clipX2\":2577,\"clipHH2\":-11047,\"clipK3\":-30850,\"clipX3\":-1859,\"clipHH3\":15652},\"cut\":{\"(1, 1)\":-101,\"(1, 2)\":-117,\"(1, 3)\":-143,\"(2, 2)\":-139293,\"(2, 3)\":-245201,\"(3, 3)\":-358433},\"PSD\":[{\"shape\":[1,1],\"h\":0,\"dim\":1,\"levels\":[{\"scale\":1,\"rowmax\":0,\"buffer\":0,\"margin\":101}],\"margin\":101},{\"shape\":[1,1],\"h\":1,\"dim\":1,\"levels\":[{\"scale\":1,\"rowmax\":0,\"buffer\":0,\"margin\":101}],\"margin\":101},{\"shape\":[1,2],\"h\":0,\"dim\":2,\"levels\":[{\"scale\":1,\"rowmax\":0,\"buffer\":0,\"margin\":97}],\"margin\":97},{\"shape\":[1,2],\"h\":1,\"dim\":2,\"levels\":[{\"scale\":16384,\"rowmax\":8381360823364,\"buffer\":10,\"margin\":2683217056}],\"margin\":2683217056},{\"shape\":[1,2],\"h\":2,\"dim\":1,\"levels\":[{\"scale\":1,\"rowmax\":0,\"buffer\":0,\"margin\":107}],\"margin\":107},{\"shape\":[1,3],\"h\":0,\"dim\":3,\"levels\":[{\"scale\":1,\"rowmax\":0,\"buffer\":0,\"margin\":135}],\"margin\":135},{\"shape\":[1,3],\"h\":1,\"dim\":6,\"levels\":[{\"scale\":16384,\"rowmax\":12908794828761,\"buffer\":10,\"margin\":2679177943}],\"margin\":2679177943},{\"shape\":[1,3],\"h\":2,\"dim\":3,\"levels\":[{\"scale\":16384,\"rowmax\":25657326742769,\"buffer\":10,\"margin\":2680361796}],\"margin\":2680361796},{\"shape\":[1,3],\"h\":3,\"dim\":1,\"levels\":[{\"scale\":1,\"rowmax\":0,\"buffer\":0,\"margin\":22789}],\"margin\":22789},{\"shape\":[2,2],\"h\":0,\"dim\":6,\"levels\":[{\"scale\":16384,\"rowmax\":24938459430535,\"buffer\":10,\"margin\":2677149150}],\"margin\":2677149150},{\"shape\":[2,2],\"h\":1,\"dim\":12,\"levels\":[{\"scale\":16384,\"rowmax\":139054674218797,\"buffer\":10,\"margin\":2637056100}],\"margin\":2637056100},{\"shape\":[2,2],\"h\":2,\"dim\":12,\"levels\":[{\"scale\":16384,\"rowmax\":198594736851250,\"buffer\":10,\"margin\":2637293944}],\"margin\":2637293944},{\"shape\":[2,2],\"h\":3,\"dim\":4,\"levels\":[{\"scale\":16384,\"rowmax\":273369551599881,\"buffer\":10,\"margin\":2664714433}],\"margin\":2664714433},{\"shape\":[2,2],\"h\":4,\"dim\":1,\"levels\":[{\"scale\":1,\"rowmax\":0,\"buffer\":0,\"margin\":821184}],\"margin\":821184},{\"shape\":[2,3],\"h\":0,\"dim\":20,\"levels\":[{\"scale\":16384,\"rowmax\":46141104510307,\"buffer\":10,\"margin\":2646941256}],\"margin\":2646941256},{\"shape\":[2,3],\"h\":1,\"dim\":60,\"levels\":[{\"scale\":16384,\"rowmax\":131726378156601,\"buffer\":10,\"margin\":2532037167}],\"margin\":2532037167},{\"shape\":[2,3],\"h\":2,\"dim\":90,\"levels\":[{\"scale\":16384,\"rowmax\":196301490388874,\"buffer\":10,\"margin\":2415187069}],\"margin\":2415187069},{\"shape\":[2,3],\"h\":3,\"dim\":60,\"levels\":[{\"scale\":16384,\"rowmax\":265553803036375,\"buffer\":10,\"margin\":2473065611}],\"margin\":2473065611},{\"shape\":[2,3],\"h\":4,\"dim\":30,\"levels\":[{\"scale\":1,\"rowmax\":0,\"buffer\":0,\"margin\":57954}],\"margin\":57954},{\"shape\":[2,3],\"h\":5,\"dim\":6,\"levels\":[{\"scale\":1,\"rowmax\":0,\"buffer\":0,\"margin\":219779}],\"margin\":219779},{\"shape\":[2,3],\"h\":6,\"dim\":1,\"levels\":[{\"scale\":1,\"rowmax\":0,\"buffer\":0,\"margin\":1082154}],\"margin\":1082154},{\"shape\":[3,3],\"h\":0,\"dim\":126,\"levels\":[{\"scale\":16384,\"rowmax\":83012859249408,\"buffer\":10,\"margin\":2437399554}],\"margin\":2437399554},{\"shape\":[3,3],\"h\":1,\"dim\":630,\"levels\":[{\"scale\":16384,\"rowmax\":161392524567418,\"buffer\":10,\"margin\":864474467}],\"margin\":864474467},{\"shape\":[3,3],\"h\":2,\"dim\":1260,\"levels\":[{\"scale\":16384,\"rowmax\":234161363138561,\"buffer\":10,\"margin\":-1089754592},{\"scale\":1024,\"rowmax\":2484460312734044,\"buffer\":332983901,\"margin\":349143267057564}],\"margin\":349143267057564},{\"shape\":[3,3],\"h\":3,\"dim\":1680,\"levels\":[{\"scale\":16384,\"rowmax\":313041919492973,\"buffer\":10,\"margin\":-3216024036},{\"scale\":1024,\"rowmax\":2488502814682508,\"buffer\":332648766,\"margin\":348786215838075}],\"margin\":348786215838075},{\"shape\":[3,3],\"h\":4,\"dim\":1260,\"levels\":[{\"scale\":16384,\"rowmax\":395906599274856,\"buffer\":10,\"margin\":-2381226898},{\"scale\":1024,\"rowmax\":2487511689006200,\"buffer\":332761982,\"margin\":348910091085522}],\"margin\":348910091085522},{\"shape\":[3,3],\"h\":5,\"dim\":756,\"levels\":[{\"scale\":16384,\"rowmax\":485666871148940,\"buffer\":10,\"margin\":-649185417},{\"scale\":1024,\"rowmax\":2489000005870065,\"buffer\":332746702,\"margin\":348900556319917}],\"margin\":348900556319917},{\"shape\":[3,3],\"h\":6,\"dim\":252,\"levels\":[{\"scale\":1,\"rowmax\":0,\"buffer\":0,\"margin\":933}],\"margin\":933},{\"shape\":[3,3],\"h\":7,\"dim\":72,\"levels\":[{\"scale\":1,\"rowmax\":0,\"buffer\":0,\"margin\":412467}],\"margin\":412467},{\"shape\":[3,3],\"h\":8,\"dim\":9,\"levels\":[{\"scale\":1,\"rowmax\":0,\"buffer\":0,\"margin\":688509}],\"margin\":688509},{\"shape\":[3,3],\"h\":9,\"dim\":1,\"levels\":[{\"scale\":1,\"rowmax\":0,\"buffer\":0,\"margin\":1581988}],\"margin\":1581988}],\"L\":\"-480609/800000\",\"Ltotal\":\"-480609/50000\",\"extra\":[[\"clipH0\",{\"(1, 1)\":[],\"(1, 2)\":[[-1,\"H\",0,0,[]],[-1,\"H\",1,1,[]]],\"(1, 3)\":[[1,\"H\",0,0,[]],[1,\"H\",2,2,[]]],\"(2, 2)\":[],\"(2, 3)\":[],\"(3, 3)\":[]}],[\"clipH1\",{\"(1, 1)\":[[2,\"H\",0,0,[]]],\"(1, 2)\":[[-1,\"H\",0,0,[]],[-1,\"H\",1,1,[]]],\"(1, 3)\":[[1,\"H\",1,1,[]]],\"(2, 2)\":[],\"(2, 3)\":[],\"(3, 3)\":[]}],[\"clipH2\",{\"(1, 1)\":[],\"(1, 2)\":[],\"(1, 3)\":[],\"(2, 2)\":[[-2,\"H\",0,0,[]],[-2,\"H\",1,1,[]],[-2,\"H\",3,3,[]],[-2,\"H\",4,4,[]]],\"(2, 3)\":[[1,\"H\",0,0,[]],[1,\"H\",2,2,[]],[1,\"H\",3,3,[]],[1,\"H\",5,5,[]]],\"(3, 3)\":[]}],[\"clipH3\",{\"(1, 1)\":[],\"(1, 2)\":[[1,\"H\",0,0,[]],[1,\"H\",1,1,[]]],\"(1, 3)\":[],\"(2, 2)\":[[-2,\"H\",0,0,[]],[-2,\"H\",1,1,[]],[-2,\"H\",3,3,[]],[-2,\"H\",4,4,[]]],\"(2, 3)\":[[1,\"H\",1,1,[]],[1,\"H\",4,4,[]]],\"(3, 3)\":[]}],[\"clipH4\",{\"(1, 1)\":[],\"(1, 2)\":[],\"(1, 3)\":[],\"(2, 2)\":[[-1,\"H\",0,0,[]],[-1,\"H\",1,1,[]],[-1,\"H\",3,3,[]],[-1,\"H\",4,4,[]]],\"(2, 3)\":[],\"(3, 3)\":[[1,\"H\",0,0,[]],[1,\"H\",2,2,[]],[1,\"H\",6,6,[]],[1,\"H\",8,8,[]]]}],[\"clipH5\",{\"(1, 1)\":[],\"(1, 2)\":[[1,\"H\",0,0,[]],[1,\"H\",1,1,[]]],\"(1, 3)\":[],\"(2, 2)\":[[-2,\"H\",0,0,[]],[-2,\"H\",1,1,[]],[-2,\"H\",3,3,[]],[-2,\"H\",4,4,[]]],\"(2, 3)\":[],\"(3, 3)\":[[1,\"H\",1,1,[]],[1,\"H\",3,3,[]],[1,\"H\",5,5,[]],[1,\"H\",7,7,[]]]}],[\"clipH6\",{\"(1, 1)\":[[-1,\"H\",0,0,[]]],\"(1, 2)\":[[1,\"H\",0,0,[]],[1,\"H\",1,1,[]]],\"(1, 3)\":[],\"(2, 2)\":[[-1,\"H\",0,0,[]],[-1,\"H\",1,1,[]],[-1,\"H\",3,3,[]],[-1,\"H\",4,4,[]]],\"(2, 3)\":[],\"(3, 3)\":[[1,\"H\",4,4,[]]]}],[\"clipK0\",{\"(1, 1)\":[],\"(1, 2)\":[],\"(1, 3)\":[],\"(2, 2)\":[[-1,\"K\",0,1,[]],[-1,\"K\",0,3,[]],[-1,\"K\",1,4,[]],[-1,\"K\",3,4,[]]],\"(2, 3)\":[[1,\"K\",0,3,[]],[1,\"K\",2,5,[]]],\"(3, 3)\":[]}],[\"clipX0\",{\"(1, 1)\":[],\"(1, 2)\":[],\"(1, 3)\":[],\"(2, 2)\":[[-1,\"X\",0,1,[]],[-1,\"X\",0,3,[]],[-1,\"X\",1,4,[]],[-1,\"X\",3,4,[]]],\"(2, 3)\":[[1,\"X\",0,3,[]],[1,\"X\",2,5,[]]],\"(3, 3)\":[]}],[\"clipHH0\",{\"(1, 1)\":[],\"(1, 2)\":[],\"(1, 3)\":[],\"(2, 2)\":[[-1,\"HH\",0,1,[]],[-1,\"HH\",0,3,[]],[-1,\"HH\",1,4,[]],[-1,\"HH\",3,4,[]]],\"(2, 3)\":[[1,\"HH\",0,3,[]],[1,\"HH\",2,5,[]]],\"(3, 3)\":[]}],[\"clipK1\",{\"(1, 1)\":[],\"(1, 2)\":[[1,\"K\",0,1,[]]],\"(1, 3)\":[],\"(2, 2)\":[[-1,\"K\",0,1,[]],[-1,\"K\",0,3,[]],[-1,\"K\",1,4,[]],[-1,\"K\",3,4,[]]],\"(2, 3)\":[[1,\"K\",1,4,[]]],\"(3, 3)\":[]}],[\"clipX1\",{\"(1, 1)\":[],\"(1, 2)\":[[1,\"X\",0,1,[]]],\"(1, 3)\":[],\"(2, 2)\":[[-1,\"X\",0,1,[]],[-1,\"X\",0,3,[]],[-1,\"X\",1,4,[]],[-1,\"X\",3,4,[]]],\"(2, 3)\":[[1,\"X\",1,4,[]]],\"(3, 3)\":[]}],[\"clipHH1\",{\"(1, 1)\":[],\"(1, 2)\":[[1,\"HH\",0,1,[]]],\"(1, 3)\":[],\"(2, 2)\":[[-1,\"HH\",0,1,[]],[-1,\"HH\",0,3,[]],[-1,\"HH\",1,4,[]],[-1,\"HH\",3,4,[]]],\"(2, 3)\":[[1,\"HH\",1,4,[]]],\"(3, 3)\":[]}],[\"clipK2\",{\"(1, 1)\":[],\"(1, 2)\":[],\"(1, 3)\":[],\"(2, 2)\":[],\"(2, 3)\":[[-1,\"K\",0,1,[]],[-1,\"K\",1,2,[]],[-1,\"K\",3,4,[]],[-1,\"K\",4,5,[]]],\"(3, 3)\":[[1,\"K\",0,1,[]],[1,\"K\",0,3,[]],[1,\"K\",1,2,[]],[1,\"K\",2,5,[]],[1,\"K\",3,6,[]],[1,\"K\",5,8,[]],[1,\"K\",6,7,[]],[1,\"K\",7,8,[]]]}],[\"clipX2\",{\"(1, 1)\":[],\"(1, 2)\":[],\"(1, 3)\":[],\"(2, 2)\":[],\"(2, 3)\":[[-1,\"X\",0,1,[]],[-1,\"X\",1,2,[]],[-1,\"X\",3,4,[]],[-1,\"X\",4,5,[]]],\"(3, 3)\":[[1,\"X\",0,1,[]],[1,\"X\",0,3,[]],[1,\"X\",1,2,[]],[1,\"X\",2,5,[]],[1,\"X\",3,6,[]],[1,\"X\",5,8,[]],[1,\"X\",6,7,[]],[1,\"X\",7,8,[]]]}],[\"clipHH2\",{\"(1, 1)\":[],\"(1, 2)\":[],\"(1, 3)\":[],\"(2, 2)\":[],\"(2, 3)\":[[-1,\"HH\",0,1,[]],[-1,\"HH\",1,2,[]],[-1,\"HH\",3,4,[]],[-1,\"HH\",4,5,[]]],\"(3, 3)\":[[1,\"HH\",0,1,[]],[1,\"HH\",0,3,[]],[1,\"HH\",1,2,[]],[1,\"HH\",2,5,[]],[1,\"HH\",3,6,[]],[1,\"HH\",5,8,[]],[1,\"HH\",6,7,[]],[1,\"HH\",7,8,[]]]}],[\"clipK3\",{\"(1, 1)\":[],\"(1, 2)\":[],\"(1, 3)\":[[1,\"K\",0,1,[]],[1,\"K\",1,2,[]]],\"(2, 2)\":[],\"(2, 3)\":[[-1,\"K\",0,1,[]],[-1,\"K\",1,2,[]],[-1,\"K\",3,4,[]],[-1,\"K\",4,5,[]]],\"(3, 3)\":[[1,\"K\",1,4,[]],[1,\"K\",3,4,[]],[1,\"K\",4,5,[]],[1,\"K\",4,7,[]]]}],[\"clipX3\",{\"(1, 1)\":[],\"(1, 2)\":[],\"(1, 3)\":[[1,\"X\",0,1,[]],[1,\"X\",1,2,[]]],\"(2, 2)\":[],\"(2, 3)\":[[-1,\"X\",0,1,[]],[-1,\"X\",1,2,[]],[-1,\"X\",3,4,[]],[-1,\"X\",4,5,[]]],\"(3, 3)\":[[1,\"X\",1,4,[]],[1,\"X\",3,4,[]],[1,\"X\",4,5,[]],[1,\"X\",4,7,[]]]}],[\"clipHH3\",{\"(1, 1)\":[],\"(1, 2)\":[],\"(1, 3)\":[[1,\"HH\",0,1,[]],[1,\"HH\",1,2,[]]],\"(2, 2)\":[],\"(2, 3)\":[[-1,\"HH\",0,1,[]],[-1,\"HH\",1,2,[]],[-1,\"HH\",3,4,[]],[-1,\"HH\",4,5,[]]],\"(3, 3)\":[[1,\"HH\",1,4,[]],[1,\"HH\",3,4,[]],[1,\"HH\",4,5,[]],[1,\"HH\",4,7,[]]]}]]}]")[int(sys.argv[1])]
if len(sys.argv)>=4 and sys.argv[2]=='--geom':P=dict(P,Lx=int(sys.argv[3]),Ly=int(sys.argv[4]))
common=G.copy();cnames=names.copy()
Extra=[(n,{tuple(map(int,k.strip('()').split(','))):t for k,t in z.items()})for n,z in P['extra']]
Lx,Ly=P['Lx'],P['Ly'];J=F(2,5);N=Lx*Ly;Hholes=N//8;q=100000
assert F(P['J'])==F(2,5) and N%8==0
S=Counter();basecount=Counter();sitecount=Counter();GH=[Counter()for _ in common];GX=[Counter()for _ in Extra]
def tap(C,T,at):
 for g,op,i,j,ss in T:
  if any(k not in at for k in (i,j,*ss)):continue
  C[(op,tuple(sorted((at[i],at[j]))),tuple(sorted(at[k]for k in ss)))]+=g
def clean(C):return {k:v for k,v in C.items()if v}
# D4 invariance of old common terms and base, rectangle reflections of shape-specific terms.
ident={i:i for i in range(9)}
for f in [lambda x,y:(2-x,y),lambda x,y:(x,2-y),lambda x,y:(y,x)]:
 per={i:3*f(*pos[i])[0]+f(*pos[i])[1]for i in range(9)}
 for T in [base,*common]:
  a=Counter();b=Counter();tap(a,T,ident);tap(b,T,per);assert clean(a)==clean(b)
for name,Ts in Extra:
 for (a,b),T in Ts.items():
  act=[3*x+y for x,y in product(range(a),range(b))]
  I={i:i for i in act}
  fs=[lambda x,y:(a-1-x,y),lambda x,y:(x,b-1-y)]+([lambda x,y:(y,x)]if a==b else [])
  for f in fs:
   per={i:3*f(*pos[i])[0]+f(*pos[i])[1]for i in act}
   c=Counter();d=Counter();tap(c,T,I);tap(d,T,per);assert clean(c)==clean(d)
for x,y in product(range(-2,Lx),range(-2,Ly)):
 at={i:(a+x,b+y)for i,(a,b)in enumerate(pos)if 0<=a+x<Lx and 0<=b+y<Ly}
 assert at and len(set(at.values()))==len(at)
 tap(basecount,base,at);sitecount.update(at.values())
 for c,T in zip(GH,common):tap(c,T,at)
 rr=sorted(set(a for a,b in at.values()));cc=sorted(set(b for a,b in at.values()))
 if len(rr)<=len(cc):shape=(len(rr),len(cc));rep={3*i+j:(a,b)for i,a in enumerate(rr)for j,b in enumerate(cc)}
 else:shape=(len(cc),len(rr));rep={3*i+j:(a,b)for i,b in enumerate(cc)for j,a in enumerate(rr)}
 assert set(rep.values())==set(at.values());S[shape]+=1
 for c,(n,T) in zip(GX,Extra):tap(c,T[shape],rep)
edges=[tuple(sorted(((x,y),(a,b))))for x,y in product(range(Lx),range(Ly))for a,b in [(x+1,y),(x,y+1)]if a<Lx and b<Ly]
assert len(edges)==2*N-Lx-Ly and len(set(edges))==len(edges)
assert basecount==Counter({(op,e,()):6 for e in edges for op in ('K','X')}) and sitecount==Counter({p:9 for p in product(range(Lx),range(Ly))})
assert not any(clean(c)for c in GH+GX)
print('all translated clipped shape-specific supports cancel exactly',Lx,Ly,S,len(common),len(Extra),flush=True)
if '--coverage-only' in sys.argv:sys.exit(0)
def step(w,m,create):
 b=1<<m
 if bool(w&b)==create:return None
 return w^b,(-1)**((w&(b-1)).bit_count())
def apply(w,seq):
 s=1
 for m,c in seq:
  z=step(w,m,c)
  if z is None:return None
  w,r=z;s*=r
 return w,s
def direct(h,active,terms):
 ne=len(active)-h;u=(ne+1)//2
 # site-major spin orbital words; same order as primary basis, not sign conventions.
 b=[]
 for occ in combinations(active,ne):
  for up in combinations(occ,u):
   b.append(sum(1<<(2*i+(i not in up))for i in occ))
 idx={w:i for i,w in enumerate(b)};rr=[];cc=[];vv=[]
 for col,w in enumerate(b):
  n=[((w>>(2*i))&1)+((w>>(2*i+1))&1)for i in range(9)]
  z=[((w>>(2*i))&1)-((w>>(2*i+1))&1)for i in range(9)]
  R=Counter()
  for g,op,i,j,extra in terms:
   if any(k not in active for k in (i,j,*extra)):continue
   if any(n[k] for k in extra):continue
   if op=='H':R[col]+=g*(1-n[i])
   elif op=='HH':R[col]+=g*(1-n[i])*(1-n[j])
   elif op=='K':
    for a,b0 in ((i,j),(j,i)):
     for spin in (0,1):
      z0=apply(w,[(2*b0+spin,False),(2*a+spin,True)])
      if z0 is not None and z0[0] in idx:R[idx[z0[0]]]-=g*z0[1]
   elif op=='X':
    R[col]+=g*(z[i]*z[j]-n[i]*n[j])
    for a,b0 in ((i,j),(j,i)):
     # S^+_a S^-_b, right-most acts first.
     z0=apply(w,[(2*b0,False),(2*b0+1,True),(2*a+1,False),(2*a,True)])
     if z0 is not None and z0[0] in idx:R[idx[z0[0]]]+=2*g*z0[1]
   else:raise ValueError(op)
  for row,v in R.items():
   if v:rr.append(row);cc.append(col);vv.append(v)
 return coo_matrix((np.array(vv,dtype=np.int64),(np.array(rr,dtype=np.int64),np.array(cc,dtype=np.int64))),shape=(len(b),len(b))).tocsr()

def gram(A,buffer):
 assert np.array_equal(A,A.T) and A.dtype==np.int64
 S=2**14;d=int(np.max(np.diag(A)))
 assert d>0
 while d*S*S>=2**52 and S>1:S//=2
 assert d*S*S<2**53
 raw=np.rint(np.linalg.cholesky(A.astype(float)-buffer*np.eye(len(A)))*S)
 assert np.all(np.isfinite(raw)) and np.max(abs(raw))<2**31
 R=raw.astype(np.int64);sums=np.zeros(len(R),dtype=np.int64)
 for k in range(0,len(R),256):
  x=R[:,k:k+256];assert int(np.max(abs(x)))**2*x.shape[1]<2**63
  v=np.sum(x*x,axis=1);assert int(v.max())<2**53 and int(sums.max())<2**53
  sums+=v
 rowmax=int(sums.max());assert rowmax<2**53
 Q=R.astype(float)@R.astype(float).T
 assert np.array_equal(Q,np.rint(Q)) and np.max(abs(Q))<2**53
 assert int(np.max(abs(A)))*S*S+rowmax<2**63
 D=A*S*S-Q.astype(np.int64)
 assert np.array_equal(D,D.T) and int(np.max(abs(D)))*len(D)*2<2**63
 m=int(np.min(2*np.diag(D)-np.sum(abs(D),axis=1)))
 return D,dict(scale=S,rowmax=rowmax,buffer=buffer,margin=m)
def verify(A):
 assert np.array_equal(A,A.T) and int(np.max(abs(A),initial=0))*len(A)*2<2**63
 margin=int(np.min(2*np.diag(A)-np.sum(abs(A),axis=1)))
 if margin>0:return [dict(scale=1,rowmax=0,buffer=0,margin=margin)]
 for buffer in (10,20,30,40,50,60):
  try:D,first=gram(A,buffer)
  except (AssertionError,np.linalg.LinAlgError):continue
  if first['margin']>0:return [first]
  diag=int(np.min(np.diag(D)))
  if diag<=0:continue
  for b2 in sorted(set(max(1,diag//k)for k in (8,16,32,64)),reverse=True):
   try: D2,second=gram(D,b2)
   except (AssertionError,np.linalg.LinAlgError):continue
   if second['margin']>0:return[first,second]
 raise RuntimeError('exact PSD failed')

names=cnames+[n for n,_ in Extra]
weights=[P['weights'][n]for n in names];mu=P['mu'];assert all(type(w)is int for w in [mu,*weights])
M=[];cuts={}
for a,b in sorted(S):
 active=tuple(3*x+y for x in range(a)for y in range(b))
 G=common+[T[(a,b)]for n,T in Extra]
 cut=P['cut'][str((a,b))];assert type(cut)is int;cuts[str((a,b))]=cut
 for h in range(len(active)+1):
  K,X,T=build(h,active);d=K.shape[0]
  if '--car' in sys.argv:
   for A,terms in zip(T[len(common):],G[len(common):]):assert (A-direct(h,active,terms)).nnz==0
  mats=[K,X,*T];coeff=[q,int(q*J/4),*weights]
  bound=sum(abs(w)*int(np.max(abs(A.data),initial=0)) for w,A in zip(coeff,mats))+abs(mu*h+cut)
  assert bound*d*d<2**63
  A=(sum(w*A for w,A in zip(coeff,mats)if w)-(mu*h+cut)*eye(d,dtype=np.int64,format='csr')).toarray()
  lev=verify(A)
  M.append(dict(shape=[a,b],h=h,dim=d,levels=lev,margin=lev[-1]['margin']))
  print('PSD',a,b,h,d,lev[-1]['margin'],flush=True)
assert min(z['margin']for z in M)>0
L=F(sum(S[s]*cuts[str(s)]for s in S)+9*mu*Hholes,6*N*q)
out=dict(Lx=Lx,Ly=Ly,J=str(J),q=q,mu=mu,weights=dict(zip(names,weights)),cut=cuts,PSD=M,L=str(L),Ltotal=str(N*L),extra=P['extra'])
assert L==F(P['L']) if '--geom' not in sys.argv else True
print('EXACT PSD PASS',L,N*L,'min integer margin',min(z['margin']for z in M),flush=True)
