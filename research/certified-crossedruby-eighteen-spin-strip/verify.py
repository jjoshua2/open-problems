"""Exact rational two-tile crossed-ruby trial checker. Frozen compressed integer amplitudes, no optimizer."""
import gzip,base64,hashlib,struct,json,sys
from fractions import Fraction as F
from math import ceil
from collections import Counter
from itertools import product
W=json.loads(sys.argv[1])
D=((1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1))
base=sorted([(0,-1,1),(0,0,0),(0,0,5),(1,-1,2),(1,-1,3),(1,0,4)])
def nb(v):
 x,y,i=v;out={(x,y,(i+1)%6),(x,y,(i-1)%6)}
 for k in(i,(i-1)%6):
  dx,dy=D[k];out|={(x+dx,y+dy,(k+3)%6),(x+dx,y+dy,(k+4)%6)}
 return out
sites=[(x+d,y,i)for d in range(3)for x,y,i in base];assert len(set(sites))==18 and sorted(i for x,y,i in base)==list(range(6))
edges=[(i,j)for i,a in enumerate(sites)for j,b in enumerate(sites)if i<j and b in nb(a)];assert len(edges)==38
O={i:(x,y)for x,y,i in base}
# Unique site tile assignment: first subtract offset, then anchor x to nearest even x.
for Lx,Ly in [(6,4),(9,6),(12,8)]:
 allsites=list(product(range(Lx),range(Ly),range(6)));owner={}
 for x,y,i in allsites:
  a,b=O[i];X,Y=(x-a)%Lx,(y-b)%Ly;owner[x,y,i]=(X-X%3,Y)
 cnt=Counter(owner.values());assert len(cnt)==Lx*Ly//3 and set(cnt.values())=={18}
 E=set()
 for p in allsites:
  for x,y,i in nb(p):E.add(tuple(sorted((p,(x%Lx,y%Ly,i)))))
 deg=Counter(p for e in E for p in e);assert set(deg.values())=={6}and len(deg)==len(allsites)
 inside=Counter(owner[a]for a,b in E if owner[a]==owner[b]);assert len(inside)==len(cnt) and set(inside.values())=={38}
 assert len(E)==54*len(cnt)and sum(inside.values())==38*len(cnt)
 print('geometry PASS',Lx,Ly,'38 interior, 16 crossing allocation',flush=True)
for w in W:
 dim=w['dim'];assert dim==2;par=w['parity'];N=dim**18;assert w['encoding']=='gzip-half-i4-flip'and par in(-1,1)and w['sites']==list(map(list,sites))and w['bonds']==list(map(list,edges))
 half=[v[0]for v in struct.iter_unpack('<i',gzip.decompress(base64.b64decode(w['data'])))];count=w['count'];assert len(half)==(count+1)//2
 q=half+[par*a for a in reversed(half[:count//2])]
 assert len(q)==count and hashlib.sha256(struct.pack('<'+'i'*count,*q)).hexdigest()==w['sha256']
 # Independent enumeration by digit products, then encode little-endian, sorted numeric.
 target=9*(dim-1);p=[dim**k for k in range(18)]
 states=sorted(sum(x*y for x,y in zip(t,p))for t in product(range(dim),repeat=18)if sum(t)==target);assert len(states)==count
 index={s:i for i,s in enumerate(states)};assert all(q[index[N-1-s]]==par*q[i]for i,s in enumerate(states))
 norm=sum(x*x for x in q);assert norm>0 and norm==int(w['norm'])
 num=0;means=[0]*18
 for i,x in enumerate(states):
  dig=[(x//v)%dim for v in p];qi=q[i];sq=qi*qi
  for k,t in enumerate(dig):means[k]+=sq*(2*t-(dim-1))
  for a,b in edges:
   u,v=dig[a],dig[b];num+=sq*((2*u-1)*(2*v-1)if dim==2 else(u-1)*(v-1))
   for dd in(-1,1):
    if 0<=u+dd<dim and 0<=v-dd<dim:
     y=x+dd*(p[a]-p[b]);num+=(2 if dim==2 else 1)*qi*q[index[y]]
 assert means==[0]*18 and num==int(w['num'])
 e=F(num,norm*18*4);upper=F(ceil(e*10**9),10**9);assert e==F(w['raw'])and upper==F(w['upper'])
 old=F('-.489157274');L=F('-.541'if dim==2 else '-1.62');nom=F('-.48946'if dim==2 else '-1.49');ring=F('-.467129273'if dim==2 else '-1.436237197');assert L<upper<old and upper<nom
 print('EXACT STRIP PASS',dim,'norm',norm,'num',num,'raw',str(e),'physical upper',str(upper),'QMBL raw upper',str(4*upper),'strict gain',str(old-upper),'interring per site <=',str(upper-ring),flush=True)
