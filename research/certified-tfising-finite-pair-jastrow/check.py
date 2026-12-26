from fractions import Fraction as F
from pathlib import Path
from itertools import product
from math import ceil
import hashlib,json,glob
def read(f):
 lines=Path(f).read_text().splitlines();L,*w=map(int,lines[0].split()[1:]);d={s.split()[0]:int(s.split()[1])for s in lines[1:] if not s.startswith('HOLE')};return L,w,d
def brute(f):
 L,w,d=read(f);N=L*L;edges=[[]for j in range(3)]
 for i,j in product(range(L),repeat=2):
  for k,(di,dj)in enumerate([(1,0),(0,1),(1,1),(1,-1),(2,0),(0,2)]):
   if 0<=i+di<L and 0<=j+dj<L:edges[k//2].append((i*L+j,(i+di)*L+j+dj))
 assert len(edges[0])==2*L*(L-1)
 vals=[];sig=[]
 for x in range(1<<N):
  d0=[sum(((x>>i)^(x>>j))&1 for i,j in e)for e in edges]
  vals.append(w[0]**(len(edges[0])-d0[0])*w[1]**d0[0]*w[2]**(len(edges[1])-d0[1])*w[3]**d0[1]*w[4]**(len(edges[2])-d0[2])*w[5]**d0[2])
  sig.append(len(edges[0])-2*d0[0])
 Z=sum(a*a for a in vals);NN=sum(a*a*b for a,b in zip(vals,sig));X=sum(a*vals[x^(1<<i)]for x,a in enumerate(vals)for i in range(N))
 assert d=={'Z':Z,'NN':NN,'X':X}
 print(f,'full literal direct wavefunction norm/NN/bitflip PASS',1<<N)
brute('small.log');brute('small4.log')
source={}
for f,sha,N,B,h in [('square_64_O_3.json','5127dd95ef41072cbc31c09ef174b7ed650f3f31',64,'O',F(3)),('square_64_P_3.05.json','3d97ed6fc6965e1c848bbc50162b41b2182e5404',64,'P',F(61,20)),('square_256_P_3.05.json','24b4870b4c26011178f17154943345a98150d3f7',256,'P',F(61,20))]:
 raw=Path(f).read_bytes();assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==sha
 o=json.loads(raw);assert (o['model'],o['lattice'],o['n_sites'],o['boundary'],F(str(o['params']['h'])))==('TFIsing','square',N,B,h)
 source[f]=(o['instance_id'],min(F(str(r['energy']))/N for r in o['rows']))
 print(f,'source PASS',source[f])
rows=[]
def record(f,src,raw):
 name,nom=source[src];u=F(ceil(raw*10**11),10**11);rows.append(dict(log=f,instance_id=name,exact_rational_bound=str(raw),upper_outward=str(u),nominal_best=str(nom)))
 print(f,float(raw),str(u), 'nominal_diff',float(u-nom))
for f in ['base8.log','axial8.log']+sorted(glob.glob('scan*.log')):
 L,w,d=read(f);assert L==8 and abs(d['NN'])<=2*L*(L-1)*d['Z'] and 0<=d['X']<=L*L*d['Z']
 record(f,'square_64_O_3.json',-F(d['NN']+3*d['X'],64*d['Z']))
# exact actual finite embeddings, no duplicate internal edges; central interaction neighbors wholly inside.
for N,f in [(8,'baseline5.log'),(8,'axial2_exact5.log'),(16,'baseline11.log'),(16,'axial2_exact9.log')]:
 L,w,d=read(f);R=2 if w[-2:]!=[1,1] else 1;P=list(product(range(L),repeat=2));c=L//2
 offs=[(1,0),(0,1),(1,1),(1,-1)]+([(2,0),(0,2)]if R==2 else [])
 assert L+R<=N and c>=R and L-1-c>=R
 for x,y in P:
  for di,dj in offs:
   for sg in [-1,1]:
    u,v=x+sg*di,y+sg*dj
    if ((u%N,v%N) in P):assert 0<=u<L and 0<=v<L
 record(f,('square_64'if N==8 else'square_256')+'_P_3.05.json',-2*F(d['Zzz'],d['Zf'])-F(61,20)*F(d['Xnum'],d['Zw']))
Path('rows.json').write_text(json.dumps(rows,indent=2)+'\n')
