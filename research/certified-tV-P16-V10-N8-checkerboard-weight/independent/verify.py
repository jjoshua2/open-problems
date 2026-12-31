from pathlib import Path
from fractions import Fraction as F
from collections import Counter,defaultdict
import json,hashlib,itertools,time
raw=Path('../tv_p16_v10_n8_charge_order_design/source.json').read_bytes()
sh=hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest();assert sh=='d5ff2ebe8f4a3e9a245d8536eb05fc0325fc3f7c'
s=json.loads(raw);assert s['model']=='tV' and s['n_sites']==16 and s['boundary']=='P' and s['params']=={'Nf':5,'V':10}
site=lambda x,y:(x%4)+4*(y%4)
e=lambda i,j:tuple(sorted((i,j)))
edges=sorted({e(site(x,y),site(x+1,y))for x in range(4)for y in range(4)}|{e(site(x,y),site(x,y+1))for x in range(4)for y in range(4)})
pla=[(site(x,y),site(x+1,y),site(x+1,y+1),site(x,y+1)) for y in range(4)for x in range(4)]
localedges=[(0,1),(1,2),(2,3),(3,0)]
assert len(edges)==32 and len(pla)==16
assert Counter(e(p[i],p[j])for p in pla for i,j in localedges)=={x:2 for x in edges}
assert Counter(i for p in pla for i in p)=={i:4 for i in range(16)}
def car(mask,i,j):
 # independent occupied-list annihilation/insertion with CAR signs
 occ=[x for x in range(max(mask.bit_length(),i+1,j+1))if mask>>x&1]
 if i not in occ or j in occ:return None
 sign=(-1)**occ.index(i);occ.remove(i);k=sum(x<j for x in occ);sign*=(-1)**k;occ.insert(k,j)
 return sum(1<<x for x in occ),sign
# local H2=2h, exact signed literal cyclic mode order
H=[[0]*16 for _ in range(16)]
bad=lambda z:z not in (5,10)
for m in range(16):
 q=m.bit_count();H[m][m]=10*sum((m>>i&1)&(m>>j&1)for i,j in localedges)-10*q
 for i,j in localedges:
  for a,b in ((i,j),(j,i)):
   c=car(m,a,b)
   if c is not None:z,sg=c;H[z][m]=-sg
assert H==list(map(list,zip(*H)))
assert H[0][0]==H[15][15]==0
for x in range(16):
 if x.bit_count() in (1,3):assert H[x][x]-sum(abs(H[x][j])for j in range(16)if j!=x)>=-12
opp=[5,10];adj=[3,6,12,9]
assert all(H[i][j]==(-20 if i==j else 0)for i in opp for j in opp)
assert all(H[i][j]==(-10 if i==j else 0)for i in adj for j in adj)
B=[[H[i][j]for j in adj]for i in opp];BB=[[sum(x*y for x,y in zip(a,b))for b in B]for a in B];assert BB==[[4,0],[0,4]]
# exact Schur of h +52/5 - 29/10 P_bad, adjacent block5/2
schur=[[F(2,5)*(i==j)-F(1,10)*BB[i][j]for j in range(2)]for i in range(2)];assert schur==[[0,0],[0,0]]
# independent full N8 masks in ascending word order, physical graph and phase embedding
words=[m for m in range(1<<16)if m.bit_count()==8];assert len(words)==12870
idx={m:k for k,m in enumerate(words)}
diag=[0]*len(words);defect=[0]*len(words);linkcount=0;wrapped=0
hist=Counter();witness={};checker=[]
for p in pla:
 outside=[i for i in range(16)if i not in p];order=list(p)+outside
 pos={v:i for i,v in enumerate(order)}
 # occupied permutation inversion parity via pairwise ordering conflict
 inv=[sum(1<<j for j in range(i)if pos[j]>pos[i])for i in range(16)]
 phases={};loc={}
 for k,m in enumerate(words):
  z=sum((m>>v&1)<<i for i,v in enumerate(p));exp=sum((m&inv[i]).bit_count()for i in range(16)if m>>i&1)
  phases[m]=(-1)**exp;loc[m]=z;diag[k]+=H[z][z];defect[k]+=bad(z)
 for m in words:
  z=loc[m]
  for i,j in localedges:
   a,b=p[i],p[j]
   if (m>>a&1)==(m>>b&1):continue
   dst=m^(1<<a)^(1<<b);zd=z^(1<<i)^(1<<j);src,to=(a,b)if m>>a&1 else (b,a)
   # independent global CAR parity interval, also occupied-list agrees on trial
   lo,hi=sorted((src,to));sg=(-1)**((m&(((1<<hi)-1)^((1<<(lo+1))-1))).bit_count())
   assert H[zd][z]*phases[m]*phases[dst]==-sg
   linkcount+=1
   if abs((a%4)-(b%4))==3 or abs((a//4)-(b//4))==3:wrapped+=1
for k,m in enumerate(words):
 occ=sum((m>>i&1)&(m>>j&1) for i,j in edges)
 assert diag[k]==20*occ-40*8
 z=defect[k];hist[z]+=1;witness.setdefault(z,m)
 if z==0:checker.append(m)
c=sum(1<<site(x,y) for y in range(4)for x in range(4)if (x+y)%2==0)
assert checker==sorted([c,65535^c]) and sum(hist.values())==len(words)
bmin=min(x for x in hist if x);assert bmin>=4
# Independent fixed one-hop trial; actual CAR sign from occupied list
A={c:30};hop=set()
for i,j in edges:
 for src,to in ((i,j),(j,i)):
  z=car(c,src,to)
  if z is None:continue
  t,sg=z;assert t not in hop;hop.add(t);A[t]=sg # -H_hop c = +CAR sign
assert len(hop)==32
assert all(10*sum((m>>i&1)&(m>>j&1)for i,j in edges)==30 for m in hop)
# Full physical H action on trial, including support leakage; independently gather
Y=defaultdict(int)
for m,v in A.items():
 Y[m]+=10*sum((m>>i&1)&(m>>j&1)for i,j in edges)*v
 for i,j in edges:
  for src,to in ((i,j),(j,i)):
   z=car(m,src,to)
   if z is not None:t,sg=z;Y[t]-=sg*v
N=sum(v*v for v in A.values());H1=sum(v*Y[m]for m,v in A.items());assert H1<0
for m in words:
 val=10*sum((m>>i&1)&(m>>j&1)for i,j in edges)*A.get(m,0)
 for i,j in edges:
  if (m>>i&1)==(m>>j&1):continue
  src,to=(i,j)if m>>i&1 else (j,i);lo,hi=sorted((i,j));sg=(-1)**((m&(((1<<hi)-1)^((1<<(lo+1))-1))).bit_count());t=m^(1<<i)^(1<<j)
  val-=sg*A.get(t,0)
 assert val==Y.get(m,0)
U=F(H1,N);defup=(U+F(32,5))/F(29,10);weight=1-defup/bmin;D2=64*weight;normD2=weight/4
ctrl=1-F(32,5)/(F(29,10)*bmin)
out=dict(source=sh,words=len(words),bonds=len(edges),plaquettes=len(pla),signedEmbeddingLinks=linkcount,wrappedLinks=wrapped,localMatrix2H=H,Bhop=B,BBt=BB,schur=[[str(v)for v in row]for row in schur],histogram={str(k):hist[k]for k in sorted(hist)},witness={str(k):witness[k]for k in sorted(witness)},bmin=bmin,checkerboard=checker,trial=dict(N=N,H1=H1,U=str(U),support=len(A),Hsupport=sum(v!=0 for v in Y.values()),q=sorted(A.items()),Hq=sorted((m,v)for m,v in Y.items()if v)),defectUpper=str(defup),weightLower=str(weight),D2Lower=str(D2),normalizedD2Lower=str(normD2),controlWeightLower=str(ctrl),primary=weight>=F(3,5),secondary=weight>=F(1,2) and D2>=32)
Path('independent.json').write_text(json.dumps(out,indent=2)+'\n');print('words',len(words),'links',linkcount,'bmin',bmin,'trial',N,H1,'U',U,'weight',weight,'D2',D2,'control',ctrl,'gates',out['primary'],out['secondary'])
