import hashlib,itertools as it,json,resource,time
from pathlib import Path
from fractions import Fraction as F
t0=time.monotonic();D=Path('../tv_n8_spectral_design')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def blob(b):return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
src=(D/'author-source.json').read_bytes();assert blob(src)=='d5ff2ebe8f4a3e9a245d8536eb05fc0325fc3f7c'
j=json.loads(src);assert j['instance_id']=='tV/square_16_P_5_10' and j['params']=={'Nf':5,'V':10} and j['boundary']=='P'
assert sha(D/'author-SHA256SUMS')=='6ffd1a9c6950b08aeedbcf6b7d31896298a75ddfcecbaba5933ad64c21a49f12'
assert sha(D/'independent-SHA256SUMS')=='b841e18eafb70fff004460ac38653ef67427cb57a2d95d10d183aaac21ff71dc'
# Source native periodic x+4y literal signed one-hop masks.
bonds=set();plaques=[]
for x,y in it.product(range(4),repeat=2):
 a=x+4*y;b=(x+1)%4+4*y;c=x+4*((y+1)%4);d=(x+1)%4+4*((y+1)%4)
 bonds.add(tuple(sorted((a,b))));bonds.add(tuple(sorted((a,c))));plaques.append((a,b,c,d))
assert len(bonds)==32 and len(plaques)==16
states=[m for m in range(1<<16) if m.bit_count()==8]
def hop(m,a,b):
 if not m>>b&1 or m>>a&1:return None
 n=m^(1<<b);s=(-1)**((m&((1<<b)-1)).bit_count()+(n&((1<<a)-1)).bit_count())
 return n^(1<<a),-s
def action(m):
 out={}
 for a,b in bonds:
  for i,j in ((a,b),(b,a)):
   x=hop(m,i,j)
   if x:
    n,s=x;assert n not in out;out[n]=s
 return out
graph={m:action(m) for m in states};pot={m:10*sum((m>>a&1)*(m>>b&1) for a,b in bonds) for m in states}
B={}
for m in states:
 B[m]=sum(not(((m>>a&1)==(m>>d&1)) and ((m>>b&1)==(m>>c&1)) and ((m>>a&1)!=(m>>b&1))) for a,b,c,d in plaques)
c,d=42405,23130
assert sorted(m for m in states if B[m]==0)==[d,c] and min(v for v in B.values() if v)==6
# old complete census archived check columns (mask, B, D), if source-native signed D may differ by sign convention only B essential
old={int(x[0]):int(x[1]) for l in (D/'author-census.tsv').read_text().splitlines() if l.strip() for x in [l.split()]}
assert old==B
def transp(m,axis):
 order=[]
 for i in range(16):
  if m>>i&1:
   x,y=i%4,i//4
   order.append(((x+1)%4+4*y) if axis==0 else x+4*((y+1)%4))
 s=(-1)**sum(a>b for i,a in enumerate(order) for b in order[i+1:])
 return sum(1<<x for x in order),s
trs=[{m:transp(m,a) for m in states} for a in (0,1)]
checks=0
for axis,T in enumerate(trs):
 assert len({m for m,s in T.values()})==len(states)
 assert T[c]==(d,1) and T[d]==(c,1)
 for m in states:
  p,sg=T[m];assert pot[p]==pot[m] and B[p]==B[m]
  assert len(graph[p])==len(graph[m])
  for n,h in graph[m].items():
   p2,s2=T[n];assert graph[p][p2]*sg==h*s2;checks+=1
  # exact T^4 = identity including wedge sign
  a=m;s=1
  for _ in range(4):a,b=T[a];s*=b
  assert a==m and s==1
# commuting translations
for m in states:
 a,s=trs[0][m];b,t=trs[1][a];a1,s1=trs[1][m];b1,t1=trs[0][a1];assert b==b1 and s*t==s1*t1
def H(q):
 out={}
 for m,y in q.items():
  out[m]=out.get(m,0)+pot[m]*y
  for n,s in graph[m].items():out[n]=out.get(n,0)+s*y
 return {m:v for m,v in out.items() if v}
def dot(a,b):return sum(x*b.get(m,0) for m,x in a.items())
def state(c):return {c:30,**{n:-h for n,h in graph[c].items()}}
q=state(c);r=state(d);hq=H(q);hr=H(r)
assert len(q)==len(r)==33
raw={int(m):(int(x),int(y)) for m,x,y in (l.split() for l in (D/'author-trial.tsv').read_text().splitlines() if l.strip())}
assert {m:v for m,v in raw.items() if v!=(0,0)}=={m:(q.get(m,0),hq.get(m,0)) for m in set(q)|set(hq)}
assert set(raw)==set(q)|{m for x in q for m in graph[x]}
print('old full structural trial row bank',len(raw),'nonzero Q/H union',len(set(q)|set(hq)))
for T in trs:
 def translate(q):return {T[m][0]:T[m][1]*v for m,v in q.items()}
 assert translate(q)==r and translate(r)==q and translate(hq)==hr and translate(hr)==hq
mom=lambda a,b:(dot(a,a),dot(a,b),dot(b,b))
N,M,S=mom(q,hq);assert (N,M,S)==mom(r,hr)==(932,-960,2432)
cross=[dot(q,r),dot(q,hr),dot(hq,r),dot(hq,hr)];assert cross==[0,0,0,0]
U=F(M,N);M2=F(S,N);V=M2-U*U;beta=F(11);L=U-V/(beta-U)
assert U<beta
width=U-L;gap=beta-U
assert width<=F(13,100) and gap>=12
def fmt(x,up):
 n=-((-x*10**12)//1) if up else (x*10**12)//1
 return str(F(n,10**12))
out={'source_blob':blob(src),'masks':len(states),'bonds':len(bonds),'directed_hops':sum(map(len,graph.values())),'covariance_checks':checks,'checkerboards':[c,d],'B_min':6,'q_support':len(q),'hq_support':len(hq),'N':N,'H':M,'H2':S,'cross':cross,'M2':str(M2),'variance':str(V),'U':str(U),'L':str(L),'width':str(width),'gap_above_pair':str(gap),'outward':[fmt(L,False),fmt(U,True)],'primary':True}
Path('independent.json').write_text(json.dumps(out,indent=2))
with open('translated-trial.tsv','w') as f:
 for m in sorted(set(q)|set(hq)|set(r)|set(hr)):print(m,q.get(m,0),hq.get(m,0),r.get(m,0),hr.get(m,0),sep='\t',file=f)
print(json.dumps(out,indent=2));print('elapsed',time.monotonic()-t0,'peakKiB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
