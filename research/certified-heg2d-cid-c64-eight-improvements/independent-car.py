import gzip,sys,itertools,collections,math,json,hashlib
from pathlib import Path
P=Path(sys.argv[1]);N=int(sys.argv[2]);n=N//2
K=sorted((v for v in itertools.product(range(-8,9),repeat=2) if sum(x*x for x in v)<=64),key=lambda v:(sum(x*x for x in v),v));M=len(K);assert M==197
S=K+K;E=[sum(x*x for x in k)for k in S]
dist=[[sum((a-b)**2 for a,b in zip(x,y)) if i//M==j//M else 0 for j,y in enumerate(S)]for i,x in enumerate(S)]
d=P/f'n{N}_c64';raw=gzip.decompress((d/'det_basis.txt.gz').read_bytes());occ=[tuple(map(int,r.split()))for r in raw.splitlines()];assert len(occ)==12001
tags=[a.name.removeprefix('coefficients').removesuffix('.txt.gz')for a in sorted(d.glob('coefficients*.txt.gz'))];amp=[list(map(int,gzip.decompress((d/f'coefficients{tag}.txt.gz').read_bytes()).split()))for tag in tags];assert all(len(z)==len(occ) for z in amp)
bits=[]; norm=[0]*len(tags);kin=[0]*len(tags);Vs=[collections.defaultdict(int)for _ in tags]
for u,row in enumerate(occ):
 assert len(row)==N and list(row)==sorted(set(row))and min(row)>=0 and max(row)<2*M and sum(i<M for i in row)==n and all(sum(S[i][j]for i in row)==0 for j in range(2))
 b=sum(1<<i for i in row);bits.append(b);T=sum(E[i]for i in row)
 dv=collections.Counter(dist[i][j]for i,j in itertools.combinations(row,2) if i//M==j//M);assert 0 not in dv
 for k in range(len(tags)):
  w=amp[k][u]**2;norm[k]+=w;kin[k]+=w*T
  for q,c in dv.items():Vs[k][q]-=c*w
assert len(set(bits))==len(bits) and all(n>0 for n in norm)
assert occ[0]==tuple(range(n))+tuple(range(M,M+n))
assert all((b^bits[0]).bit_count()==4 for b in bits[1:])
def act(b,i,create):
 mask=1<<i;assert bool(b&mask)!=create
 return b^mask,(-1 if (b&(mask-1)).bit_count()&1 else 1)
def decode(b):
 u=[]
 while b:
  m=b&-b;u.append(m.bit_length()-1);b^=m
 return u
# Independently use Python arbitrary-width bitsets and direct CAR parity, no C++ or split groups.
terms=0
for a,x in enumerate(bits):
 for b in range(a+1,len(bits)):
  y=bits[b];delta=x^y;count=delta.bit_count()
  assert count not in (0,2)
  if count!=4:continue
  i,j=decode(x&delta);r,s=decode(y&delta)
  assert tuple(S[i][k]+S[j][k]for k in range(2))==tuple(S[r][k]+S[s][k]for k in range(2))
  direct,exchange=dist[i][r] if j//M==s//M else 0,dist[i][s] if j//M==r//M else 0
  assert direct or exchange
  if direct==exchange:continue
  xx,p=act(x,i,False);xx,q=act(xx,j,False);xx,t=act(xx,s,True);xx,v=act(xx,r,True);assert xx==y
  for k in range(len(tags)):
   w=2*p*q*t*v*amp[k][a]*amp[k][b]
   if direct:Vs[k][direct]+=w
   if exchange:Vs[k][exchange]-=w
  terms+=1
for k,tag in enumerate(tags):
 out=f'12001 {norm[k]} {kin[k]}\n'+''.join(f'{q} {v}\n'for q,v in sorted(Vs[k].items())if v)
 assert out.encode()==(d/f'contraction{tag}.txt').read_bytes()==(d/f'indep{tag}.txt').read_bytes()
 print('INDEPENDENT PYTHON CAR exact PASS',N,tag,'norm',norm[k],'Tsum',kin[k],'V terms',len(Vs[k]),'nonzero pairs',terms,'sha',hashlib.sha256(out.encode()).hexdigest(),flush=True)
