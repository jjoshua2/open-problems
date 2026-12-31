from pathlib import Path
from fractions import Fraction as F
import hashlib,json,struct
import numpy as np
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
pins={'parent-recursive-SHA256SUMS':'95f771fc4037fdaeda517048c35c449f8040b9dff346c2048116c0ee0e1c25ff','parent-correlated-SHA256SUMS':'aa2dec23ba880357468083b9452486106388781f459d5773f51079b7e132cd64','parent-A-SHA256SUMS':'a8bbe997623ff459e8e48babdb948e5dca0c00f15953d9cea25f6a9ecb56b12b','parent-B-SHA256SUMS':'d3467ab06b21b33a366dc53c424058719069dc593e4d43497423ac35634c6978','parent-adaptive-accepted.tsv':'0f28fb9c3e76c3ca9fd9b3072c94534547a7648ad340fc62d7f922346dd4754c','parent-correlated-accepted.tsv':'64f0d94f7db9646683d689ac7224293c7aa2c222d62a9b45ddfff735244231af','parent-A-accepted.tsv':'aacab4e6698407841c04a029a1f63c0e5c620683595c17fbd392ba9a3966811d','parent-B-accepted.tsv':'ebb3ab5af065be1aa0fa8ec311d8f96ee69c4ad1dc24e8a1e381f38ef5e7f87b','parent-adaptive-result.json':'e4760e539b25c85287522c13aa60ed9f5ab1f471db2c41e71379b91e87fb2dbd','parent-correlated-result.json':'e89e49a1edaac18162e5d705ac2eeed375cee5eda9a7903a68e8e9c07b20242b','parent-A-result.json':'6817e465abb789db8ea9463a320f3e5ec14f2dddf66e2d681a7043124b3f66b8','parent-B-result.json':'ea5e0b2225be7acce48e2a3696a745254e3f551c5613dddf018900740c049915','parent-recursive-result.json':'ac0978cac8107a893bb86dabf0e316d54198bdfd6ef30fd53007eeab5dfdb761','q-full.i64':'b5b34155af49d74d7dfc828c2a69c6edc14672394713bde589ddc88a2e05de25','X-full.i64':'fa9bb2d7b9f728760e8188e6cdb3f2318b9daa01bc0b74685db53e3de02f2024','fiber-diags.tsv':'36021b17bcebbfb245f7d0f53dafb8517dc600b4bc7f76eb314d630db3eb3298','spectator-map.tsv':'46b78aa232a5b76660c21bbf8363eb4986c0e42563b00e78987e8f3c3d75a4d8'}
assert all(sha(p)==h for p,h in pins.items())
T=2**20
q=np.fromfile('q-full.i64',dtype='<i8');X=np.fromfile('X-full.i64',dtype='<i8');assert len(q)==len(X)==1002001
masks=[tuple(map(int,l.split())) for l in open('spectator-map.tsv')];assert len(masks)==1001 and [r[0] for r in masks]==list(range(1001))
can=[r[2] for r in masks];reps=sorted(set(can));assert len(reps)==73
def accepted(path):
 d={}
 for k,l in enumerate(open(path)):
  s,b,p,t,r=l.split();s,b,p,t=map(int,(s,b,p,t));assert (s,b)==(k//73,reps[k%73]) and t==T and p>=0 and r=='PASS'
  d[s,b]=p
 assert len(d)==146
 return d
tables=[accepted(f'parent-{s}-accepted.tsv') for s in ('adaptive','correlated','A','B')]
Ls=[F(json.load(open(f'parent-{s}-result.json'))['L']) for s in ('adaptive','correlated','A','B')]
assert Ls==[F(-117332882693911,11681264041984),F(-58468024642919,5840632020992),F(-116823155294557,11681264041984),F(-58380106804041,5840632020992)]
for j in range(1,4):assert Ls[j]-Ls[j-1]==F(min(p for (s,b),p in tables[j].items() if s==0)+min(p for (s,b),p in tables[j].items() if s==1),T)
prev={k:sum(tab[k] for tab in tables[:3]) for k in tables[0]};E=tables[3];d={k:prev[k]+E[k] for k in prev}
Lprev,L=Ls[-2:];g=int((L-Lprev)*T)
n,D=L.numerator,L.denominator;pn,pD=Lprev.numerator,Lprev.denominator
c=[[d[s,b] for b in can] for s in (0,1)];pc=[[prev[s,b] for b in can] for s in (0,1)];ec=[[E[s,b] for b in can] for s in (0,1)]
zeros=[];fzeros=[];h=hashlib.sha256();rh=hashlib.sha256()
for i,(qr,xr) in enumerate(zip(q,X)):
 a,b=divmod(i,1001);z=int(qr);x=int(xr)
 r=ec[0][b]+ec[1][a]-g;assert r>=0
 num=T*D*x+D*z*(c[0][b]+c[1][a])-T*z*n;den=T*D*z
 pnum=T*pD*x+pD*z*(pc[0][b]+pc[1][a])-T*z*pn;pden=T*pD*z
 assert num>=0 and pnum>=0 and den>0 and pden>0 and num*pden*T==pnum*den*T+r*den*pden
 if r==0:zeros.append(i)
 if num==0:fzeros.append(i)
 h.update(f'{i}\t{num}\t{den}\n'.encode());rh.update(f'{i}\t{r}\t{T}\n'.encode())
assert zeros and g==min(ec[0])+min(ec[1])
Path('F-rows-receipt.json').write_text(json.dumps(dict(rows=len(q),R_zero_count=len(zeros),R_first_zero=zeros[0],R_zero_indices=zeros,R_sha256_unreduced_tsv=rh.hexdigest(),F_zeros=fzeros,F_sha256_unreduced_tsv=h.hexdigest(),Lprev=str(Lprev),L=str(L),g=str(F(g,T))),indent=2)+'\n')
Path('current-lower.tsv').write_text(f'{n}\t{D}\n')
with open('parent-ticks.tsv','w') as f:
 for (s,b),p in d.items():f.write(f'{s}\t{b}\t{p}\n')
with open('base-diags.tsv','w') as f:
 for k,l in enumerate(open('fiber-diags.tsv')):
  s,b,a,S,z=map(int,l.split());assert (s,b,a)==(k//73073,reps[(k//1001)%73],k%1001)
  i=a*1001+b if s==0 else b*1001+a;assert z==q[i]
  x=int(X[i]);own=d[s,b];other=c[s^1][a]
  N=T*D*(2*S+x)+D*z*(other-own)-T*z*n;den=2*T*D*z
  oldown=prev[s,b];oldother=pc[s^1][a]
  oldK=F(S,z)-F(oldown,T)+(F(x,z)+F(oldown+oldother,T)-Lprev)/2
  r=F(E[s,b]+ec[s^1][a]-g,T);assert F(N,den)==oldK-F(E[s,b],T)+r/2
  f.write(f'{s}\t{b}\t{a}\t{N}\t{den}\n')
assert k+1==146146
# Rebuild rotation and physical unsigned orbit bijection from complete masks.
mm=[r[1] for r in masks];rank={m:i for i,m in enumerate(mm)};assert len(rank)==1001
rot=np.asarray([[rank[((m<<g)|(m>>(14-g)))&16383] for g in range(14)] for m in mm],np.int64)
assert all(min(rot[a])==can[a] and int(np.argmin(rot[a]))==masks[a][3] for a in range(1001))
mapping=np.load('physical-map.npy').astype(np.int64).reshape(1001,1001);sizes=np.load('sizes.npy');rs=np.load('representatives.npy')
assert len(sizes)==71603 and np.array_equal(np.bincount(mapping.ravel()),sizes)
canon=np.minimum.reduce([rot[:,g,None]*1001+rot[None,:,g] for g in range(14)])
assert len(np.unique(canon))==71603
for g in range(14):assert np.array_equal(mapping,mapping[rot[:,g,None],rot[None,:,g]])
assert np.array_equal(canon,canon.ravel()[np.asarray([rank[int(u)]*1001+rank[int(v)] for u,v in rs])][mapping])
rot.astype('<i8').tofile('rotations.i64')
Path('orbit-receipt.json').write_text(json.dumps(dict(full=1002001,orbits=71603,rotations=14,all_rotations_verified=True),indent=2)+'\n')
