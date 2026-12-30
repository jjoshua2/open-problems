from pathlib import Path
from fractions import Fraction as F
import hashlib,json,math
N=16;FULL=(1<<16)-1
def sha(n):return hashlib.sha256(Path(n).read_bytes()).hexdigest()
def blob(n):
 b=Path(n).read_bytes();return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
assert blob('source.json')=='eb29e0fec54e52b23b789d5a58da52f2e6093906'
assert blob('prior-independent-audit.md')=='790b5ce2afbbdbd8c92e9cd3e0f9cad774b738de'
src=json.loads(Path('source.json').read_text());assert src['instance_id']=='J1J2/square_16_P_0.55' and src['n_sites']==16 and src['boundary']=='P' and src['params']=={'J2':0.55}
def dump(n,data):Path(n).write_text(json.dumps(data,indent=2)+'\n')
def tsv(n,rows):Path(n).write_text(''.join('\t'.join(map(str,r))+'\n' for r in rows))
sites=[(x,y) for x in range(4) for y in range(4)]
idx=lambda x,y:4*(x%4)+(y%4)
words=[s for s in range(1<<N) if s.bit_count()==8];assert len(words)==12870
bonds=[]
for coeff,ds in [(20,[(1,0),(0,1)]),(11,[(1,1),(1,-1)])]:
 e=set(tuple(sorted((i,idx(x+dx,y+dy)))) for i,(x,y) in enumerate(sites) for dx,dy in ds)
 assert len(e)==32 and all(i!=j for i,j in e)
 bonds+= [(i,j,coeff) for i,j in sorted(e)]
assert len({(i,j) for i,j,c in bonds})==64
tsv('bonds.tsv',bonds)
def row(s):
 r={};diag=0
 for i,j,c in bonds:
  if ((s>>i)^(s>>j))&1:
   diag-=c;t=s^(1<<i)^(1<<j);assert t not in r;r[t]=2*c
  else:diag+=c
 r[s]=diag;return r
# Construct the complete group directly (not numerical census) now under reservation.
group=[]
for tx in range(4):
 for ty in range(4):
  for fx in (1,-1):
   for fy in (1,-1):
    for swap in (0,1):
     perm=tuple(idx(fx*(y if swap else x)+tx,fy*(x if swap else y)+ty) for x,y in sites)
     for flip in (0,1):group.append((perm,flip,(-1)**swap))
assert len(group)==256 and len({(p,f) for p,f,c in group})==256
def action(s,p,f):
 t=0
 while s:
  b=s&-s;s-=b;t|=1<<p[b.bit_length()-1]
 return t^FULL if f else t
# Exact symmetry covariance of geometry and literal exchange.
bmap={tuple(sorted((i,j))):c for i,j,c in bonds}
for p,f,c in group:
 assert all(bmap[tuple(sorted((p[i],p[j])))]==v for i,j,v in bonds)
maps={'A1':{},'B1':{}};reps={'A1':[], 'B1':[]};weights={'A1':{},'B1':{}}
seen=set();bad=0
for s in words:
 if s in seen:continue
 orb={};conflict=False
 for p,f,c in group:
  t=action(s,p,f);assert t.bit_count()==8
  if t in orb and orb[t]!=c:conflict=True
  orb[t]=c
 assert min(orb)==s and not seen.intersection(orb)
 seen.update(orb)
 reps['A1'].append(s);weights['A1'][s]=len(orb)
 for t in orb:maps['A1'][t]=(s,1)
 if conflict:
  bad+=1
  for t in orb:maps['B1'][t]=(s,0)
 else:
  assert orb[s]==1
  reps['B1'].append(s);weights['B1'][s]=len(orb)
  for t,c in orb.items():maps['B1'][t]=(s,c)
assert len(seen)==12870 and len(reps['A1'])==107 and len(reps['B1'])==92 and bad==15
assert sum(weights['A1'].values())==12870
# Verify full characters on all word maps under generators, including incompatible zero sectors.
gens=[(tuple(idx(x+1,y) for x,y in sites),0,1),(tuple(idx(x,y+1) for x,y in sites),0,1),
(tuple(idx(-x,y) for x,y in sites),0,1),(tuple(idx(x,-y) for x,y in sites),0,1),
(tuple(idx(y,x) for x,y in sites),0,-1),(tuple(range(16)),1,1)]
for name in ('A1','B1'):
 for s in words:
  r,c=maps[name][s]
  for p,f,sgn in gens:
   t=action(s,p,f);r2,c2=maps[name][t]
   assert r2==r and c2==c*(1 if name=='A1' else sgn)
tsv('orbit-map.tsv',[(s,*maps['A1'][s],*maps['B1'][s]) for s in words])
tsv('orbit-metric.tsv',[(name,s,weights[name][s]) for name in ('A1','B1') for s in reps[name]])
dump('census.json',dict(words=len(words),group=len(group),bonds=len(bonds),NN=32,NNN=32,A1_dim=len(reps['A1']),B1_dim=len(reps['B1']),B1_incompatible_orbits=bad,character_checks=2*len(words)*len(gens),A1_full_words=sum(weights['A1'].values()),B1_nonzero_words=sum(weights['B1'].values())))
def matrices(name):
 rr=reps[name];ix={s:i for i,s in enumerate(rr)};m=[[0]*len(rr) for s in rr]
 for i,s in enumerate(rr):
  for t,z in row(s).items():
   r,c=maps[name][t]
   if c:m[i][ix[r]]+=z*c
 g=[weights[name][r] for r in rr]
 assert all(g[i]*m[i][j]==g[j]*m[j][i] for i in range(len(rr)) for j in range(len(rr)))
 tsv(name+'-matrix.tsv',[(s,*m[i]) for i,s in enumerate(rr)])
 return m,g
