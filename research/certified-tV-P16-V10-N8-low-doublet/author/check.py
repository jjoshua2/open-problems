from pathlib import Path
from fractions import Fraction as F
from collections import Counter,defaultdict
import json,hashlib,time,resource
r=Path.cwd();d=r.parent/'tv_n8_spectral_design';t=time.monotonic()
def blob(p):
 b=p.read_bytes();return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
assert blob(d/'author-source.json')=='d5ff2ebe8f4a3e9a245d8536eb05fc0325fc3f7c'
src=json.loads((d/'author-source.json').read_text());assert src['n_sites']==16 and src['boundary']=='P' and src['params']=={'Nf':5,'V':10}
masks=[x for x in range(1<<16) if x.bit_count()==8]
assert len(masks)==12870
def pos(x,y):return (x%4)+4*(y%4)
bonds=sorted({tuple(sorted((pos(x,y),pos(x+dx,y+dy)))) for y in range(4) for x in range(4) for dx,dy in ((1,0),(0,1))})
assert len(bonds)==32
def hop(w,i,j):
 if not w&(1<<i) or w&(1<<j):return None
 s=(-1)**((w&((1<<i)-1)).bit_count());u=w^(1<<i);s*=(-1)**((u&((1<<j)-1)).bit_count());return u|(1<<j),-s
def row(w):
 h={}
 diag=10*sum(1 for i,j in bonds if (w>>i&1) and (w>>j&1))
 if diag:h[w]=diag
 for i,j in bonds:
  for a,b in ((i,j),(j,i)):
   z=hop(w,a,b)
   if z:
    x,v=z;assert x not in h;h[x]=v
 return h
R={w:row(w) for w in masks}
def trans(w,dx,dy):
 a=[pos((i%4)+dx,(i//4)+dy) for i in range(16) if w>>i&1]
 inv=sum(a[i]>a[j] for i in range(8) for j in range(i+1,8))
 return sum(1<<x for x in a),(-1)**inv
checks=[0,0]
for z,(dx,dy) in enumerate(((1,0),(0,1))):
 tr={w:trans(w,dx,dy) for w in masks};assert len({x for x,s in tr.values()})==12870
 for w in masks:
  tw,sw=tr[w]
  lhs={tr[v][0]:a*tr[v][1] for v,a in R[w].items()}
  rhs={v:a*sw for v,a in R[tw].items()}
  assert lhs==rhs
  checks[z]+=len(lhs)
c,d0=42405,23130
for dx,dy in ((1,0),(0,1)):
 assert trans(c,dx,dy)==(d0,1) and trans(d0,dx,dy)==(c,1)
trial={};prev_h={}
for line in (d/'author-trial.tsv').read_text().splitlines():
 w,q,h=map(int,line.split('\t'))
 if q:trial[w]=q
 if h:prev_h[w]=h
assert len(trial)==33 and trial[c]==30
assert trial=={c:30,**{v:-a for v,a in R[c].items() if v!=c}}
assert all((w^c).bit_count()<=2 for w in trial)
def apply(q):
 h=defaultdict(int)
 for w,a in q.items():
  for v,z in R[w].items():h[v]+=a*z
 return {v:a for v,a in h.items() if a}
ha=apply(trial);assert ha==prev_h
def trvector(q,dx,dy):
 return {trans(w,dx,dy)[0]:a*trans(w,dx,dy)[1] for w,a in q.items()}
other=trvector(trial,1,0);assert other==trvector(trial,0,1) and other[d0]==30
assert trvector(other,1,0)==trvector(other,0,1)==trial
hb=apply(other);assert hb==trvector(ha,1,0)==trvector(ha,0,1)
def dot(a,b): return sum(v*b.get(w,0) for w,v in a.items())
N=dot(trial,trial);H=dot(trial,ha);H2=dot(ha,ha)
assert (N,H,H2)==(932,-960,2432) and (dot(other,other),dot(other,hb),dot(hb,hb))==(N,H,H2)
assert dot(trial,other)==dot(trial,hb)==dot(ha,hb)==0
assert set(trial).isdisjoint(other) and set(ha).isdisjoint(hb)
parent=json.loads((d/'author-result.json').read_text());assert set(parent['checkerboards'])=={c,d0} and parent['b_min']==6 and parent['N8_masks']==12870
census={int(x.split('\t')[0]):int(x.split('\t')[1]) for x in (d/'author-census.tsv').read_text().splitlines()}
assert set(census)==set(masks)
assert {w for w,v in census.items() if v==0}=={c,d0} and min(v for v in census.values() if v)>0 and min(v for v in census.values() if v)==6
U=F(H,N);var=F(H2,N)-U*U;pole=F(11);L=U-var/(pole-U);width=U-L;above=pole-U
assert U<11 and width<=F(13,100) and above>=12
out={'scope':'retrospective auxiliary N8, no new variational optimization','source_git':blob(d/'author-source.json'),'translation_covariance_checks':checks,'directed_hops':sum(len({v:a for v,a in h.items() if v!=w}) for w,h in R.items()),'c_d_translation_signs_x_y':[1,1,1,1],'momentum_sectors':[[0,0],['pi','pi']],'trial_moments':[N,H,H2],'cross':[0,0,0],'census_size':len(census),'bmin':6,'E3_lower':'11','sector_energy_L':str(L),'sector_energy_U':str(U),'variance':str(var),'intra_pair_split_upper':str(width),'above_pair_gap_lower':str(above),'gates':True,'runtime':time.monotonic()-t,'peak_KiB':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
Path('result.json').write_text(json.dumps(out,indent=2)+'\n')
with open('translated-trial.tsv','w') as f:
 for w in sorted(set(other)|set(hb)):f.write(f'{w}\t{other.get(w,0)}\t{hb.get(w,0)}\n')
print(json.dumps(out))
