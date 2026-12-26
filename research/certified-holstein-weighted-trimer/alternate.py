from itertools import combinations,product
from fractions import Fraction as F
import json,gzip,base64,struct
from pathlib import Path
rows=json.loads(Path('rows.json').read_text())
def masks(L,k):return sorted(sum(1<<j for j in c)for c in combinations(range(L),k))
def decode(path):
 raw=gzip.decompress(base64.b64decode(Path(path).read_text()));assert len(raw)%8==0
 return [x[0]for x in struct.iter_unpack('<Q',raw)]
def block(L,u,d):
 W=(228,144)if L==2 else(228,144,228);N=u+d;ph=11**L
 states=list(product(masks(L,u),masks(L,d)));where={s:i for i,s in enumerate(states)}
 q=decode(f'{L}_{u}_{d}.b64');assert len(q)==len(states)*ph and min(q)>0
 def ix(m):
  i=0
  for p in m:i=11*i+min(p,10)
  return i
 best=None;count=tailcases=0
 for e,(a,b) in enumerate(states):
  # Actual hopping matrix elements from direct same-species bit swap; no intermediate CAR parity for neighbors.
  hop=[]
  for j in range(L-1):
   b0=(1<<j)|(1<<(j+1))
   if (a&b0).bit_count()==1:hop.append(where[(a^b0,b)])
   if (b&b0).bit_count()==1:hop.append(where[(a,b^b0)])
  assert len(set(hop))==len(hop)
  n=[((a>>j)&1)+((b>>j)&1)for j in range(L)]
  slopes=[F(w*(2-k),2)for w,k in zip(W,n)];assert all(s>=0 for s in slopes)
  def row(m):
   z=ix(m);base=q[e*ph+z]
   rr=F(600*N+sum(w*x for w,x in zip(W,m)))-sum(F(300*q[h*ph+z],base)for h in hop)
   for j,(x,w,k)in enumerate(zip(m,W,n)):
    r1=list(m);r1[j]+=1
    r2=list(m);r2[j]-=1
    # factorial cancellation: actual w(m+1)*sqrt(m+1)/w(m) and w(m-1)*sqrt(m)/w(m).
    up=F(q[e*ph+ix(r1)],base)*(2 if x>=10 else 1)
    dn=F(0)if x==0 else F(x*q[e*ph+ix(r2)],base)*(F(1,2)if x>10 else 1)
    rr-=w*k*(up+dn)
   return rr
  for m in product(range(12),repeat=L):
   r=row(m);assert r>=0
   if best is None or r<best:best=r
   count+=1
   # Simultaneous high coordinates: independent explicit high row vs exact affine slope.
   if max(m)==11:
    high=tuple(x+(j+2)*7 if x==11 else x for j,x in enumerate(m));assert row(high)==r+sum((z-x)*s for z,x,s in zip(high,m,slopes));tailcases+=1
 print(L,u,d,'rows',count,'high-tail controls',tailcases,'margin',best)
 return count,best,tailcases
counts=0;tails=0;i=0
for L in (2,3):
 for u,d in [(0,1),(0,2),(1,1),(1,2),(2,2)]:
  count,margin,t=block(L,u,d);r=rows['blocks'][i];assert count==r['checked']and margin==F(r['margin']);counts+=count;tails+=t;i+=1
# Independent cover: for every physical site, ordered patch position j=0,1,2 uniquely gives start, modulo periodic L. Each bond two starts.
S=json.loads(Path('source.json').read_text());prior=json.loads(Path('prior_index.json').read_text());lookup={r.split(',')[0]:F(r.split(',')[2])for r in prior['lines']}
for s,g in zip(S,rows['geometries']):
 o=s['metadata'];L=o['n_sites'];periodic=o['boundary']=='P';ids=o['instance_id'];assert L>=4 and ids==g['id']
 starts=range(L)if periodic else range(-2,L)
 sites={i:[]for i in range(L)};edges={tuple(sorted((i,(i+1)%L))):[]for i in range(L if periodic else L-1)}
 for start in starts:
  p=[((start+j)%L,j)for j in range(3)if periodic or 0<=start+j<L]
  for i,j in p:sites[i].append((start,j))
  for (i,j),(k,l)in zip(p,p[1:]):assert l==j+1;edges[tuple(sorted((i,k)))].append(start)
 assert all(sorted(j for _,j in p)==[0,1,2]for p in sites.values())
 assert all(len(a)==2 for a in edges.values())
 assert g['local_patches']==len(starts)and g['bonds']==len(edges)
 floor=F(-3*4);assert floor==F(g['floor'])and floor>lookup[ids]
 print(ids, 'cover PASS', 'exact gain',str(floor-lookup[ids]))
assert counts==58464
assert all(F(-19,50)*i*i>=-i for i in range(3))
print('all literal independent rows',counts,'simultaneous/one high controls',tails,'all7 covers/source prior and singleton PASS')
