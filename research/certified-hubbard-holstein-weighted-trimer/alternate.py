from itertools import combinations,product
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import json,gzip,base64,struct
P={'u04g05':('0.4','0.5','0.5','0.5','0.75','-0.425','-0.26',2),'u04g061':('0.4','0.5','0.612373','0.8','0.85','-0.635','-0.365',3),'u08g059':('0.8','0.5','0.591609','0.6','0.77','-0.503','-0.305',3)}
params={k:(*map(F,v[:7]),v[7])for k,v in P.items()}
rows=json.loads(Path('rows.json').read_text())
def masks(L,k):return sorted(sum(1<<j for j in c)for c in combinations(range(L),k))
def decode(path):
 raw=gzip.decompress(base64.b64decode(Path(path).read_text()));assert len(raw)%8==0
 return [x[0]for x in struct.iter_unpack('<Q',raw)]
def block(group,L,u,d,M):
 U,w,g,a,mid,l3,l2,R=params[group];ell=l3 if L==3 else l2;mu=U/2-2*g*g/w
 W=[(1-mid)/2,mid,(1-mid)/2][:L];ph=(M+1)**L
 states=list(product(masks(L,u),masks(L,d)));where={s:i for i,s in enumerate(states)}
 q=decode(f'{group}_{L}_{u}_{d}_{M}.b64');assert len(q)==len(states)*ph and min(q)>0
 def ix(m):
  i=0
  for p in m:i=(M+1)*i+min(p,M)
  return i
 best=None;count=tailcases=0
 for e,(A,B) in enumerate(states):
  hop=[]
  for j in range(L-1):
   b0=(1<<j)|(1<<(j+1))
   if (A&b0).bit_count()==1:hop.append(where[(A^b0,B)])
   if (B&b0).bit_count()==1:hop.append(where[(A,B^b0)])
  assert len(set(hop))==len(hop)
  n=[((A>>j)&1)+((B>>j)&1)for j in range(L)]
  D=[((A&B)>>j)&1 for j in range(L)]
  electronic=sum(t*(U*d0-mu*n0)for t,d0,n0 in zip(W,D,n))
  slopes=[t*(w-g*k/R)for t,k in zip(W,n)];assert all(s>=0 for s in slopes)
  def row(m):
   z=ix(m);base=q[e*ph+z];rr=electronic-ell+sum(t*w*x for t,x in zip(W,m))-sum(a*F(q[h*ph+z],2*base)for h in hop)
   for j,(x,t,k)in enumerate(zip(m,W,n)):
    r1=list(m);r1[j]+=1;r2=list(m);r2[j]-=1
    up=F(q[e*ph+ix(r1)],base)*(R if x>=M else 1)
    dn=F(0)if x==0 else F(x*q[e*ph+ix(r2)],base)*(F(1,R)if x>M else 1)
    rr-=t*g*k*(up+dn)
   return rr
  for m in product(range(M+2),repeat=L):
   r=row(m);assert r>=0
   if best is None or r<best:best=r
   count+=1
   if max(m)==M+1:
    high=tuple(x+(j+2)*7 if x==M+1 else x for j,x in enumerate(m));assert row(high)==r+sum((z-x)*s for z,x,s in zip(high,m,slopes));tailcases+=1
 print(group,L,u,d,'rows',count,'high-tail controls',tailcases,'margin',best,flush=True)
 return count,best,tailcases
count=tails=0
for r in rows['blocks']:
 n,m,t=block(r['group'],r['L'],r['u'],r['d'],r['M']);assert n==r['rows']and m==F(r['margin']);count+=n;tails+=t
# Exact PH constant and n coefficients under oscillator affine reflection: transform at all literal on-site occupancies.
for group,(U,w,g,a,mid,l3,l2,R)in params.items():
 mu=U/2-2*g*g/w
 for nu,nd in product((0,1),repeat=2):
  n=nu+nd;D=nu*nd;n1=2-n;D1=(1-nu)*(1-nd)
  orig_coeff=(w,g*n,U*D-mu*n)
  after=(w,2*g-g*n1,4*g*g/w-4*g*g*n1/w+U*D1-mu*n1)
  assert after==orig_coeff
  assert U*D-mu*n-g*g*n*n/w>=0
 # all species ranks reduce by particle hole and swap
 for L in (2,3):
  reps={(0,0),(0,1),(0,L),(1,1)}|({(0,2),(1,2)}if L==3 else set())
  for a0,b0 in product(range(L+1),repeat=2):
   orb={(a0,b0),(b0,a0),(L-a0,L-b0),(L-b0,L-a0)}
   assert len(reps&orb)==1
 print(group,'literal PH affine coefficient/singleton/full species orbit PASS')
# Different exact pi bracket and cosine Taylor deg32 upper (remainder sign negative).
def atan(x,n):
 s=sum((-1)**j*x**(2*j+1)/F(2*j+1)for j in range(n));t=s+(-1)**n*x**(2*n+1)/F(2*n+1);return min(s,t),max(s,t)
a,b=atan(F(1,2),70);c,d=atan(F(1,3),50);PI=4*(a+c);PU=4*(b+d)
assert F(314159,100000)<PI<PU<F(314160,100000)
def cosU(x):
 assert 0<=x<F(2);return sum((-1)**j*x**(2*j)/factorial(2*j)for j in range(17))
def kinetic(L,B):
 if B=='A':
  # sort absolute odd momenta in units pi/L modulo 2L, fill L/2 per species.
  allq=sorted(min(2*j+1,2*L-(2*j+1))for j in range(L))
  q=allq[:L//2];assert q==[2*j+1 for j in range(L//4)for _ in range(2)] and q[-1]<allq[L//2]
  return -4*sum(cosU(F(j,L)*PI)for j in q)
 assert B=='O';return -4*sum(cosU(F(j,L+1)*PI)for j in range(1,L//2+1))
def floor(x,den):return F(x.numerator*den//x.denominator,den)
S=json.loads(Path('source.json').read_text());prior=json.loads(Path('prior_index.json').read_text());lookup={r.split(',')[0]:F(r.split(',')[1])for r in prior['lines']}
for s,r in zip(S,rows['rows']):
 o=s['metadata'];L=o['n_sites'];B=o['boundary'];p=o['params'];ids=o['instance_id'];assert ids==r['id']
 group=next(k for k,v in params.items()if v[0]==F(str(p['U']))and 0<=v[2]-F(str(p['g']))<F(1,100000))
 U,w,g,a,mid,l3,l2,R=params[group];mu=U/2-2*g*g/w;assert mu==F(r['mu'])
 starts=range(L)if B=='A'else range(-2,L);site={i:[]for i in range(L)};edge={tuple(sorted((i,(i+1)%L))):0 for i in range(L if B=='A'else L-1)};C={1:0,2:0,3:0}
 for start in starts:
  patch=[((start+j)%L,j)for j in range(3)if B=='A'or 0<=start+j<L];C[len(patch)]+=1
  for i,j in patch:site[i].append(j)
  for (i,j),(k,l)in zip(patch,patch[1:]):assert l==j+1;edge[tuple(sorted((i,k)))]+=1
 assert all(sorted(x)==[0,1,2]for x in site.values())and all(x==2 for x in edge.values())
 assert C=={int(k):v for k,v in r['patches'].items()}
 K=kinetic(L,B);assert K>=F(r['kinetic_lower'])
 total=C[3]*l3+C[2]*l2+mu*L+(1-a)*K
 lo=F(r['per_site']);assert lo*L==F(r['total'])and lo<=total/L and lo>lookup[ids]
 assert floor(total/L,10**9)>=lo
 print(ids,'cover/rank/alternate exact floor PASS',str(lo),'gain',str(lo-lookup[ids]))
assert count==127008
print('independent all',count,'rows and',tails,'high-tail controls, all18 representative blocks, 9 source/geometry/kinetic/strict gains PASS')
