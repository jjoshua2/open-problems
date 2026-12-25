import exact_generic as source
from fractions import Fraction as F
from itertools import product
from collections import Counter
import json,hashlib,tarfile
from pathlib import Path
P=Path.cwd();tar=P.parent/(P.name+'.tar.gz')
print('archive',hashlib.sha256(tar.read_bytes()).hexdigest(),flush=True)
with tarfile.open(tar)as T:
 def get(n):return T.extractfile(P.name+'/'+n).read()
 for line in get('SHA256SUMS').decode().splitlines():
  h,name=line.split(maxsplit=1);name=name.strip().removeprefix('./');assert hashlib.sha256(get(name)).hexdigest()==h and hashlib.sha256((P/name).read_bytes()).hexdigest()==h
conf=json.load(open('three_batch.json'));layers=conf['layers']
def partner(p,o,s):
 v=list(p);v[o]+=1 if v[o]%2==s else -1;return tuple(v)
def check(t0):
 t=source.Term(t0,layers);sites=set(t0[0]);gates=[]
 for k in reversed(range(len(layers))):
  o,s=layers[k];ab=sorted({tuple(sorted((p,partner(p,o,s))))for p in sites});assert len({x for z in ab for x in z})==2*len(ab)
  sites.update(x for z in ab for x in z);gates.extend((k,z)for z in ab)
 assert tuple(t.pos)==tuple(sorted(sites));n=len(sites);ix={p:i for i,p in enumerate(t.pos)}
 assert len(gates)==len(t.gates)
 for (k,(a,b)),(k0,sg,loc,emb,mask)in zip(gates,t.gates):
  assert k==k0 and sg==sum(a)%2
  expected=tuple(2*j+h for j in (ix[a],ix[b],n+ix[a],n+ix[b])for h in (0,1));assert tuple(loc)==expected
  assert all(v==sum(1<<expected[i]for i in range(8)if z>>i&1)for z,v in enumerate(emb))
  assert emb[-1]==mask
 # Initial term explicit Hermitian Majorana expansion from physical c,c† identity; coefficients in phase-correct exponent.
 exp={}
 if t0[1]=='D':
  a=ix[t0[0][0]];u=3<<(2*a);d=3<<(2*(a+n));exp={0:1,u:1j,d:1j,u|d:-1}
 else:
  i,j=sorted(ix[p]for p in t0[0])
  for spin in (0,n):
   a,b=i+spin,j+spin
   exp[(1<<(2*a))|(1<<(2*b+1))]=-.5j
   exp[(1<<(2*a+1))|(1<<(2*b))]=.5j
 assert dict(t.H)==exp
 return n,len(gates)
# Periodic finite torus representative class labels and matching preservation under both reflections.
for L,M in [(8,10),(12,16)]:
 A=set(product(range(L),range(M)));canon=lambda p:(p[0]%L,p[1]%M)
 count=Counter()
 for p in A:
  count['D']+=1
  for o in (0,1):count[(o,p[o]%2)]+=1
  for o,s in layers:
   q=canon(partner(p,o,s));assert canon(partner(q,o,s))==p and q!=p
   for axis in (0,1):
    def reflection(p):
     r=list(p);r[axis]=1-r[axis];return canon(tuple(r))
    assert reflection(q)==canon(partner(reflection(p),o,s))
 assert count['D']==L*M and all(count[o,s]==L*M//2 for o,s in product((0,1),repeat=2))
# All 12 terms map to five by translation and lattice-axis reflection plus spin swap.
for p in product(range(2),repeat=2):
 for t0 in [([p],'D'),([p,(p[0]+1,p[1])],'K'),([p,(p[0],p[1]+1)],'K')]:
  n,g=check(t0);print('term',t0,'cone',n,'gates',g)
rows=json.load(open('registry_rows.json'))
for r in rows:
 n=F(r['instance'].split('_')[-2]);d=json.load(open(r['direct_proof']));assert F(d['n'])==n;en=sum(F(v[1])*w for v,w in zip(d['terms'],[F(1)]+[F(1,2)]*4))
 assert en==F(d['energy'][1]) and en<=F(d['upper'])==F(r['direct_upper'])
 a,b=map(F,r['anchors']);w=F(r['weight_a']);u,v=map(F,r['anchor_uppers'])
 assert w*a+(1-w)*b==n and w*u+(1-w)*v==F(r['upper'])
 # QMBL metadata hash.
 name=r['instance'].split('/')[1]+'.json';raw=(P/name).read_bytes();m=json.loads(raw)
 assert m['n_sites']=='inf'and m['boundary']=='TDL'and F(str(m['params']['n']))==n and m['params']['U']==4
 assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==r['source_blob']
 # State-class additional exact corollary, no claimed phase.
 delta=-4*(1-n)-F(r['upper']);assert delta>0
 lo,hi=0,10**12
 def ok(d):
  z=delta-4*d;return z>0 and z*z>128*n*d
 while hi-lo>1:
  a0=(lo+hi)//2
  if ok(F(a0,10**12)):lo=a0
  else:hi=a0
 d0=F(lo*99//100,10**12);assert ok(d0)
 print('TRANSFER PASS',r['instance'],'upper',r['upper'],'strict d lower',str(d0),'margin',(delta-4*d0)**2-128*n*d0,flush=True)
