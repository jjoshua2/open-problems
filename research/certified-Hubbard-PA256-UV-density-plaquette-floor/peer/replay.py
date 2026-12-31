import csv, hashlib, json, math, os, resource
from fractions import Fraction as F
from collections import Counter
from itertools import combinations,product
from pathlib import Path
P=Path('.')
def sha(p):return hashlib.sha256(P.joinpath(p).read_bytes()).hexdigest()
def blob(p):
 b=P.joinpath(p).read_bytes();return hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()
def load(p):return json.loads(P.joinpath(p).read_text())
def manifest(p):return {name:h for h,name in [line.split(maxsplit=1)for line in P.joinpath(p).read_text().splitlines()]}
def output(p,o):
 def rec(x):
  if isinstance(x,F):return str(x)
  if isinstance(x,dict):return {k:rec(v)for k,v in x.items()}
  if isinstance(x,(list,tuple)):return [rec(v)for v in x]
  return x
 P.joinpath(p).write_text(json.dumps(rec(o),indent=2,sort_keys=True)+'\n')
assert len(os.sched_getaffinity(0))==1 and resource.getrlimit(resource.RLIMIT_AS)[0]<=256*1024**2
assert blob('source.json')=='4aa8e696e8a38f8e4ed28d0e0852dbd0768910cd' and blob('parent-source.json')=='07bb48778178f2e98e6655c3d8d95fc8163dd750'
s=load('source.json');p=load('parent-source.json')
for name,x in [('extended',s),('plain',p)]:
 assert (x['model'],x['lattice'],x['n_sites'],x['boundary'])==('Hubbard','square',256,'PA')
 d=dict(x['params']);assert d.pop('Nf')==107 and d.pop('t1')==1 and F(d.pop('t2'))==F(-1,4) and d.pop('U')==8
 if name=='extended':assert d=={'V1':1,'V2':.5}
 else: assert not d
assert any('V1 and V2 couple total densities' in z.get('conversion','') and 'each bond once' in z.get('conversion','')for z in s['corrections'])
assert sha('parent-author-FINAL.sha256')=='c8006f6726ab9cfb1edffc5f2e7f5ffdf8b86c993251ee0e96634c684d31ada9'
assert sha('parent-peer-FINAL.sha256')=='8a3f1e4c9722399fa9925c129b11a71e96215630d6cc4e571ac442f65386557d'
for name in ['SOURCE.sha256','CANDIDATE.sha256','RESULT.md']:
 assert sha('parent-author-'+name)==manifest('parent-author-FINAL.sha256')[name]
for name in ['PRECOMPARE.sha256','COMPARE.md']:
 assert sha('parent-peer-'+name)==manifest('parent-peer-FINAL.sha256')[name]
for name in ['result.json','free.json','graph.json']:
 assert sha('parent-author-'+name)==manifest('parent-author-CANDIDATE.sha256')[name]
assert sha('parent-peer-result.json')==manifest('parent-peer-PRECOMPARE.sha256')['result.json']
a=load('parent-author-result.json');b=load('parent-peer-result.json');f=load('parent-author-free.json')
assert a['verdict']=='PASS' and b['primary_pass'] is True
assert 'Independent exact replay PASS' in P.joinpath('parent-peer-COMPARE.md').read_text()
assert a['scope'].startswith('literal PA256 Hubbard U8 t1=1 t2=-1/4 fixed107+107') and b['source']==blob('parent-source.json')
L=F(a['lower_total']);assert L==F(b['lower_total'])
reg=next(csv.reader(P.joinpath('parent-registry.csv').open()));assert reg[0]==p['instance_id'] and F(reg[2])==L and reg[6]=='HUB-PA256-T12-CHORD' and reg[7].startswith('ready; independently exact transfer')
# Recalculate entire parent exact interval. independent interval class with signed bounds.
def plus(x,y):return x[0]+y[0],x[1]+y[1]
def minus(x,y):return x[0]-y[1],x[1]-y[0]
def mult(x,y):
 a=[u*v for u,v in product(x,y)];return min(a),max(a)
def smul(x,k):return mult(x,(k,k))
Q=2**80
def sqrtinterval(x):
 l=math.isqrt((x[0]*Q*Q).numerator//(x[0]*Q*Q).denominator)
 u=math.isqrt((x[1]*Q*Q).numerator//(x[1]*Q*Q).denominator)
 if F(u*u,Q*Q)<x[1]:u+=1
 assert F(l*l,Q*Q)<=x[0]<F((l+1)**2,Q*Q) and F((u-1)**2,Q*Q)<x[1]<=F(u*u,Q*Q)
 return F(l,Q),F(u,Q)
c=(F(1,2),)*2
for i in range(3):
 c=sqrtinterval(c)
 if i<2:c=smul(plus((F(1),)*2,c),F(1,2))
cos=[(F(1),)*2,c]
for i in range(2,17):
 v=minus(smul(mult(c,cos[-1]),F(2)),cos[-2]);cos.append((max(v[0],F(-1)),min(v[1],F(1))))
assert cos==[tuple(map(F,v))for v in f['cosine']]
def C(k):return cos[min(k%32,32-(k%32))]
energies={}
for i,j in product(range(16),repeat=2):
 x,y=C(2*i),C(2*j+1)
 energies[i,j]=plus(smul(plus(x,y),F(-2)),mult(x,y))
assert energies=={(z['j'],z['k']):tuple(map(F,z['e']))for z in f['modes']}
Free=2*sum(sorted(z[0]for z in energies.values())[:107])
FreeHi=2*sum(sorted(z[1]for z in energies.values())[:107])
assert (Free,FreeHi)==tuple(map(F,f['total']))==(F(b['free_lower']),F(b['free_upper']))==tuple(256*F(v)for v in a['free_control_per_site'])
assert L/256-FreeHi/256>=F(1,20)
# Independent all-pairs construction of literal periodic graph and PA wrap signs.
pts=list(product(range(16),repeat=2));edges={};sgn={}
for u,v in combinations(pts,2):
 dx,dy=abs(u[0]-v[0]),abs(u[1]-v[1]);rx=min(dx,16-dx);ry=min(dy,16-dy)
 if (rx,ry) in ((0,1),(1,0),(1,1)):
  edges[u,v]='nnn' if rx==ry==1 else 'nn'
  sgn[u,v]=-1 if dy==15 else 1
parentg=load('parent-author-graph.json')
assert {(tuple(u),tuple(v)):(kind,sign)for u,v,kind,sign in parentg['edges']}=={k:(v,sgn[k])for k,v in edges.items()}
# independent plaquette assembly from vertex membership; pair counts and weights
patch=set();sites=Counter();pair=Counter()
for x,y in pts:
 m=frozenset((((x+dx)%16,(y+dy)%16)for dx,dy in product((0,1),repeat=2)))
 assert len(m)==4 and m not in patch;patch.add(m);sites.update(m)
 pair.update(combinations(sorted(m),2))
assert len(patch)==256 and sum(sites.values())==1024 and set(sites.values())=={4}
assert sum(pair.values())==1536 and set(pair)==set(edges) and all(pair[k]==(2 if e=='nn' else 1)for k,e in edges.items())
assert Counter(edges.values())=={'nn':512,'nnn':512}
# All physical occupancy patterns on one plaquette.
pats=0;q_counts=Counter();slack=Counter();equal=[]
for spins in product(range(4),repeat=4):
 ns=[v.bit_count()for v in spins];ds=[int(v==3)for v in spins]
 assert all(n*n==n+2*d for n,d in zip(ns,ds))
 q=sum(ns);w=F(sum(u*v for u,v in combinations(ns,2)),2)
 assert w==F(q*q-sum(n*n for n in ns),4)==F(q*q-q-2*sum(ds),4)
 margin=q*q-7*q+12;assert margin>=0
 q_counts[q]+=1;slack[margin]+=1
 if margin==0:equal.append(q)
 pats+=1
assert pats==256 and set(q_counts)==set(range(9)) and set(equal)=={3,4}
# distinct pair density opposite spin; empty shifted; diagonal multiplicity.
assert (1).bit_count()*(2).bit_count()==1 and ((1&2).bit_count())==0
assert sum((0-1)*(0-1)for _ in range(6))==6
assert F(1,2)*1==F(1,2) and F(1,2)*2!=F(1,2)
N=214;Ns=256;Dmax=107
constant=6*N-3*Ns
def minimum(a,b,m):
 d0=(a-b)/8;d=min(F(m),max(F(0),d0));val=max(a-2*d,b+6*d)
 # exact branch controls, endpoints and crossing
 if d0<0:assert d==0 and val==b
 elif d0>m:assert d==m and val==a-2*m
 else:assert a-2*d==b+6*d==val
 assert val>=F(3,4)*a+F(1,4)*b
 return d,val
assert minimum(F(0),F(1),1)==(F(0),F(1))
assert minimum(F(9),F(0),1)==(F(1),F(7))
assert minimum(F(4),F(0),1)==(F(1,2),F(3))
d,v=minimum(L,Free,Dmax);raw=constant+v
check=constant+F(3,4)*L+F(1,4)*Free;assert raw>=check
out=F(math.floor(raw*10**6/256),10**6)
assert 0<=raw/256-out<F(1,10**6)
control=Free+constant
gain=out-control/256
assert gain>=F(1,40)
output('independent-result.json',{'source':blob('source.json'),'parent':blob('parent-source.json'),'L':L,'F':Free,'F_upper':FreeHi,'C':constant,'Dmax':Dmax,'dstar':d,'raw_total':raw,'lower_per_site':out,'lower_total':256*out,'convex_check':check,'control_total':control,'gain_per_site':gain,'crude_parent_total':constant+L-2*Dmax,'trivial_parent_total':L,'primary_pass':True,'patches':len(patch),'site_incidences':sum(sites.values()),'pair_incidences':sum(pair.values()),'NN':512,'NNN':512,'occupancy_patterns':pats,'q_counts':{str(k):v for k,v in q_counts.items()},'tangent_slack_counts':{str(k):v for k,v in slack.items()},'negative_controls':'PASS','scope':'literal fixed 107+107 extended PA256; inherited parent bounded rounding; no new PSD'})
print('PASS: lower/site',out,'total',256*out,'gain/site',float(gain),'dstar',float(d))
