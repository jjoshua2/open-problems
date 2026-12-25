"""Independent exact geometry/arbitrary-direction tree IMS + full-spin integer allocation replay."""
from pathlib import Path
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
import json,hashlib,math,numpy as np
ROOT=Path(__file__).resolve().parent
S=10**9;R=10**12
symbols='H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn'.split()
def check(x,msg):
 if not x:raise ValueError(msg)
def root(x,inv=False):
 y=R*R/x if inv else R*R*x
 a,b=0,1
 while b*b<=y:b*=2
 while b-a>1:
  m=(a+b)//2
  if m*m<=y:a=m
  else:b=m
 check(a*a<=y<b*b,'root enclosure')
 return Q(a if inv else b,R)
def root_floor(x):
 y=R*R*x;a,b=0,1
 while b*b<=y:b*=2
 while b-a>1:
  m=(a+b)//2
  if m*m<=y:a=m
  else:b=m
 check(a*a<=y<b*b,'lower root')
 return Q(a,R)
def series(x,n):return sum(((-1)**j*x**(2*j+1)/Q(2*j+1) for j in range(n)),Q(0))
check((16*series(Q(1,5),9)-4*series(Q(1,239),4))**2<Q(987,100),'Machin pi square')
refs={x['path'].split('/')[-1]:x['sha'] for x in json.load(open(ROOT/'source_manifest.json')) if x['check']}
tables=json.load(open(ROOT/'active_tables.json'))
@lru_cache(None)
def cum(z,k):
 def pref(v):
  out=[Q(0)]
  for x in v[:k]:out.append(out[-1]+x)
  return out
 out=[(pref(sorted(-Q(z*z,2*m*m) for m in range(1,k+1) for _ in range(m*m))),Q(0))]
 for w in tables.get(str(z),[]):
  vals=sorted(list(map(Q,w['levels']))+[Q(w['tail'])]*k)
  out.append((pref(vals),Q(w['constant'])))
 return out
def matrix(z,U,D,cross):
 t=cum(z,max(U,D));a=np.empty((U+1,D+1),dtype=np.int64)
 for u in range(U+1):
  for d in range(D+1):
   x=S*(max(s[u]+s[d]+c for s,c in t)-(u+d)*cross);val=x.numerator//x.denominator
   check(abs(val)<2**55,'int64 floor range');a[u,d]=val
 return a
def replay(w):
 id=w['id'];f=ROOT/'official'/(id.split('/')[-1]+'.json');raw=f.read_bytes()
 sha=hashlib.sha1(f'blob {len(raw)}'.encode()+b'\0'+raw).hexdigest();check(sha==refs[f.name]==w['source_sha'],'source')
 m=json.loads(raw,parse_float=Q);p=m['params'];check(m['instance_id']==id and m['model']=='Molecule' and m['lattice']=='molecule' and m['boundary']=='O' and not any(p.get(k) for k in ('variant','frozen_core','pseudopotential')),'Hamiltonian')
 Z=[symbols.index(a['el'])+1 for a in p['geometry']];X=[list(map(Q,a['r'])) for a in p['geometry']]
 U,D=p['N_up'],p['N_dn'];N=U+D;check(N==w['N']==m['n_electrons'] and [U,D]==w['spins'] and sum(Z)==w['Z'] and sum(Z)-N==p['charge'] and w['basis']==p['basis'],'charge spin basis')
 # Rebuild tree as a map of split-group to node. Traverse recursively, not chronological generator.
 nodes={tuple(x['group']):x for x in w['nodes']};check(len(nodes)==len(w['nodes']),'unique tree split groups')
 leaves={tuple(x['group']):x for x in w['leaves']};check(len(leaves)==len(w['leaves']),'unique leaves')
 used_nodes=set();used_leaves=set();mats=[];maxP=Q(0);coverage=[]
 def visit(group,path):
  nonlocal maxP
  if group in nodes:
   x=nodes[group];used_nodes.add(group)
   v=tuple(x['vec']);check(math.gcd(*[abs(t) for t in v])==1 and next(t for t in v if t)>0,'primitive direction')
   norm2=sum(t*t for t in v);norm=root(Q(norm2));s=[sum(Q(a)*b for a,b in zip(v,r)) for r in X]
   order=sorted(group,key=lambda i:(s[i],i));k=x['k'];check(0<k<len(group),'interior cut')
   a,b=Q(x['p']),Q(x['q']);gap=s[order[k]]-s[order[k-1]];check(0<a and 0<b and a+b<1 and gap>0,'separating gap')
   l=s[order[k-1]]+a*gap;r=s[order[k]]-b*gap
   L,R=tuple(sorted(order[:k])),tuple(sorted(order[k:]));cost=Q(987,100)*norm2*N/(8*(r-l)**2)
   check(L==tuple(x['left']) and R==tuple(x['right']) and norm2==Q(x['norm_square']) and norm==Q(x['norm_upper']) and [l,r]==list(map(Q,x['strip'])) and cost==Q(x['penalty_total_upper']),'node geometry')
   visit(L,path+[(v,l,r,0,norm,s,cost,x['index'])]);visit(R,path+[(v,l,r,1,norm,s,cost,x['index'])]);return
  check(group in leaves,'complete tree branch');used_leaves.add(group);coverage.extend(group);ref=leaves[group]
  check([[j,side] for _,_,_,side,_,_,_,j in path]==ref['path'],'leaf path')
  z=sum(Z[i] for i in group);check(z==ref['Z'],'cluster nuclear charge')
  dist={}
  for i in range(len(Z)):
   if i in group:continue
   d=max([(s[i]-r if side==0 else l-s[i])/norm for _,l,r,side,norm,s,_,_ in path]+[Q(0)])
   check(d>0,'strict separating ancestor');dist[str(i)]=d
  # Optionally strengthen a projection by summing nonnegative multiples of
  # valid signed halfspace constraints. Verify the submitted rational dual,
  # rather than solving the generator's Gram system.
  if 'dual_distance_witnesses' in ref:
   check(dist=={k:Q(v) for k,v in ref['single_projection_distance_lower'].items()},'single projection distances')
   P={j:(v,l,r,side,s) for v,l,r,side,norm,s,_,j in path}
   for i,wi in ref['dual_distance_witnesses'].items():
    check(i in dist,'outside nucleus dual')
    ns=wi['nodes'];lam=list(map(Q,wi['weights']));check(len(ns)==len(lam) and len(ns)==len(set(ns)) and all(k in P for k in ns) and all(t>=0 for t in lam) and any(lam),'dual support')
    h=Q(0);B=[Q(0)]*3
    for j,a in zip(ns,lam):
     v,l,r,side,s=P[j];g=l-s[int(i)] if side else s[int(i)]-r
     check(g>0,'dual separating inequality')
     h+=a*g
     for k in range(3): B[k]+=a*v[k]*(1 if side else -1)
    bb=sum(x*x for x in B);check(bb>0 and h>0,'nonzero dual')
    d2=h*h/bb;check(d2==Q(wi['squared_bound']),'dual squared distance')
    val=root_floor(d2);check(val>dist[i],'strict dual distance improvement');dist[i]=val
  check(dist=={k:Q(v) for k,v in ref['distance_lower'].items()},'outside distances')
  cross=sum(Z[int(i)]/d for i,d in dist.items());check(cross==Q(ref['cross_upper']),'cross nuclear attraction')
  # For every projection direction, transition strips on this leaf path must be disjoint.
  # Their derivatives can be nonzero at only one strip; different directions summed.
  dirs={}
  for v,l,r,side,norm,s,P,j in path:dirs.setdefault(v,[]).append((l,r,P))
  pen=Q(0)
  for _,intervals in dirs.items():
   for x,y in combinations(intervals,2):check(x[1]<y[0] or y[1]<x[0],'parallel strip disjointness')
   pen+=max(x[2] for x in intervals)
  check(pen==Q(ref['penalty_total_upper']),'branch kinetic penalty');maxP=max(maxP,pen)
  mat=matrix(z,U,D,cross);check(all(int(mat[n//2,n-n//2])==val for n,val in enumerate(ref['cost_int'])),'balanced entries')
  mats.append(mat)
 visit(tuple(range(len(Z))),[])
 check(set(nodes)==used_nodes and set(leaves)==used_leaves and sorted(coverage)==list(range(len(Z))),'full tree/coverage')
 check(len(mats)*max(int(np.abs(a).max()) for a in mats)<2**59,'bounded int64 convolution')
 # Full fixed-spin 2D convolution of every occupancy, independent of balanced theorem.
 state=mats[0]
 for mat in mats[1:]:
  nxt=np.full_like(state,2**60)
  for u in range(U+1):
   for d in range(D+1):
    np.minimum(nxt[u:,d:],state[:U+1-u,:D+1-d]+mat[u,d],out=nxt[u:,d:])
  state=nxt
 minimum=int(state[U,D]);nn=sum(Z[i]*Z[j]*root(sum((x-y)**2 for x,y in zip(X[i],X[j])),True) for i,j in combinations(range(len(Z)),2))
 total=Q(minimum,S)-maxP+nn
 check(minimum==w['min_cost_integer'] and maxP==Q(w['loss_total_upper']) and nn==Q(w['nuclear_lower']) and total==Q(w['lower_total'])==N*Q(w['lower_per_electron']),'integer minimum/energy units')
 return total,len(mats)
def main():
 a=json.load(open(ROOT/'certified.json'));b={w['id']:w for w in json.load(open(ROOT/'ablation.json'))};c={w['id']:w for w in json.load(open(ROOT/'single_projection_certified.json'))}
 for w in a:
  x,k=replay(w);y,_=replay(b[w['id']]);z,_=replay(c[w['id']]);check(z==Q(w['single_projection_lower_total']) and x-z==Q(w['dual_distance_gain_total']) and x>=z,'dual improvement ablation');check(x>Q(w['old_lower_total']) and x-Q(w['old_lower_total'])==Q(w['gain_total']) and x-y==Q(w['geometry_gain_total']) and y==Q(w['same_cuts_new_tables_lower_total']) and x>y,'strict improvement and exact ablation')
  print('PASS',w['id'],k,'adaptive leaves, full-spin minimum and parallel ablation',flush=True)
 print('PASS',len(a),'dual adaptive,',len(b),'parallel ablation and',len(c),'single-projection adaptive exact witnesses')
if __name__=='__main__':main()
