"""Independent full-spin exact integer min-plus replay, no balanced-spin shortcut."""
from pathlib import Path
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
import json,hashlib,numpy as np
from replay_atomic_tables import replay as verify_table
ROOT=Path(__file__).resolve().parent
symbols='H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn'.split()
S=10**9;R=10**12
def require(x,ctx):
 if not x:raise ValueError(ctx)
def rsqrt(x,inv=False):
 y=R*R/x if inv else R*R*x
 lo,hi=0,1
 while hi*hi<=y:hi*=2
 while hi-lo>1:
  mid=(lo+hi)//2
  if mid*mid<=y:lo=mid
  else:hi=mid
 require(lo*lo<=y<hi*hi,'root')
 return Q(lo if inv else hi,R)
def series(x,n):return sum(((-1)**j*x**(2*j+1)/Q(2*j+1) for j in range(n)),Q(0))
require((16*series(Q(1,5),9)-4*series(Q(1,239),4))**2<Q(987,100),'Machin pi square')
tables=json.load(open(ROOT/'atom_tables.json'));manifest={x['path'].split('/')[-1]:x['sha'] for x in json.load(open(ROOT/'source_manifest.json')) if x['check']}
@lru_cache(None)
def cumulative(z,k):
 # Build each complete radial/degeneracy witness spectrum from exact endpoints,
 # not from transmitted short cumulative arrays.
 bare=sorted(-Q(z*z,2*m*m) for m in range(1,k+1) for _ in range(m*m))
 def prefix(a):
  s=[Q(0)]
  for x in a[:k]:s.append(s[-1]+x)
  return s
 out=[(prefix(bare),Q(0))]
 for w in tables.get(str(z),[]):
  require(w['Z']==z,'charge')
  spec=[Q(v) for l,j,v,_ in w['levels'] for i in range(2*l+1)]
  spec=sorted(spec+[-Q(z*z,50)]*k)
  out.append((prefix(spec),Q(w['constant'])))
 return out
def local_matrix(Z,M,U,D,cross):
 spec=cumulative(Z,max(U,D));N=U+D
 out=np.zeros((U+1,D+1),dtype=np.int64)
 for u in range(U+1):
  for d in range(D+1):
   val=(max(s[u]+s[d]+c for s,c in spec)-(u+d)*cross)*S
   v=val.numerator//val.denominator
   require(abs(v)<2**55,'bounded integer')
   out[u,d]=v
 return out
def replay(w):
 id=w['id'];f=ROOT/'official'/(id.split('/')[-1]+'.json')
 data=f.read_bytes();sha=hashlib.sha1(f'blob {len(data)}'.encode()+b'\0'+data).hexdigest();require(sha==manifest[f.name]==w['source_sha'],'official blob')
 m=json.loads(data,parse_float=Q);p=m['params']
 require(m['instance_id']==id and m['model']=='Molecule' and m['boundary']=='O' and m['lattice']=='molecule','scope')
 require(not any(p.get(k) for k in ('variant','pseudopotential','frozen_core')) and p['basis']==w['basis'],'all-electron')
 Z=[symbols.index(a['el'])+1 for a in p['geometry']];X=[list(map(Q,a['r'])) for a in p['geometry']]
 U,D=p['N_up'],p['N_dn'];N=U+D;require(N==m['n_electrons']==w['N'] and [U,D]==w['spins'] and sum(Z)-N==p['charge'] and sum(Z)==w['Z'] and m['n_sites']==len(Z),'charge/spins')
 vec=list(map(Q,w['vec']));norm2=sum(x*x for x in vec);require(norm2>0,'projection vector');norm=rsqrt(norm2)
 s=[sum(x*y for x,y in zip(vec,r)) for r in X];order=sorted(range(len(s)),key=lambda i:(s[i],i));frac=Q(w['p']);cuts=w['cuts']
 require(cuts==sorted(set(cuts)) and min(cuts)>0 and max(cuts)<len(Z) and 0<frac<Q(1,2),'cuts')
 strips=[]
 for j in cuts:
  a,b=s[order[j-1]],s[order[j]];require(a<b,'gap')
  strips.append((a+frac*(b-a),b-frac*(b-a)))
 require(all(r<l for (_,r),(l,_) in zip(strips,strips[1:])),'disjoint strips')
 loss=Q(987,100)*norm2*N/(8*min((r-l)**2 for l,r in strips))
 nuclear=sum(Z[i]*Z[j]*rsqrt(sum((x-y)**2 for x,y in zip(X[i],X[j])),True) for i,j in combinations(range(len(Z)),2))
 g=[0,*cuts,len(Z)];regions=[]
 for j,(a,b) in enumerate(zip(g,g[1:])):
  indices=order[a:b];zc=sum(Z[i] for i in indices);c=Q(0)
  for i in order:
   if i in indices:continue
   distance=strips[j-1][0]-s[i] if s[i]<s[indices[0]] else s[i]-strips[j][1]
   require(distance>0,'external projection separation');c+=Z[i]*norm/distance
  row=w['groups'][j]
  require(indices==row['indices'] and zc==row['Z'] and c==Q(row['cross_upper']),'cluster data')
  mat=local_matrix(zc,N,U,D,c)
  require(all(int(mat[n//2,n-n//2])==x for n,x in enumerate(row['cost_int'])),'balanced total table replay')
  regions.append(mat)
 require(len(regions)*max(int(np.abs(a).max()) for a in regions)<2**59,'int64 range')
 # Exact integer min-plus convolution over every possible local (up,down) assignment.
 # No use of the balanced-population proof used in the generator.
 state=regions[0]
 for reg in regions[1:]:
  nxt=np.full_like(state,2**60)
  for u in range(U+1):
   for d in range(D+1):
    np.minimum(nxt[u:,d:],state[:U+1-u,:D+1-d]+reg[u,d],out=nxt[u:,d:])
  state=nxt
 mi=int(state[U,D]);require(mi==w['min_cost_integer'],'full 2D spin allocation exact minimum')
 total=Q(mi,S)-loss+nuclear
 require(norm2==Q(w['norm_square']) and norm==Q(w['norm_upper']) and strips==[tuple(map(Q,a)) for a in w['strips']],'projection endpoints')
 require(loss==Q(w['loss_total_upper']) and nuclear==Q(w['nuclear_lower']) and total==Q(w['lower_total']) and total/N==Q(w['lower_per_electron']),'total and units')
 united=cumulative(sum(Z),max(U,D))[0][0];base=united[U]+united[D]+nuclear
 require(base==Q(w['united_bare_total']) and total-base==Q(w['gain_from_bare_total']) and total>base,'strict baseline improvement')
 return len(regions),N
if __name__=='__main__':
 cc=0;nt=0
 for z,ts in tables.items():
  for w in ts:require(int(z)==w['Z'],'spectral table key');cc+=verify_table(w);nt+=1
 print('PASS',nt,'atomic spectral tables',cc,'determinant checks',flush=True)
 rows=json.load(open(ROOT/'certified.json'));seen=set();rc=0
 for row in rows:
  require(row['id'] not in seen,'duplicate');seen.add(row['id']);k,n=replay(row);rc+=k
  print('PASS',row['id'],n,'electrons',k,'slabs, full-spin exact minimum',flush=True)
 require(len(seen)==len(manifest),'all advertised source inputs')
 print('PASS',len(rows),'molecular witnesses',rc,'local region allocations; source hashes and total/spin normalization')
