"""Independent exact two-slab molecular lower proof. No NumPy, SciPy or floats."""
import hashlib,json
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
from itertools import combinations
from replay_atomic_tables import replay as replay_table
ROOT=Path(__file__).resolve().parent
symbols='H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn'.split()
def check(x,why):
 if not x:raise ValueError(why)
def bsearch_root(x,S,reciprocal=False):
 y=S*S/x if reciprocal else S*S*x
 # independently binary search integer square root, no isqrt.
 l,h=0,1
 while h*h<=y:h*=2
 while h-l>1:
  m=(l+h)//2
  if m*m<=y:l=m
  else:h=m
 check(l*l<=y<h*h,'root enclosure')
 return Q(l if reciprocal else h,S)
def verifyPi():
 # Independent use of rational 355/113 upper, verify via 9 and 4 terms Machin.
 def series(x,n):
  return sum(((-1)**k*x**(2*k+1)/Q(2*k+1) for k in range(n)),Q(0))
 piHi=16*series(Q(1,5),9)-4*series(Q(1,239),4)
 check(piHi<Q(355,113) and Q(355,113)**2<Q(987,100),'pi upper')
verifyPi()
def parse(id,manifest):
 f=ROOT/'official'/(id.split('/')[-1]+'.json')
 b=f.read_bytes();sha=hashlib.sha1(f'blob {len(b)}'.encode()+b'\0'+b).hexdigest();ref=manifest[id]
 check(sha==ref['source_sha'] and ref['source_commit']=='8f93cdc52874c5da118c520485f6ce9b5d2eda16','pinned source')
 m=json.loads(b,parse_float=Q);p=m['params']
 check(m['boundary']=='O' and m['model']=='Molecule' and m['lattice']=='molecule' and m['instance_id']==id,'scope')
 check(not any(p.get(k) for k in ('variant','frozen_core','pseudopotential')),'all-electron')
 Z=[symbols.index(a['el'])+1 for a in p['geometry']]
 X=[list(map(Q,a['r'])) for a in p['geometry']];U,D=p['N_up'],p['N_dn']
 check(U+D==m['n_electrons'] and sum(Z)-U-D==p['charge'],'N and charge')
 return sha,Z,X,U,D
def replay(w,manifest,tables):
 id=w['id'];sha,Z,X,U,D=parse(id,manifest);N=U+D
 v=list(map(Q,w['vec']));norm2=sum(x*x for x in v);norm=bsearch_root(norm2,10**12)
 check(norm2>0,'direction')
 s=[sum(a*b for a,b in zip(v,x)) for x in X];order=sorted(range(len(s)),key=lambda i:(s[i],i))
 k=w['k'];left,right=order[:k],order[k:];a,b=Q(w['p']),Q(w['q'])
 delta=s[right[0]]-s[left[-1]];l=s[left[-1]]+a*delta;r=s[right[0]]-b*delta
 check(delta>0 and 0<a and 0<b and l<r,'cut')
 AL=sum(Q(Z[i])*norm/(s[i]-r) for i in right);AR=sum(Q(Z[i])*norm/(l-s[i]) for i in left)
 ZA,ZB=sum(Z[i] for i in left),sum(Z[i] for i in right)
 # Independent occupation minimization by min-plus convolution over the two regions.
 # For fixed local spin counts, take the strongest separately verified witness or the bare floor.
 def region(z,shift):
  row=[Q(0)]
  for k in range(1,max(U,D)+1):
   vals=[-Q(z*z,2*m*m)-shift for m in range(1,k+1) for j in range(m*m)]
   row.append(sum(sorted(vals)[:k],Q(0)))
  out={}
  for u in range(U+1):
   for d in range(D+1):
    best=row[u]+row[d]
    for witness in tables.get(str(z),[]):
     sums=list(map(Q,witness['sum_levels']))
     check(max(u,d)<len(sums),'sector range')
     candidate=sums[u]+sums[d]+Q(witness['constant'])-(u+d)*shift
     best=max(best,candidate)
    out[u,d]=best
  return out
 regions=[region(ZA,AL),region(ZB,AR)]
 state={(0,0):Q(0)}
 for reg in regions:
  new={}
  for (u,d),val in state.items():
   for (a,b),local in reg.items():
    if u+a>U or d+b>D:continue
    key=(u+a,d+b);v0=val+local
    if key not in new or v0<new[key]:new[key]=v0
  state=new
 smin=state[U,D]
 loss=Q(987,100)*norm2*N/(8*(r-l)**2)
 nn=sum(Z[i]*Z[j]*bsearch_root(sum((x-y)**2 for x,y in zip(X[i],X[j])),10**12,True) for i,j in combinations(range(len(Z)),2))
 total=smin-loss+nn
 check(sha==w['source_sha'] and N==w['N'] and [U,D]==w['spins'],'source/result binding')
 check(left==w['left'] and right==w['right'] and [ZA,ZB]==w['charges'],'partition')
 check(norm2==Q(w['norm_square']) and norm==Q(w['norm_upper']) and [l,r]==list(map(Q,w['projection_cut'])),'projection')
 check([AL,AR]==list(map(Q,w['cross_attraction_upper'])),'external attraction')
 check(loss==Q(w['loss_total_upper']) and nn==Q(w['nuclear_lower']) and smin==Q(w['min_localization_sum']),'energy pieces')
 check(total==Q(w['lower_total']) and total/N==Q(w['lower_per_electron']),'energy and normalization')
 old=Q(manifest[id]['old_lower_total']);check(old==Q(w['old_lower_total']) and total-old==Q(w['gain_total']) and total>old,'strict improvement')
 return len(X),total-old
def main():
 man=json.load(open(ROOT/'manifest.json'));rows=json.load(open(ROOT/'certified.json'));seen=set();count=Counter()
 tables=json.load(open(ROOT/'atom_tables.json'));checks=0;ctab=0
 for charge,ws in tables.items():
  for w in ws:
   check(str(w['Z'])==charge,'charge key');checks+=replay_table(w);ctab+=1
 print('PASS',ctab,'exact interacting radial spectral tables',checks,'determinant checks',flush=True)
 for w in rows:
  id=w['id'];check(id not in seen,'duplicate');seen.add(id);n,g=replay(w,man,tables);count[n]+=1
 for id in man:parse(id,man)
 print('PASS',len(rows),'exact lower bounds',dict(count),'full Git blob inputs',len(man))
if __name__=='__main__':main()
