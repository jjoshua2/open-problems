"""Independent all-rational verification of 3/4-slab IMS certificates."""
import json
from pathlib import Path
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from common_replay import parse,bsearch_root,check
from replay_atomic_tables import replay as replay_table
ROOT=Path(__file__).resolve().parent
def replay(w,manifest,tables):
 id=w['id'];sha,Z,X,U,D=parse(id,manifest);N=U+D
 v=list(map(Q,w['vec']));norm2=sum(x*x for x in v);norm=bsearch_root(norm2,10**12)
 check(norm2>0,'direction')
 s=[sum(a*b for a,b in zip(v,x)) for x in X];order=sorted(range(len(s)),key=lambda i:(s[i],i))
 cuts=w['cuts'];check(cuts==sorted(set(cuts)) and 0<min(cuts) and max(cuts)<len(s),'cuts')
 frac=Q(w['p']);check(0<frac<Q(1,2),'fraction')
 strips=[]
 for j in cuts:
  q0,q1=s[order[j-1]],s[order[j]]
  check(q0<q1,'gap')
  strips.append((q0+frac*(q1-q0),q1-frac*(q1-q0)))
 check(all(x[1]<y[0] for x,y in zip(strips,strips[1:])), 'disjoint transition support')
 loss=Q(987,100)*norm2*N/(8*min((r-l)**2 for l,r in strips))
 nn=sum(Z[i]*Z[j]*bsearch_root(sum((x-y)**2 for x,y in zip(X[i],X[j])),10**12,True) for i,j in combinations(range(len(Z)),2))
 bounds=[0,*cuts,len(s)];groups=[];vals=[]
 for j,(a,b) in enumerate(zip(bounds,bounds[1:])):
  indices=order[a:b];z=sum(Z[i] for i in indices)
  ext=Q(0)
  for i in order:
   if i in indices:continue
   if s[i]<s[indices[0]]:
    d=strips[j-1][0]-s[i]
   else:
    d=s[i]-strips[j][1]
   check(d>0,'external geometry');ext+=Z[i]*norm/d
  groups.append(dict(indices=indices,Z=z,cross_upper=str(ext)))
  # Independent local bare spectrum generation in increasing principal shell.
  row=[Q(0)]
  levels=[]
  for m in range(1,max(U,D)+1):levels.extend([-Q(z*z,2*m*m)]*(m*m))
  for x in levels[:max(U,D)]:row.append(row[-1]+x)
  reg={}
  for u in range(U+1):
   for d in range(D+1):
    best=row[u]+row[d]
    for witness in tables.get(str(z),[]):
     sums=list(map(Q,witness['sum_levels']))
     check(max(u,d)<len(sums),'sector range')
     best=max(best,sums[u]+sums[d]+Q(witness['constant']))
    reg[u,d]=best-(u+d)*ext
  vals.append(reg)
 # Independent recursive suffix minimization with memoization, rather than forward convolution.
 @lru_cache(None)
 def opt(j,u,d):
  if j==len(vals)-1:return vals[j][u,d]
  return min(vals[j][a,b]+opt(j+1,u-a,d-b) for a in range(u+1) for b in range(d+1))
 smin=opt(0,U,D);total=smin-loss+nn
 check(sha==w['source_sha'] and N==w['N'] and [U,D]==w['spins'],'source/result binding')
 check(norm2==Q(w['norm_square']) and norm==Q(w['norm_upper']) and strips==[tuple(map(Q,x)) for x in w['strips']],'projection')
 check(groups==w['region_groups'],'cluster geometry')
 check(loss==Q(w['loss_total_upper']) and nn==Q(w['nuclear_lower']) and smin==Q(w['min_localization_sum']),'energy pieces')
 check(total==Q(w['lower_total']) and total/N==Q(w['lower_per_electron']),'normalization')
 old=Q(manifest[id]['old_lower_total']);check(old==Q(w['old_lower_total']) and total-old==Q(w['gain_total']) and total>old,'strict improvement')
 return len(strips)+1
def main():
 man=json.load(open(ROOT/'manifest.json'));rows=json.load(open(ROOT/'certified.json'));tables=json.load(open(ROOT/'atom_tables.json'))
 checks=0;n=0
 for charge,ws in tables.items():
  for w in ws:
   check(str(w['Z'])==charge,'charge key');checks+=replay_table(w);n+=1
 print('PASS',n,'atomic spectral tables',checks,'determinant checks',flush=True)
 seen=set();counts={}
 for w in rows:
  check(w['id'] not in seen,'duplicate');seen.add(w['id'])
  a=replay(w,man,tables);counts[a]=counts.get(a,0)+1
 for id in man:parse(id,man)
 print('PASS',len(rows),'multi-slab exact molecular bounds',counts,'full Git blob inputs',len(man))
if __name__=='__main__':main()
