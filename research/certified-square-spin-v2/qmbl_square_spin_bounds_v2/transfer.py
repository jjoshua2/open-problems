"""Transfer proved v2 witness to exactly the same finite geometries as v1."""
import os,sys,json,csv,math
from fractions import Fraction as F
from collections import Counter
from expand import validate,w
from pathlib import Path
base=Path(__file__).resolve().parent.parent/'qmbl_square_spin_bounds'

def cover(L,p,q,forms):
 assert L>=4 and len({(x%L,y%L) for x,y in w.pos})==16
 C=Counter()
 for weight,k in zip(p,w.keys):
  for i,j in w.classes[k]:
   x,y=w.pos[i];u,v=w.pos[j];C[((u-x)%L,(v-y)%L)]+=weight;C[((x-u)%L,(y-v)%L)]+=weight
 assert {k:v for k,v in C.items() if v}=={(1,0):12*q,(L-1,0):12*q,(0,1):12*q,(0,L-1):12*q}
 # Each placement set invariant under D4, each pair product shares a normalized
 # translation+D4 shape. Quotienting preserves those equal orbit sums since each patch embeds injectively.
 validate(forms)
if __name__=='__main__':
 z=json.load(open(sys.argv[1]));q=z['q'];c=z['c'];p=z['p'];forms=z['forms'];lo=F(c,48*q);rows=list(csv.DictReader(open(base/'heisenberg_transfer.csv')));assert len(rows)==51
 for r in rows:
  n=int(r['n']);L=math.isqrt(n);assert n==L*L;cover(L if r['boundary']=='P' else 2*L,p,q,forms);prior=F(r['spin_per_site']);val=max(lo,F(r['star_spin_per_site']));assert val>=prior
  r.update(prior_spin_per_site=str(prior),spin_per_site=str(val),pauli_per_site=str(4*val),pauli_total=str(4*val*n),multispin_spin_per_site=str(lo),best_proof='extended_multispin' if val==lo else 'open_degree_star',improvement_spin_per_site=str(val-prior))
 with open('transfer.csv','w') as f:
  wr=csv.DictWriter(f,list(rows[0]));wr.writeheader();wr.writerows(rows)
 print('instances',len(rows),'improved',sum(F(r['improvement_spin_per_site'])>0 for r in rows),'lower',lo,'Pauli/site',4*lo)
