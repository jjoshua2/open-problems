"""Exact finite transfer; this uses no thermodynamic-limit inference."""
import math,json,csv
from fractions import Fraction as F
from collections import Counter
import multispin as m
import weighted as w

def cover(L,p,q):
 assert L>=4 and len({(x%L,y%L) for x,y in w.pos})==16
 C=Counter()
 # For every origin, every pair has one translated copy of each oriented bond.
 # Summing in a single-origin difference table checks each origin identically.
 for weight,k in zip(p,w.keys):
  for i,j in w.classes[k]:
   x,y=w.pos[i];u,v=w.pos[j];C[( (u-x)%L,(v-y)%L )]+=weight;C[((x-u)%L,(y-v)%L)]+=weight
 C={k:v for k,v in C.items() if v}
 assert C=={(1,0):12*q,(L-1,0):12*q,(0,1):12*q,(0,L-1):12*q},(L,C)
 # Multi-spin shifts: exact D4 plus translation equivalence of each product.
 # Each orbit sum over all translations and D4 images gives the same operator
 # multiplied by the orbit length. Sum is D4-invariant already, so the two
 # sides cancel when multiplied by the size of the other orbit.
 m.validate_forms()

if __name__=='__main__':
 z=json.load(open('multispin_witness.json'));q=z['q'];c=z['c'];p=z['p'];lo=F(c,48*q);inputs=json.load(open('inputs.json'));rows=[];excluded=[]
 for d in sorted(inputs['rows'],key=lambda x:x['id']):
  if not d['id'].startswith('Heisenberg/'):continue
  n=d['n'];L=math.isqrt(n);bc=d['boundary'];assert d['params']=={}
  if n!=L*L or d['id']=='Heisenberg/square_50_P' or L<4 or bc not in ('O','P'):
   excluded.append((d['id'],'non-perfect-square or unsupported shape; no confirmed square-period geometry'));continue
  if bc=='P':cover(L,p,q);star=F(-3,4)
  else:
   # Tile four spin-rotation invariant copies of the open state onto a 2L x 2L torus.
   # Global SU(2) average of a density matrix preserves internal energies and makes
   # each one-site spin expectation zero; every intertile bond therefore contributes 0.
   # Exact P proof on 2L directly bounds E_open/N, not an infinite extrapolation.
   cover(2*L,p,q)
   # Independently nearest-star identity for open boundaries: k=2,3,4 neighbors;
   # min S0·sum S_i = -(k+2)/4, each bond counted twice.
   deg=4*L*(L-1);star=-F(deg+2*n,8*n)
  val=max(lo,star);key='16-site_multispin' if lo>=star else 'open_degree_star'
  exact=d['best'].get('exact',{});variational=d['best'].get('variational',{});record=exact or variational
  if exact.get('method')=='ED':cal='deterministic ED calibration'
  elif exact:cal='stochastic exact reference only'
  else:cal='variational comparator'
  rows.append({'id':d['id'],'n':n,'boundary':bc,'spin_per_site':str(val),'pauli_per_site':str(4*val),'pauli_total':str(4*val*n),'multispin_spin_per_site':str(lo),'star_spin_per_site':str(star),'best_proof':key,'comparison_type':cal,'comparison_total':record.get('energy'),'comparison_sigma':record.get('sigma'),'comparison_spin_per_site':record.get('energy',0)/4/n,'variational_total':variational.get('energy'),'source_path':d['path'],'source_sha':d['sha']})
 with open('heisenberg_transfer.csv','w') as f:
  wr=csv.DictWriter(f,list(rows[0]));wr.writeheader();wr.writerows(rows)
 print('TRANSFER',len(rows),'new multispin strongest',sum(x['best_proof']=='16-site_multispin' for x in rows),'star stronger',sum(x['best_proof']=='open_degree_star' for x in rows),'ED calibrations',sum(x['comparison_type']=='deterministic ED calibration' for x in rows),'P',sum(x['boundary']=='P' for x in rows),'O',sum(x['boundary']=='O' for x in rows),'excluded',excluded)
