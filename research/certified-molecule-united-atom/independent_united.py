"""Independently check molecular convex-transfer witnesses using rational arithmetic."""
import csv,json,statistics
from decimal import Decimal,localcontext
from fractions import Fraction as Q
from itertools import combinations
import sys
sys.path.insert(0,'.')
from independent_atom import verify
elements='H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn'.split()
atoms={a['instance']:a for a in csv.DictReader(open('atomic_reference.csv'))}
cases={x['id']:x for x in json.load(open('molecule_raw_params.json'))}
floors={(x['Z'],x['N'],x['spin']):x for x in json.load(open('atomic_floors.json'))}
rows=json.load(open('united_registered.json'))
custom=0
for a in floors.values():
 if a['method']=='custom exact atomic proof':
  assert Q(verify(a['witness'])['certified'])==Q(a['bound']);custom+=1
 else:
  b=atoms[a['source_id']]
  assert b['proof_key']=='ATOM-CONT-RATIONAL' and Q(a['bound'])==Q(b['storage_total_lower_exact'])
  assert a['source_url']==b['source_url']
  assert a['source_id'].endswith('_none')
  el,charge,spin,_=a['source_id'].split('/')[-1].split('_')
  assert elements.index(el)+1==a['Z'] and a['Z']-int(charge[1:])==a['N'] and int(spin[1:])==a['atomic_spin']
seen=set();gains=[]
for row in rows:
 id=row['id'];assert id not in seen;seen.add(id)
 m=cases[id];p=json.loads(m['raw_params'],parse_float=Decimal)
 assert row['source_sha']==m['source_sha'] and row['source_commit']==m['source_commit']
 assert p['basis']==row['basis'] and not any(p.get(k) for k in ('variant','frozen_core','pseudopotential'))
 zs=[elements.index(g['el'])+1 for g in p['geometry']]
 xyz=[list(map(Q,g['r'])) for g in p['geometry']]
 N=p['N_up']+p['N_dn'];s=p['N_up']-p['N_dn'];Z=sum(zs)
 assert Z==row['Z'] and N==row['N'] and row['spins']==[p['N_up'],p['N_dn']] and Z-N==p['charge']
 a=floors[Z,N,s];assert a==row['atomic_floor']
 assert 0<=a['atomic_spin']<=s and (s-a['atomic_spin'])%2==0
 assert sum(Q(z,Z) for z in zs)==1
 cert={(i,j):(Q(d),k) for i,j,d,k in row['nuclear_pair_certificates']}
 V=Q(0);S=10**12
 for j,i in combinations(range(len(zs)),2):
  d=sum(x*x for x in (a-b for a,b in zip(xyz[i],xyz[j])))
  with localcontext() as ctx:
   ctx.prec=80
   k=int(Decimal(S)/(Decimal(d.numerator)/Decimal(d.denominator)).sqrt())
  assert k*k*d<=S*S<(k+1)**2*d and cert.pop((i,j))==(d,k)
  V+=Q(zs[i]*zs[j]*k,S)
 assert not cert and V==Q(row['nuclear_lower_exact'])
 L=Q(a['bound'])+V
 assert L==Q(row['lower_total'])==N*Q(row['lower_per_electron'])
 def bare(n):
  total=Q(0);h=1
  while n:
   count=min(n,h*h);total-=Q(count*Z*Z,2*h*h);n-=count;h+=1
  return total
 B=bare(p['N_up'])+bare(p['N_dn'])+V
 assert B==Q(row['bare_total']) and B<L<Q(row['comparison_upper'])
 gain=(L-B)/(Q(row['comparison_upper'])-B)
 assert gain>Q(1,20)
 gains.append(float(gain))
print('PASS',len(rows),'molecular rational witnesses;',len(floors),'atomic sectors;',custom,'independent exact custom atomic replays; gap fraction min/median/max',min(gains),statistics.median(gains),max(gains))
