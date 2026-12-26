import ast,json
from fractions import Fraction as F
from pathlib import Path
v=ast.parse(Path('verify.py').read_text())
read=lambda s:ast.literal_eval(next(x.value for x in v.body if isinstance(x,ast.Assign) and any(isinstance(y,ast.Name)and y.id==s for y in x.targets)))
LOW=read('LOW');PRESS=read('PRESS')
M=json.load(open('prior_matching.json'))['rows'];P=json.load(open('prior_named.json'));A=json.load(open('prior_pressure.json'))
m={(x['V'],x['T']):x for x in M};p={(x['d'],x['V'],x['T']):x for x in P};a={(x['d'],x['V'],x['T']):x for x in A}
assert len(LOW)==37 and len(PRESS)==18
for r in LOW:
 x=m[4,r['T']]['matching'];assert (r['Q_L'],r['prob_L'],r['C_U'])==(x['M2'],x['strong_prob'],x['Cmax'])
 if 'new_C_U'in r:assert r['new_C_U']==p[2,4,r['T']]['C'][1]
for r in PRESS:
 x=a[r['d'],r['V'],r['T']];assert r['L']==x['new'] and r['U']==x['upper']
o=json.load(open('rows.json'));assert len(o['low'])==37 and len(o['high'])==72 and len(o['contrasts'])==288
for r,x in zip(LOW,o['low']):
 q,p,c=F(r['Q_L']),F(r['prob_L']),min(F(r['C_U']),F(r.get('new_C_U',r['C_U'])))
 assert (q,p,c)==tuple(F(x[k])for k in ('Q_L','event_L','C_U'))
 assert F(x['stripe_U'])==c and F(x['nonstripe_orbit_U'])==(1-q)/4
 assert F(x['all_mode_gap'])==max(F(0),q-max(c,(1-q)/4))
 assert F(x['stripe_gap'])==max(F(0),q-c)
assert sum(F(x['all_mode_gap'])>0 and x['T']!='0' for x in o['low'])==5
assert sum(F(x['stripe_gap'])>0 and x['T']!='0' for x in o['low'])==9
t={(x['d'],x['V'],x['T'],x['mode']):x for x in o['high']};l={x['T']:x for x in o['low']}
for x in o['contrasts']:
 r=l[x['T_low']];s=t[2,4,x['T_high'],'Q'];assert F(s['T'])>F(r['T'])
 assert F(x['M2_gap'])==max(F(0),F(r['Q_L'])-F(s['M2']['hi']))
 assert F(x['event_gap'])==max(F(0),F(r['event_L'])-F(s['event']['hi']))
assert sum(F(x['M2_gap'])>0 for x in o['contrasts'])==52 and sum(F(x['event_gap'])>0 for x in o['contrasts'])==32
# Exact event threshold and classification counts, independent of displayed decimals.
N=lambda x:32 if x['d']==1 else 64
for x in o['high']:
 m,p=x['M2'],x['event'];amin=F(1,2)+F(4,N(x));assert F(p['Markov'])>=min(F(1),F(m['hi'])/amin**2)
 assert 0<=F(m['lo'])<=F(m['hi'])<=1 and 0<=F(p['lo'])<=F(p['hi'])<=1
 assert F(x['uniform_M2'])==F(1,N(x)-1)
print('all37 low exact prior,18 pressure priors,5/9 strict dominance, all288 same-model named low/high-T contrasts 52/32 strict; high rows 72, strict moment/event',sum(F(x['M2']['hi'])<1 for x in o['high']),sum(F(x['event']['hi'])<1 for x in o['high']),'positive moment/event lower',sum(F(x['M2']['lo'])>0 for x in o['high']),sum(F(x['event']['lo'])>0 for x in o['high']))
