from fractions import Fraction as F
from itertools import combinations
import json,csv,glob
S={s['id']:s for s in json.load(open('independent_sources.json'))};C={r[0]:F(r[1]) for r in csv.reader(open('current-comparators.csv'))};P={r[0]:F(r[1]) for r in csv.reader(open('prior.csv'))}
assert C==P and len(S)==12 and set(S)==set(C)
old=json.load(open('direct.json'));D={};checks=[]
for file in glob.glob('*-independent.log'):
 a=json.loads(open(file).read().split('PASS ')[-1]);author=json.loads(open(file.replace('-independent.log','-author.log')).read().split('CERTIFIED ')[-1]);w=json.load(open(file.replace('-independent.log','.json')))
 J=F(a['J']);h=a['nh'];site=F(a['site']);assert len(w['cuts'])==10 and a['margin']>0 and author['cuts']==w['cuts'] and site==F(author['E_site'])==F(min(w['cuts']),24*w['q'])+F(9*w['mu']*h,24*w['q']*26)
 if file.startswith('ablation'):
  checks.append((h,J,site));continue
 D[h,J]=site; assert any(x['nh']==h and F(x['J'])==J and F(x['E_site'])==site for x in old)
assert len(D)==6 and len(checks)==2
for h,j,v in checks:assert D[h,j]>v
print('six direct and two matched ablation all80 sectors exact PASS')
r=json.load(open('transfer.json'));rr=json.load(open('transfer-replay.json'));assert r==rr
n=0
for v in r:
 i=v['id'];s=S[i];h=26-s['params']['N_up']-s['params']['N_dn'];J=F(str(s['params']['J']))
 assert s['params']['N_up']==s['params']['N_dn'] and h in (2,4) and s['params']['nn_term'] and s['params']['t']==1 and s['boundary']=='P'
 assert i==f'tJ/square_26_P_h{h}_J'+{F(3,10):'0.3',F(2,5):'0.4',F(1,2):'0.5',F(3,5):'0.6',F(4,5):'0.8',F(1):'1'}[J]
 assert F(v['prior'])==C[i]
 anchors={F(2,5): C[f'tJ/square_26_P_h{h}_J0.4'],**{j:e for (hh,j),e in D.items() if h==hh}}
 a=[C[i]]+([D[h,J]] if (h,J) in D else [])
 for x,y in combinations(sorted(anchors),2):
  if x<J<y:
   t=(J-x)/(y-x); assert 0<t<1
   a.append((1-t)*anchors[x]+t*anchors[y])
 e=max(a);assert e==F(v['best']) and 26*e==F(v['total']) and e-C[i]==F(v['gain'])
 if e>C[i]:
  n+=1
  print(i,'gain',float(e-C[i]),'new',e,'total',26*e)
assert n==8
# Previously independently audited exact uniform operator singlet cap:
SOP={2:F(22741893053,20800000000),4:F(23496380231,24000000000)}
for h in (2,4):
 assert 10*(C[f'tJ/square_26_P_h{h}_J0.4']-C[f'tJ/square_26_P_h{h}_J0.5'])==SOP[h]
# The six prior U values embedded in frozen nonwins script from independently audited h2/h4 proximity packet.
# Parse C data literal first assignment without executing author computation.
import ast
p=ast.parse(open('observable-nonwins.py').read());assign=[n for n in p.body if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='C' for t in n.targets)][0]
z=json.loads(ast.literal_eval(assign.value.args[0]));U={a['instance']:F(a['trial_total_upper'])/26 for a in z}
assert len(U)==6
for i,u in U.items():
 h=26-S[i]['params']['N_up']-S[i]['params']['N_dn'];j=F(str(S[i]['params']['J']));c=(u-D[h,F(1)])/(1-j)
 assert c>=SOP[h]
 print('physical secant nonwin',i,float(c),float(SOP[h]))
