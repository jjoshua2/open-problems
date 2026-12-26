import json
from fractions import Fraction as F
from math import ceil,floor
def check(i,r,old,s):
 O={x['L']:x for x in old['blocks']}
 assert i['old']==[{k:o[k]for k in ('L','lower_total','upper_total')}for o in old['blocks']]
 for a,b,c in zip(i['pairs'],s['pairs'],r['pairs']):
  assert all(a[x]==b[y]for x,y in [('L1','L1'),('L2','L2'),('A','K2'),('Qlo','E2lo'),('Qhi','E2hi'),('E0hi','E0hi'),('eps','epsilon'),('oldU','upper_total')])
  A=F(a['A']);E=F(O[a['L1']]['lower_total'])+F(O[a['L2']]['lower_total']);V=F(O[a['L1']]['upper_total'])+F(O[a['L2']]['upper_total'])
  Q,R=F(a['Qlo']),F(a['Qhi']);l,u=F(c['lambda_lo']),F(c['lambda_hi']);e=F(a['eps'])
  assert A>0 and E<=V and Q<=R and l<=u
  assert E==F(c['E0lo']) and V==F(c['E0hi'])
  # Direct generalized determinant tests, no radical computation or floating arithmetic.
  assert E-l>=0 and Q-A*l>=0 and (E-l)*(Q-A*l)>=A*A
  assert V-u>0 and (V-u)*(R-A*u)<=A*A
  t=(V-2*e*A+e*e*R)/(1+e*e*A);assert t==F(a['oldU']) and u<=t
  assert F(c['trial_above_certified_lower'])==F(ceil((t-l)*10**18),10**18)
  N=a['L1']+a['L2'];assert list(map(F,c['lambda_per_site']))==[F(floor(l/N*10**12),10**12),F(ceil(u/N*10**12),10**12)]
  print('independent exact determinant and immutable input PASS',N)
 for row in r['rows']:
  N=row['N'];counts=(2,1)if N==32 else (42,0);assert row['dimension']==str(2**sum(counts))
  lo=sum(n*F(p['lambda_lo'])for n,p in zip(counts,r['pairs']));hi=sum(n*F(p['lambda_hi'])for n,p in zip(counts,r['pairs']))
  for div,key in [(N,'restricted_per_site'),(1,'restricted_total')]:
   assert list(map(F,row[key]))==[F(floor(lo/div*10**12),10**12),F(ceil(hi/div*10**12),10**12)]
  print(row['label'],row['dimension'],row['restricted_total'],'PASS')
 assert F(r['rows'][1]['restricted_per_site'][1])<F('-6.0835')
 print('PASS exact smallest generalized roots via inertia, all 3 product sums')

if __name__=='__main__':
 from pathlib import Path
 check(*[json.loads(Path(x).read_text())for x in ('subspace_inputs.json','subspace_results.json','old_corrected_result.json','seam_results.json')])
