from pathlib import Path
from fractions import Fraction as F
import json
a=json.loads(Path('../ecepp_be_fixture_author/fixture.json').read_text())
p=json.loads(Path('independent.json').read_text())
assert a['source_blobs']==p['pins']
keys={'decimal':'original_decimal','binary64':'serialized_binary64'}
dirs={1:'parallel',0:'perpendicular',-1:'opposite'}
def outward(pair):
 lo,hi=pair
 n=10**18
 return [lo.numerator*n//lo.denominator,-((-hi.numerator*n)//hi.denominator)]
count=0
for row in p['rows']:
 ar=a['cases'][keys[row['params']]]['orientations'][dirs[row['cos']]]
 assert ar['swap_invariant'] and F(ar['noCPP_analytic_zero'])==0
 for k,v in [('one_body','one_body'),('full','full'),('difference','full_minus_one')]:
  l,u=map(F,row[k]);al,au=map(F,ar[v]['exact'])
  assert max(l,al)<=min(u,au),(row['params'],row['cos'],k)
  assert outward((l,u))==outward((al,au)),(row['params'],row['cos'],k)
  count+=1
print('All',count,'independent intervals overlap and directed 18-decimal ticks exactly match; scope analytic only, actual JAX parser/runtime absent.')
