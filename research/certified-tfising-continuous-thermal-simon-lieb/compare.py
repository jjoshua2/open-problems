from fractions import Fraction as F
import json
a=json.load(open('anchors.json'));b=json.load(open('transfer.json'));old={(F(x['cold']),F(x['hot'])):x for x in a['prior']};lower={F(x['T']):F(x['L'])for x in a['lower']};res=[]
for x in b['finite_caps']:
 T=F(x['T'])
 for t,l in lower.items():
  if t>=T:continue
  u=F(x['chiU']);p=old.get((t,T));gap=l-u
  res.append({'L':x['L'],'cold':str(t),'hot':str(T),'new_U':str(u),'gap':str(gap),'strict':gap>0,'prior_strict':p['strict']if p else None,'prior_U':p['U']if p else None,'prior_U_strictly_improved':u<F(p['U'])if p else None})
print('comparisons',len(res),'strict',sum(x['strict']for x in res),'rescues',sum(x['strict'] and x['prior_strict'] is False for x in res),'new_grid',sum(x['strict'] and x['prior_strict'] is None for x in res),'nonwins',sum(not x['strict']for x in res))
for x in res:
 if x['L']==8 and x['strict'] and x['prior_strict'] is False:print('strict rescue',x['cold'],x['hot'],float(F(x['gap'])))
json.dump(res,open('comparisons.json','w'),sort_keys=True)
