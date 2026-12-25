from fractions import Fraction as R
from ast import literal_eval
import json
def convolve(laws):
 a=[R(1)]
 for law in laws:
  b=[R(0)]*(len(a)+len(law)-1)
  for i,x in enumerate(a):
   for j,y in enumerate(law): b[i+j]+=x*y
  assert sum(b)==1 and min(b)>=0
  a=b
 return [sum(a[j:]) for j in range(1,len(a))]
def check(r,s,f,d):
 n=(f['L']-1)**2
 for side in [0,1]:
  laws=[]
  for p in s['P']:
   x=R(p[side]);laws.append([1-x,x])
  tails=convolve(laws)
  for j,t in enumerate(tails):
   assert R(s['new_tails'][j][side])>=R(s['base_tails'][j][side]) if side==0 else R(s['new_tails'][j][side])<=R(s['base_tails'][j][side])
  if r:
   laws=[]
   matching=r['match_lower' if side==0 else 'match_upper']
   assert sorted(sum(matching,[]))==list(range(n))
   for k in matching:
    a,b=map(R,r['conditional_pairs'][str(tuple(k))][side]);assert 0<=b<=a<=1
    laws.append([1-a,a-b,b])
   pt=convolve(laws)
   for j,t in enumerate(pt):
    v=R(r['tails'][j][side]);assert v<=t if side==0 else v>=t
    assert abs(v-t)<R(1,10**40)
  for j,t in enumerate(f['new_tails']):
   assert 0<=R(t[0])<=R(t[1])<=1
   if d: assert R(t[0])<=R(d['tails'][j][1]) and R(d['tails'][j][0])<=R(t[1])
  l=sum(R(t[side]) for t in f['new_tails'])/n
  assert R(f['mean'][side])>=l-R(1,10**40) if side==0 else R(f['mean'][side])<=l+R(1,10**40)
 lo=max([j+1 for j,t in enumerate(f['new_tails']) if R(t[0])>=R(975,1000)],default=0)
 hi=next((j for j,t in enumerate(f['new_tails']) if R(t[1])<=R(25,1000)),n)
 assert [lo,hi]==f['joint95']
 print('PASS',f['L'],f['T'],lo,hi)

# Run: python -B independent.py < combined.json  (array [single,pair,direct,merged])
if __name__=='__main__':
 import sys
 A,B,C,F=json.load(sys.stdin)
 for f in F:
  r=next((x for x in B if x['L']==f['L'] and x['T']==f['T']),{})
  s=next(x for x in A if x['L']==f['L'] and x['T']==f['T'])
  d=next((x for x in C if f['L']==5 and x['T']==f['T']),{})
  check(r,s,f,d)
  if d:
   t=d['tails'];n=len(t)
   lo=max([j+1 for j,v in enumerate(t) if R(v[0])>=R(975,1000)],default=0)
   hi=next((j for j,v in enumerate(t) if R(v[1])<=R(25,1000)),n)
   assert [lo,hi]==f['direct95']
