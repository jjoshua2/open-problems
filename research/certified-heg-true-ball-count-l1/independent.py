from fractions import Fraction as Q
from math import isqrt
import json,gzip
from collections import Counter
from pathlib import Path
m=10**12
raw=json.loads(Path('results.json').read_text())
D=json.loads(Path('anchors.json').read_text())
src=json.load(gzip.open('planar_source.gz','rt'))
s3=json.loads(Path('source_spanchors').read_text())
major=json.loads(Path('source_majorrows').read_text())
assert D['majorants']==major
assert all(x in s3 for x in D['spatial'])
assert all(any((x['rs'],x['pol'],Q(x['c']))==(y['rs'],y['pol'],Q(y['c'])) for y in src['tdl']) for x in D['planar']['tdl'])
# Machin identity directed from odd/even partial sums independently.
def alt(t,N):
 return sum(Q((-1)**k,(2*k+1)*t**(2*k+1)) for k in range(N))
pi_lower=16*alt(5,30)-4*alt(239,13)
p=Q('3.141592653589793238462643383279')
assert p<pi_lower
S=lambda x: Q((lambda a:a+1)(isqrt(x.numerator*m*m//x.denominator)),m)
ceil=lambda x: Q((x.numerator*m+x.denominator-1)//x.denominator,m)
C={2:Q('1.106103066708001'),3:Q('.898334428208')}
const={}
for d,Dd in ((2,4/p),(3,Q(3,2))):
 for j in range(3,16):
  b=Q(j,48)
  q=4*b
  A=(2-C[d]*S(d*q*q)) if d==2 else 3-2*C[d]*d*q*q
  if A<=0: continue
  const[d,b]=(ceil(Dd*S(Q(3*d))/(2*b)),ceil(2*Dd**(d-1)/A))
for x in raw['coeff']:
 assert const[x['d'],Q(x['b'])]==(Q(x['kap']),Q(x['coef']))
assert len(const)==len(raw['coeff'])==19
anchors={(2,x['rs'],x['pol']):Q(x['c']) for x in D['planar']['tdl']}
anchors[2,'infty',None]=Q('1.106102586708')
anchors.update({(3,x['rs'],None):Q(x['c']) for x in D['spatial']})
count=Counter(); keyset=set()
for row in raw['rows']:
 d,rs,pol,R,eps=row['d'],row['rs'],row['pol'],Q(row['R']),Q(row['eps'])
 key=(d,rs,pol,R,eps);assert key not in keyset;keyset.add(key)
 delta=C[d]-anchors[d,rs,pol];assert delta>=0
 options=[];lins=[]
 for (dd,b),(k,g) in const.items():
  if dd!=d:continue
  bias=k/R;V=g*delta/R**(d-1)
  L=ceil(bias+S(V));lins.append((L,b))
  pairs=[(min(Q(1),ceil(L/(2*eps))),0)]
  for j in range(1,32):
   t=eps*j/32
   pairs.append((ceil(bias/t+V/(V+(eps-t)**2)),j))
  P,j=min(pairs)
  options.append((P,L,b,j))
 out=min(options);lmin=min(lins)
 assert out==(Q(row['tail']), next(o[1] for o in options if o[2]==Q(row['tail_b'])),Q(row['tail_b']),row['split_index'])
 assert lmin==(Q(row['L1']),Q(row['L1_b']))
 assert Q(row['markov_upper'])==1/(1+eps)
 count['rows']+=1
 count[d,'strict']+=out[0]<1/(1+eps)
 count['nontrivial']+=out[0]<1
 count['splitwins']+=out[3]>0
 count['unselected_splitwins']+=sum(o[3]>0 for o in options)
assert len(keyset)==8*7*4
for r in json.loads(Path('comparison.json').read_text()):
 d,rs,pol,R=r['d'],r['rs'],r['pol'],int(r['R'])
 delta=C[d]-anchors[d,rs,pol]
 opts=[ceil(2*(Q(x['inflation_upper'])-1+Q(x['inflation_upper'])*S(Q(x['factor'])*delta))) for x in major if x['d']==d and int(x['R'])==R]
 assert min(opts)==Q(r['prior_candidate_L1']) and Q(r['new_L1'])<min(opts) and r['strict']
 count['major_comp']+=1
print(dict(count))
assert count['rows']==224 and count[2,'strict']==136 and count[3,'strict']==75 and count['nontrivial']==218 and count['splitwins']==0 and count['major_comp']==32
