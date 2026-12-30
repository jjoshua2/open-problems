import json
from fractions import Fraction as F
from pathlib import Path
from itertools import permutations
a=json.loads(Path('/tmp/ap8_m18/moments.json').read_text())
z=Path('scatter.log').read_text().splitlines()
assert z[0].split()==['census','2220075','representatives','6845092','expanded','109359250','peak','1000000000000']
# Independently count all D8 orbit counts by Burnside.
masks=[m for m in range(256) if m.bit_count()==4]
counts=[0]*20
for sign in [-1,1]:
 for rot in range(8):
  p=[(rot+sign*i)%8 for i in range(8)]
  fixed=sum(sum(((m>>i)&1)<<p[i] for i in range(8))==m for m in masks)
  seen=set();cycs=[]
  for i in range(8):
   if i in seen:continue
   j=i;c=0
   while j not in seen:seen.add(j);c+=1;j=p[j]
   cycs.append(c)
  coeff=[1]+[0]*19
  for c in cycs:
   for i in range(c,20):coeff[i]+=coeff[i-c]
  counts=[u+fixed*v for u,v in zip(counts,coeff)]
assert all(x%16==0 for x in counts)
counts=[x//16 for x in counts]
assert len(z[1:21])==20
for line,author,c in zip(z[1:21],a['ranks'],counts):
 r,num,n,m,s=map(int,line.split())
 assert [r,num,n,m,s,c]==[author['rank'],author['expanded'],int(author['norm']),int(author['fourH']),int(author['sixteenH2']),author['rows']]
N,M,S=map(int,z[21].split()[1:]);assert [N,M,S]==[int(a[k]) for k in ['N','M','S']]
print('all 20 rank moments and independent Burnside orbit census MATCH')
mu=F(M,4*N);var=F(N*S-M*M,16*N*N);beta=F(-111,10)
assert var>0 and mu<beta
L=mu-var/(beta-mu)
scale=10**12
def dn(x):x*=scale;return x.numerator//x.denominator
lo,hi=dn(L),-dn(-mu);slo,shi=-10691606481268,-10691606481267
gl,gu=slo-hi,shi-lo
assert (lo,hi,gl,gu,gu-gl)==(-11388397462296,-11388397321937,696790840669,696790981029,140360)
print('NMS',N,M,S,'mean',mu,'variance',var,'beta',beta,'exact lower',L,'ground ticks',lo,hi,'gap ticks',gl,gu,'gap width',gu-gl)
print('fixed beta, inherited exact separately certified separable scalar interval. .00001 gate PASS; .0000001 NONWIN.')
