import json,sys
from fractions import Fraction as F
from math import ceil,floor
import itertools
R,P,W,S=(json.load(open(x))for x in sys.argv[1:5])
U=F(R['U']);old=F(R['prior'])
assert U<old and F(R['oldU'])<old
A=(U+F(284,5))/F(9,5)
assert A==F(P['A']) and A<10
def opt(vals):
 # derive upper concave envelope of integer occupations using support lines (dual), lambda>=0
 cand=[F(0)]
 for a,b in itertools.combinations(range(len(vals)),2):
  slope=(vals[b]-vals[a])/(b-a)
  if slope>=0:cand.append(slope)
 return min(A*s+max(v-s*a for a,v in enumerate(vals)) for s in cand)
def vals(k):
 N=64;h=8;n=N-h;M=128;ans=[[]for _ in range(7)]
 for a in range(11):
  bo=4*h-2*a;bh=2*a
  def sq(n,t):
   q,r=divmod(t,n);return n*q*q+r*(2*q+1)
  po=sq(n,bo);ph=sq(h,bh)
  f=F(5*n+9*bo-2*po+8*bh-2*ph,4)
  off=F(10*bo-2*po+8*bh-2*ph,4)
  r=a*(M-4*h+9+a)-ph
  w=5*n*(a+1)+(9-a)*bo-2*po;wo=5*n*a+(10-a)*bo-2*po
  cre=F(r,M) if k==1 else F(a)
  for arr,v in zip(ans,[a+F(k,M)*(f-a),a+F(k,M)*(off-a),cre+F(k,M)*(f-a),cre+F(k,M)*(off-a),F(k*w,4*M),F(k*wo,4*M),F(5*n-bo,4)]):arr.append(v)
 caps=list(map(opt,ans));return min(caps[i]for i in [0,2,4,6]),min(caps[i]for i in [1,3,5])

def allcaps(Ax):
 global A
 saved=A;A=Ax
 K={k:vals(k)for k in [1,2,4,8,16]};A=saved
 O={str(r):dict(single=str(min(K[1][0],K[r][0]/r)),trace=str(min(K[2][0],K[2*r][0]/r)),offsingle=str(min(K[1][1],K[r][1]/r)),offtrace=str(min(K[2][1],K[2*r][1]/r)))for r in [1,2,4,8]}
 return {str(k):list(map(str,v))for k,v in K.items()},O
assert allcaps(A)==(P['K'],P['orbit']) and allcaps(F(10))==(P['oldK'],P['oldorbit'])
assert min(F(10),(old+F(284,5))/F(9,5))==F(P['Aold'])
for z,p in zip(W[:6],P['events']):
 assert z['h']==8 and z['fams']==p['fams'] and F(z['newB'])==F(p['B']) and F(z['L'])==F(p['L']) and F(z['newcap'])==F(p['oldcap'])
 B=F(z['newB']);L=F(z['L']);gap=L-U
 assert gap>0
 v=B/(B+gap*gap);assert v==F(p['newcap'])<F(p['oldcap']) and ceil(v*10**9)==p['ceil9']
print('all six weighted-event caps', [p['ceil9']for p in P['events']], 'PASS')
kin=64*F(S['prior']['hole_kinetic_lower']);assert kin==F(P['kin'])
assert F(P['singlet'])==(kin-U)/F(256,5) and F(P['oldsinglet'])==(kin-old)/F(256,5)
assert P['spin']==floor(28-(kin-U)/F(8,5))==22 and P['oldspin']==floor(28-(kin-old)/F(8,5))==22
print('all original and new pairing duals, A/singlet/spin PASS',float(A),float(F(P['singlet'])))
