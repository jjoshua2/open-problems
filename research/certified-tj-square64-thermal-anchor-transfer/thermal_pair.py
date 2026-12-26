from fractions import Fraction as F
from itertools import combinations
from math import comb
import json,sys,itertools
# exact rational log upper via normalized [1,2] atanh geometric remainder
def log0(x):
 assert x>0
 k=x.numerator.bit_length()-x.denominator.bit_length()
 z=x/F(2)**k
 if z<1:k-=1;z*=2
 assert 1<=z<=2
 def at(a):
  t=(a-1)/(a+1)
  s=2*sum(t**(2*j+1)/(2*j+1)for j in range(40))
  return s,s+2*t**81/(81*(1-t*t))
 lo,hi=at(z);a,b=at(F(2))
 return lo+k*(a if k>=0 else b),hi+k*(b if k>=0 else a)
def logup(x):return log0(F(x))[1]
def caplog(x,scale=10**15):return F(-(-x.numerator*scale//x.denominator),scale)
R8,R14=(json.load(open(x))for x in sys.argv[1:3])
def opt(vals):
 # derive upper concave envelope of integer occupations using support lines (dual), lambda>=0
 cand=[F(0)]
 for a,b in itertools.combinations(range(len(vals)),2):
  slope=(vals[b]-vals[a])/(b-a)
  if slope>=0:cand.append(slope)
 return min(A*s+max(v-s*a for a,v in enumerate(vals)) for s in cand)
def vals(k):
 N=64;h=H;n=N-h;M=128;ans=[[]for _ in range(7)]
 for a in range(AMAX+1):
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


def get(Ax,Hx,AMAXx):
 global A,H,AMAX
 A,H,AMAX=Ax,Hx,AMAXx
 K={k:vals(k)for k in [1,2,4,8,16]}
 return str(K[1][0]),str(min(K[1][0],K[8][0]/8)),str(min(K[2][0],K[16][0]/8))
out=[]
for H,old,new in [(8,F(R8['prior']),F(R8['U'])),(14,F(R14[0]['E']),F(R14[-1]['E']))]:
 AMAX=10 if H==8 else 20;offset=F(284,5)if H==8 else F(657,10);den=F(9,5)if H==8 else F(19,10)
 S=caplog(logup(F(comb(64,H)*comb(64-H,(64-H)//2))))
 for T in map(F,['0','.001','.005','.01','.02','.025','.05','.075','.1','.15','.2','.25','.5','1']):
  ao=min(F(AMAX),(old+T*S+offset)/den);an=min(F(AMAX),(new+T*S+offset)/den)
  assert 0<=an<=ao
  o,n=get(ao,H,AMAX),get(an,H,AMAX);base=get(F(AMAX),H,AMAX)
  assert all(F(x)<=F(y)<=F(b)for x,y,b in zip(n,o,base))
  out.append(dict(h=H,T=str(T),entropy_up=str(S),old_A=str(ao),new_A=str(an),old=list(o),new=list(n),base=list(base),strict=any(F(x)<F(y)for x,y in zip(n,o)),material=any(F(y)-F(x)>=F(1,1000)for x,y in zip(n,o)),rescued=all(F(x)==F(y)for x,y in zip(o,base))and any(F(x)<F(y)for x,y in zip(n,base))))
print('SUMMARY',[(h,*[sum(a[k]for a in out if a['h']==h and a['T']!='0')for k in ['strict','material','rescued']])for h in [8,14]])
print('ROWS',json.dumps(out,separators=(',',':')))
