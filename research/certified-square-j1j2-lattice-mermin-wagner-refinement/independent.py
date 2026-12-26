from fractions import Fraction as F
from math import factorial,isqrt
from collections import Counter
from itertools import product
import json,sys
# independently choose Machin alternating terms at higher precision
def atan(q,k):
 s=sum(F((-1)**j,2*j+1)*q**(2*j+1) for j in range(k))
 t=s+F((-1)**k,2*k+1)*q**(2*k+1)
 return min(s,t),max(s,t)
a,b=atan(F(1,5),32);c,d=atan(F(1,239),20)
piL=16*a-4*d;piU=16*b-4*c
def C(x):
 return sum(F((-1)**(j+1),factorial(2*j))*x**(2*j)for j in range(1,10))
def ceil(x,base):return -((-x.numerator*base)//x.denominator)
def trig(m,L):
 m=min(m%L,(-m)%L)
 if m==0:return F(0)
 if m*2==L:return F(2)
 lo=2*piL*m/L;hi=2*piU*m/L;assert hi<piL
 # Upper 9 terms vs lower 10 terms
 u=C(hi);l=C(lo)-lo**20/factorial(20)
 assert 0<l<=u<2
 return F(ceil(u,10**15),10**15)
def ds(L,J):
 t=[trig(i,L) for i in range(L)]
 ans=[]
 for x,y in product(range(L),repeat=2):
  if not(x or y):continue
  v=L**2*(t[x]+t[y]+J*(t[(x+y)%L]+t[(x-y)%L]))
  old=2*F(22,7)**2*(1+2*J)*(min(x,L-x)**2+min(y,L-y)**2)
  assert 0<v<=old
  ans.append(v)
 assert len(ans)==L**2-1
 return Counter(ans)
def dual(y,D,N):
 # start full support and eliminate saturated entries, descending; independent exact KKT.
 s=F(1,4)-y
 assert 0<=s<=(N-1)*y
 act=D.copy();k=sum(act.values());z=sum(x*n for x,n in act.items())
 for x in sorted(D,reverse=True):
  l=(k*y-s)/z;assert l>=0
  if l*x<=y:break
  k-=act.pop(x);z-=x*D[x]
  if not k:raise ArithmeticError('empty support')
 l=(k*y-s)/z
 assert sum(n*max(F(0),y-l*x)for x,n in D.items())==s
 # dual using direct min with clipped x
 total=-2*l*s
 for d,n in D.items():
  x=max(F(0),y-l*d)
  total+=n*((y-x)**2/d+2*l*x)
 assert total==sum(n*(y-max(F(0),y-l*d))**2/d for d,n in D.items())
 return total
def rootsq(y):
 # author upward sqrt grid, independent integer remainder check
 S=10**20;p=isqrt(y.numerator*S*S//y.denominator)
 assert F(p,S)**2<=y<F(p+1,S)**2
 return F(p+1,S)
old=json.load(open(sys.argv[1]))["out"];new=json.load(open(sys.argv[2]))
assert len(old)==len(new)==168
cnt=Counter();modecount=0;cache={}
for a,b in zip(old,new):
 L=a['L'];J=F(a['J']);T=F(a['T']);n=L*L
 assert (L,a['J'],a['T'])==(b['L'],b['J'],b['T'])
 key=(L,J)
 if key not in cache:
  cache[key]=ds(L,J);modecount+=sum(cache[key].values())
 f=min(F(1),F(4,3*T)*(1+J))
 assert f==F(a['factor'])
 D={d*f:k for d,k in cache[key].items()}
 oldy=F(a['component']);y=F(b['new_vector'])/3
 assert y<=oldy
 def excluded(z):return dual(z,D,n)>1/(2*T)*(z/2+rootsq(z)/(2*n)+F(1,4*n*n))
 def excgrid(z):return excluded(F(z,10**12))
 oldcap=F(a['selected']);cap=min(y*3,F(a['simple_pair']))
 assert F(b['new'])==cap and F(b['old'])==oldcap and cap<=oldcap
 if y<oldy:
  assert excluded(y)
  assert not excluded(y-F(1,10**12))
 else:
  # any old cap not changed is safe; confirm no strict exclusion at ceil old under independent upper
  top=ceil(oldy,10**12)
  if top>10**12//(4*n)+1:
   # If grid upper excluded while rounded old itself is smaller and selected old, acceptable.
   if excgrid(top):
    assert not excgrid(top-1)
 assert b['strict']==(cap<oldcap);assert b['material']==(oldcap-cap>=F(1,1000))
 assert b['newlow']==(not a['strict'] and y*3<F(a['universal']))
 assert int(b['outward'])==ceil(cap,10**12)
 cnt['strict_both']+=cap<min(F(a['universal']),F(a['simple_pair']));cnt['strict']+=b['strict'];cnt['material']+=b['material'];cnt['newlow']+=b['newlow']
 cnt[('T',str(T),b['strict'])]+=1
print('literal frequencies',modecount,'models',len(cache),'all 168 endpoints independent dual PASS')
print(cnt)
assert cnt['strict']==cnt['material']==cnt['strict_both']==79 and cnt['newlow']==15
