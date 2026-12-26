from fractions import Fraction as F
from itertools import product,combinations
from math import comb
import json
from functools import lru_cache
N=64;Nf=32;M=N//2;gamma=F(1,4)
U={1:F(-46031047701,10**11),2:F(-145573223,500000000),4:F(-4003314469,25000000000)}
L={0:F(-791053391,10**9),1:F(-51507572943109,10**14),2:F(-91807,300000),4:F(-849311,4800000),8:F(-326717,2880000)}
LP=F(-4078499,3600000)
def atanh_log_bound(x):
 assert 1<=x<=2
 z=(x-1)/(x+1);m=20
 lo=2*sum(z**(2*j+1)/(2*j+1) for j in range(m))
 hi=lo+2*z**(2*m+1)/((2*m+1)*(1-z*z))
 return lo,hi
@lru_cache(None)
def logbounds(x):
 assert x>0
 if x<1:
  a,b=logbounds(1/x);return -b,-a
 k=0
 while x>2:x/=2;k+=1
 a,b=atanh_log_bound(x);l,h=atanh_log_bound(F(2))
 a+=k*l;b+=k*h;S=10**13
 return F(a.numerator*S//a.denominator,S),F(-((-b.numerator*S)//b.denominator),S)
@lru_cache(None)
def Z(r,w):
 u=r+1/r
 z=sum(F(comb(M,k)*comb(M-k,k))*u**(M-2*k)*w**k for k in range(M//2+1))
 assert z>0
 return z
# exact λ=ln r>=0 and μ=ln w, using lower endpoint times nonnegative Kplus and I
R=tuple(map(F,["1","9/8","5/4","3/2","7/4","2","5/2","3","4","5","6","8"]))
W=tuple(map(F,["1/64","1/32","1/16","1/8","1/4","1/3","1/2","2/3","3/4","1","4/3","3/2","2"]))
anchors=[]
for r,w in product(R,W):
 l,mu=logbounds(r)[0],logbounds(w)[0]
 A=logbounds(Z(r,w))[1]/N
 assert l>=0
 anchors.append((l,mu,A,str(r),str(w)))
Sdim=logbounds(F(comb(N,Nf)))[1]/N
assert Sdim<F('0.658')
def E_lines(V,T,mode):
 out=[(U[V]+T*(F('.658') if mode=='historical' else Sdim),F(0),'dimension')]
 if mode=='matching':
  for l,mu,A,r,w in anchors:
   den=1-T*gamma*l
   if den<=0:continue
   # s <= [A+γλ U -γ(λV+μ)C]/(1−γλT)
   a=U[V]+T*(A+gamma*l*U[V])/den
   b=-T*gamma*(l*V+mu)/den
   out.append((a,b,r+','+w))
 return out
def lowlines(V,joint):
 if not joint:
  # earlier reported thermal anchors used free C constraint V1, V2 lower for CDW V4
  return [(L[0],F(V),'free'),(L[2],F(V-2),'V2') ] if V==4 else [(L[0],F(V),'free')]
 # all exact same geometry lower probes, including respective V8 and checker
 return [(l,F(V-v),str(v)) for v,l in L.items()]+[(LP+1,F(V-6),'checker')]
def interval(V,T,mode,joint):
 K=E_lines(V,T,mode);J=lowlines(V,joint)
 lo=F(0);hi=F(1);ln='fixed';hn='fixed'
 for a,b,n in K:
  for p,q,m in J:
   v=b-q;c=p-a
   if v>0:
    if c/v>lo:lo=c/v;ln=n+' / '+m
   elif v<0:
    if c/v<hi:hi=c/v;hn=n+' / '+m
   else: assert c<=0
 assert 0<=lo<=hi<=1,(V,T,mode,lo,hi)
 # Upper envelope E is pointwise min of affine line upper bounds; min negativity convex
 # Can use pairwise intersections of all lines; exact potentially slower. Build concave envelope.
 d={}
 for a,b,n in K:
  if b not in d or a<d[b][0]:d[b]=(a,n)
 env=[]
 for b,(a,n) in sorted(d.items(),reverse=True):
  while env:
   p,q,k,z=env[-1];x=(a-p)/(q-b)
   if z is None or x>z:break
   env.pop()
  env.append((a,b,n,None if not env else (a-env[-1][0])/(env[-1][1]-b)))
 pts=[lo,hi]+[x for a,b,n,x in env if x is not None and lo<x<hi]
 def neg(x):return max(F(0),(-min(a+b*x for a,b,n in K)+(V-2)*x)/4)
 B=min(neg(x) for x in pts)
 # 8x8 finite domain wall formula valid for all states, no spontaneous phase inference.
 M2=max(F(0),1-8*hi);count=2*128*B
 return dict(Cmin=str(lo),Cmax=str(hi),neg=str(B),M2=str(M2),strong_prob=str(M2),positive_bonds=(count.numerator+count.denominator-1)//count.denominator,lower_witness=ln,upper_witness=hn)
temps=list(map(F,["0",".025",".05",".09",".1",".11",".12",".15",".158",".159",".16",".17",".18",".2",".22",".24",".243",".244",".25",".26",".28",".3",".35",".4",".42",".44",".45",".46",".48",".5",".55",".6",".75","1","2","5","10"]))
rows=[]
for V in (1,2,4):
 for T in temps:
  h=interval(V,T,'historical',False)
  j=interval(V,T,'dimension',True)
  k=interval(V,T,'matching',True)
  assert F(k['Cmax'])<=F(j['Cmax']) and F(k['Cmin'])>=F(j['Cmin'])
  assert F(k['neg'])>=F(j['neg']) and F(k['M2'])>=F(j['M2'])
  if T==0:assert all(k[x]==j[x] for x in ('neg','M2','Cmin','Cmax'))
  rows.append(dict(V=V,T=str(T),historical=h,joint_exact_dimension=j,matching=k))
# prior exact ground source baselines (V4 joint, V1-V2 energy)
assert F(rows[0]['matching']['neg'])==F('0.032391890755')
assert F(next(x for x in rows if x['V']==2 and x['T']=='0')['matching']['neg'])==F(145573223,2000000000)
assert F(next(x for x in rows if x['V']==4 and x['T']=='0')['matching']['neg'])==F(21076736471,450000000000)
print(json.dumps(dict(dimupper=str(Sdim),rows=rows),separators=(',',':')))
