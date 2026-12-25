from itertools import product
from functools import lru_cache
from math import comb
from fractions import Fraction as F
from itertools import combinations
import json
TR=json.loads("[{\"V\":1,\"upper\":\"-131660682311766479271063/285714367305720110730350\",\"vector\":[506,3508,10161,15073,9540,10161,41737,69782,46333,46149,116114,86658,63826,73181,22740,15073,69782,125223,85909,116114,306781,235488,189608,224627,73182,63826,189608,156386,184381,235489,86658,60002,85910,46333,9540,9540,46333,85909,60002,86658,235488,184381,156386,189609,63827,73181,224627,189609,235489,306783,116115,85910,125224,69783,15074,22740,73182,63827,86658,116115,46150,46333,69783,41738,10161,9540,15074,10161,3508,506],\"norm\":1000000142785,\"K\":\"-117183570636/200000028557\",\"I\":\"35744442499742282530737/285714367305720110730350\",\"nL\":\"71428333701/142857163255\",\"nR\":\"71428829554/142857163255\"},{\"V\":2,\"upper\":\"-549972565221/1599998620304\",\"vector\":[174,1605,5732,9387,5087,5732,30562,57237,32581,34506,109803,71170,47976,57653,13977,9387,57237,118155,70131,109803,365560,244765,180365,227199,57653,47976,180365,136045,170113,244765,71170,42811,70131,32581,5087,5087,32581,70131,42811,71170,244765,170113,136045,180365,47976,57653,227199,180365,244765,365560,109803,70131,118155,57237,9387,13977,57653,47976,71170,109803,34506,32581,57237,30562,5732,5087,9387,5732,1605,174],\"norm\":999999137690,\"K\":\"-1124976579173/1999998275380\",\"I\":\"250006212941/2285712314720\",\"nL\":\"1/2\",\"nR\":\"1/2\"},{\"V\":4,\"upper\":\"-407437896840832890830509/1999996633105416998584352\",\"vector\":[0,6,42,124,143,42,416,1444,1785,817,5146,7583,3231,11479,2315,124,1444,5690,7569,5146,33819,52715,25732,94543,19500,3231,25732,50922,51953,205548,45199,10828,45013,17973,1987,143,1785,7569,10810,7583,52715,89156,50922,193642,40846,11479,94543,193642,205548,818168,180930,45013,187858,76385,8614,2315,19500,40846,45199,180930,41242,17973,76385,36027,4730,1987,8614,4730,988,72],\"norm\":999999158276,\"K\":\"-379279156957/999999158276\",\"I\":\"351119778576428888221755/7999986532421667994337408\",\"nL\":\"66987370909/999999158276\",\"nR\":\"933011787367/999999158276\"}]")
N=32;Nf=16;M=16;gamma=F(1,2)
def at(x,m):
 a=sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(m));b=a+(-1)**m*x**(2*m+1)/(2*m+1);return min(a,b),max(a,b)
a,b=at(F(1,5),40);c,d=at(F(1,239),25);pl=16*a-4*d;ph=16*b-4*c
def cosbound(x,m=18):
 from math import factorial
 a=sum((-1)**j*x**(2*j)/factorial(2*j) for j in range(m));b=a+(-1)**m*x**(2*m)/factorial(2*m);return min(a,b),max(a,b)
gl=(1+2*sum(cosbound(k*ph/16)[0] for k in range(1,8)))/32
gh=(1+2*sum(cosbound(k*pl/16)[1] for k in range(1,8)))/32
assert 0<gl<=gh
def up(v,s=10**12):return F(-((-v.numerator*s)//v.denominator),s)
def down(v,s=10**12):return F(v.numerator*s//v.denominator,s)
U={};trial=[]
bs=[sum(1<<i for i in s) for s in combinations(range(8),4)];ix={b:i for i,b in enumerate(bs)}
for r in TR:
 V=r["V"];v=r["vector"];norm=sum(x*x for x in v);assert norm==r["norm"]
 hop=I=A=B=0
 for i,b in enumerate(bs):
  A+=v[i]*v[i]*(b&1);B+=v[i]*v[i]*((b>>7)&1)
  for k in range(7):
   a,c=(b>>k)&1,(b>>(k+1))&1;I+=v[i]*v[i]*a*c
   if a!=c:hop+=v[i]*v[ix[b^(3<<k)]]
 t=F(-hop+V*I,norm*8)+V*F(A*B,8*norm*norm)
 assert t==F(r["upper"])
 hf=up(-2*gl+V*(F(1,4)-gl*gl-F(1,32**2)))
 U[V]=min(up(t),hf)
 trial.append(dict(V=V,tile_upper=str(up(t)),free_Slater_upper=str(hf),selected_upper=str(U[V]),K_tile=str(F(-hop,8*norm)),I_tile=str(F(I,8*norm)+F(A*B,8*norm*norm)),norm=norm))
L={0:down(-2*gh),1:F(-9449,16800),2:F(-7801,16800),4:F(-667,2100)}
# each edge ordered shortest paths tie-average count N²/4 on even ring
loads=[F(0)]*N
for i in range(N):
 for j in range(N):
  d=(j-i)%N
  if d<=N-d:
   w=F(1,2) if d==N-d else F(1)
   for k in range(d):loads[(i+k)%N]+=w
  if N-d<=d:
   w=F(1,2) if d==N-d else F(1)
   for k in range(N-d):loads[(i-k-1)%N]+=w
assert loads==[F(N*N,4)]*N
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
def lowlines(V,joint):return [(l,F(V-v),str(v)) for v,l in L.items()]
def interval(V,T,mode,joint):
 K=E_lines(V,T,mode);J=lowlines(V,joint)
 lo=F(0);hi=F(1,2);ln='fixed';hn='fixed'
 for a,b,n in K:
  for p,q,m in J:
   v=b-q;c=p-a
   if v>0:
    if c/v>lo:lo=c/v;ln=n+' / '+m
   elif v<0:
    if c/v<hi:hi=c/v;hn=n+' / '+m
   else: assert c<=0
 assert 0<=lo<=hi<=F(1,2),(V,T,mode,lo,hi)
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
 def neg(x):return max(F(0),(-min(a+b*x for a,b,n in K)+(V-2)*x)/2)
 B=min(neg(x) for x in pts)
 # 8x8 finite domain wall formula valid for all states, no spontaneous phase inference.
 M2=max(F(0),1-N*hi);count=2*N*B
 return dict(Cmin=str(lo),Cmax=str(hi),neg=str(B),M2=str(M2),strong_prob=str(M2),staggered_nn_lower=str(1-4*hi),positive_bonds=(count.numerator+count.denominator-1)//count.denominator,lower_witness=ln,upper_witness=hn)
temps=list(map(F,["0",".05",".1",".2",".3",".4",".5",".6",".75","1","1.25","1.5","2","5"]))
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
print(json.dumps(dict(dimupper=str(Sdim),free_lower=str(L[0]),trials=trial,rows=rows),separators=(',',':')))