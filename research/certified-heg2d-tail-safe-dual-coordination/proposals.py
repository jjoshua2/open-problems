from fractions import Fraction as F
from math import comb,factorial,isqrt
import sympy as sp,json
DATA=[["d2_K2",[67433,-538737],[2500000,100000000]],["d2_K8",[267952103,-5134554667,47773009,-758127713,100369903,-1293582457,3301509,-89232963],[10000000000,1000000000000,62500000000,5000000000000,5000000000000,50000000000000,312500000000,25000000000000]],["d2_K10",[26777337189,-25565281339,75919456097,-15071232209,19113949043,-12106331217,5746234441,-40968603501,1432214373,-898403257],[1000000000000,5000000000000,100000000000000,100000000000000,1000000000000000,500000000000000,500000000000000,10000000000000000,1250000000000000,3125000000000000]]]
def at(x,n):
 a=sum((-1)**i*x**(2*i+1)/(2*i+1)for i in range(n));b=a+(-1)**n*x**(2*n+1)/(2*n+1);return min(a,b),max(a,b)
a,b=at(F(1,5),64);c,d=at(F(1,239),36);pl,ph=16*a-4*d,16*b-4*c
def sq(x,S=10**45):
 l=isqrt(x.numerator*S*S//x.denominator);return F(l,S),F(l if F(l*l,S*S)==x else l+1,S)
def up(x,S=10**15):return F(-((-x.numerator*S)//x.denominator),S)
def low(x,S=10**15):return F(x.numerator*S//x.denominator,S)
slo,shi=sq(pl)[0],sq(ph)[1];cl,ch=1/shi,1/slo
def exactH(u):
 H=[F(0)]*(2*len(u))
 for j,v in enumerate(u):
  n=2*j+1
  for k in range(n+1):H[k]+=v*F((-2)**k*comb(n,k),factorial(k))
 return H
def hor(H,a,b):
 l=h=F(0)
 for c in H[::-1]:
  V=[l*a,l*b,h*a,h*b];l,h=min(V)+c,max(V)+c
 return l,h
# Exact continued fraction for F(y)= exp(y) erfc(sqrt y)/sqrt y.
# s_n= I_n/(sqrt(y)I_{n−1}), I_n=∫t^n exp(−t²−2sqrt(y)t)dt, s_n=n/[2y(1+s_{n+1})].
# Tail s_M in [0,M/(2y)], propagate interval rational with outward 10^-45 to bound exact.
def mills(y,M):
 assert y>0
 l,h=F(0),F(M,1)/(2*y)
 for n in range(M-1,0,-1):
  l,h=low(F(n,1)/(2*y*(1+h)),10**45),up(F(n,1)/(2*y*(1+l)),10**45)
 return cl/(y*(1+h)),ch/(y*(1+l))
def bracket(H):
 R=[F(j*2+1,2)*H[j]-(H[j-1]if j else 0)for j in range(len(H))]+[-H[-1]]
 y=sp.Symbol('y')
 def poly(c):return sp.Poly(sum(sp.Rational(q.numerator,q.denominator)*y**j for j,q in enumerate(R))-sp.Rational(c.numerator,c.denominator),y)
 L=poly(ch);U=poly(cl)
 iso=[]
 for p in (L,U):
  k=p.count_roots(0,None);rs=p.intervals(inf=0,eps=sp.Rational(1,10**30))
  assert len(rs)==k and all(m==1 and a>0 for (a,b),m in rs)
  iso.append([(F(a),F(b))for (a,b),m in rs])
 assert len(iso[0])==len(iso[1])
 br=[(min(x[0],z[0]),max(x[1],z[1]))for x,z in zip(*iso)]
 assert all(a<b for a,b in br) and all(br[i][1]<br[i+1][0]for i in range(len(br)-1))
 # outside brackets both same sign inc near0 and infinity; no root true polynomial possible.
 tests=[F(0)]+[(br[i][1]+br[i+1][0])/2 for i in range(len(br)-1)]+[br[-1][1]+1]
 for t in tests:
  assert L.eval(sp.Rational(t.numerator,t.denominator))*U.eval(sp.Rational(t.numerator,t.denominator))>0
 # ensure union contains ALL potential roots, not assume count continuity. Critical brackets exact.
 return R,br

import numpy as np
from scipy.special import eval_laguerre,erfcx
from scipy.optimize import linprog
from math import pi,sqrt
u0=[F(a,b)for a,b in zip(DATA[-1][1],DATA[-1][2])];K=len(u0);u=np.array(list(map(float,u0)))
cstar=1.106102586708;s0=2/sqrt(pi)-sum(u)-cstar
A=sqrt(2*pi/sqrt(3))
BAS=[exactH([F(i==j)for i in range(K)])for j in range(K)]
def ev(p,y,d=0):
 return sum(v*F(factorial(j),factorial(j-d))*y**(j-d)for j,v in enumerate(p)if j>=d)
def basis(y):return np.array([eval_laguerre(2*j+1,2*y)for j in range(K)]).T
def makeZ(contacts):
 M=sp.Matrix([[sp.Rational(ev(p,t,d).numerator,ev(p,t,d).denominator)for p in BAS]for t in contacts for d in (0,1)])
 Z=[]
 for v in M.nullspace():
  v=list(map(F,v));norm=max(map(abs,v));Z.append([x/norm for x in v])
 assert len(Z)==K-2*len(contacts)
 for z in Z:
  for t in contacts:
   for d in (0,1):assert sum(x*ev(p,t,d)for x,p in zip(z,BAS))==0
 return Z
def tailcoef(v):
 H=exactH(v);y=F(35)
 return [sum(H[k]*comb(k,j)*y**(k-j)for k in range(j,len(H)))for j in range(len(H))]
baseTail=tailcoef(u0);assert min(baseTail)>0
Y=np.unique(np.r_[np.arange(.0001,35,.008),np.geomspace(.0001,35,1000),[3.629807,10.880534,14.516880,25.416447,33.189455]])
L=basis(Y);FF=erfcx(np.sqrt(Y))/np.sqrt(Y);W=FF+L@u
rows=[]
for contacts in ([F('25.416447'),F('33.189455')],[F('14.516880'),F('25.416447'),F('33.189455')]):
 Z=makeZ(contacts);Zf=np.array(Z,dtype=float).T;D=Zf.shape[1]
 DZ=L@Zf;tail=np.array([tailcoef(z)for z in Z],dtype=float).T
 scale=1e-6
 # preserve positive tail shifted coefficients and enforce pointwise compact source-relative margins.
 A0=-DZ*scale;B0=W-1e-6*FF
 norms=np.maximum(np.max(abs(A0),axis=1),1e-12);A0/=norms[:,None];B0/=norms
 AT=-tail*scale;BT=np.array(baseTail,dtype=float)*.999
 tn=np.maximum(np.max(abs(AT),axis=1),1e-20);AT/=tn[:,None];BT/=tn
 A0=np.r_[A0,AT];B0=np.r_[B0,BT]
 for target in ('core','gap'):
  yy=(np.linspace(.3,.976,300)*A)**2 if target=='core' else (np.linspace(1.15,1.55,300)*A)**2
  ll=basis(yy);ff=erfcx(np.sqrt(yy))/np.sqrt(yy);ww=np.exp(-yy)*(ff+ll@u)
  base=min(ww);Lw=np.exp(-yy)[:,None]*(ll@Zf)
  for budget in (.48e-6,.55e-6,.60e-6,.66e-6,.75e-6,1e-6):
   An=np.r_[np.c_[A0,np.zeros(len(A0))],np.c_[-scale*Lw/base,np.ones(len(yy))]];Bn=np.r_[B0,ww/base]
   eq=np.r_[np.sum(Zf,axis=0),0][None,:];rhs=[(s0-budget)/scale];obj=np.r_[np.zeros(D),-1]
   ans=linprog(obj,A_ub=An,b_ub=Bn,A_eq=eq,b_eq=rhs,bounds=[(-250,250)]*D+[(None,None)],method='highs',options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9})
   if not ans.success:print('fail',len(contacts),target,budget,ans.message[:70]);continue
   # freeze exact rational free coefficients (decimal proposal), null constraints preserved exactly
   lam=[F(format(v,'.12g'))*F(1,10**6)for v in ans.x[:-1]]
   uv=[a+sum(t*z[j]for t,z in zip(lam,Z))for j,a in enumerate(u0)]
   tc=tailcoef([F(round(v*10**22),10**22)for v in uv]);tailok=min(tc)>0
   for y in contacts:
    dif=exactH([a-b for a,b in zip(uv,u0)]);assert ev(dif,y)==ev(dif,y,1)==0
   z=np.array(list(map(float,uv)));Y2=np.unique(np.r_[np.arange(.0001,40,.001),np.geomspace(.0001,40,15000)])
   f=erfcx(np.sqrt(Y2))/np.sqrt(Y2);h=basis(Y2)@z
   rel=np.min((f+h)/f)
   gain=ans.x[-1]*s0/budget
   print(len(contacts),target,budget,'gain',gain,'minrel',rel,'tail',tailok,flush=True)
   rows.append(dict(contacts=list(map(str,contacts)),target=target,budget=budget,nominal_gain=gain,minrel=rel,tailok=tailok,lam=list(map(str,lam)),u=list(map(str,[F(round(v*10**22),10**22)for v in uv]))))
print('RESULT',json.dumps(rows,separators=(',',':')))
