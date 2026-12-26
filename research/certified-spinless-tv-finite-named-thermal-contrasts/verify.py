from fractions import Fraction as F
from itertools import product,combinations
from functools import lru_cache
from math import floor,ceil,comb
import sys,json
sys.path.insert(0,'qmbl_hubbard_gt_patch')
from intervals import I,PI,cos,exp,log
high,low,pressure,probes,trials=json.loads(sys.argv[1])
HA={(x['d'],x['V'],F(x['T'])):x['new']for x in high}
LO={(x['d'],x['V'],F(x['T'])):x['matching']for x in low}
PR={(x['d'],x['V'],F(x['T'])):(F(x['new']),F(x['upper']))for x in pressure}
L={1:{0:F(-317286574613,500000000000),1:F(-9449,16800),2:F(-7801,16800),4:F(-667,2100)},2:{0:F(-791053391,10**9),1:F(-51507572943109,10**14),2:F(-91807,300000),4:F(-849311,4800000),8:F(-326717,2880000)}}
oldU={1:{1:F(-97244096431,200000000000),2:F(-343733149667,10**12),4:F(-203719291371,10**12)},2:{1:F(-46031047701,10**11),2:F(-145573223,500000000),4:F(-4003314469,25000000000)}}
U={d:dict(v)for d,v in oldU.items()}
for r in trials:U[1][r['V']]=min(U[1][r['V']],F(r['site']))
def N(d):return 32 if d==1 else 64
def dim(d):return log(comb(N(d),N(d)//2)).upper()/N(d)
def cinf(d):
 n=N(d);k=n//2;return F(d*k*(k-1),n*(n-1))
def cosfrac(x):
 x=F(x)%1;x=min(x,1-x);return cos(2*PI*x)
@lru_cache(None)
def occupation(d,T):
 a,b=(32,1)if d==1 else (8,8);n=a*b;k=n//2
 Z=[I(1)]+[I(0)]*k;A=[I(0)]*(k+1);B=A[:];Q=A[:]
 for x,y in product(range(a),range(b)):
  cr=cosfrac(F(x,a));si=cosfrac(F(1,4)-F(x,a));w=exp(2*(cr+(cosfrac(F(y,b))if d==2 else I(0)))/T)
  for j in range(k,0,-1):
   z,ax,ay,q=Z[j-1],A[j-1],B[j-1],Q[j-1]
   Q[j]=Q[j]+w*(q+2*(cr*ax+si*ay)+z);A[j]=A[j]+w*(ax+cr*z);B[j]=B[j]+w*(ay+si*z);Z[j]=Z[j]+w*z
 assert Z[k].l>0
 moment=(Q[k]/Z[k]/n**2).lower();assert moment>0
 c=F(d,4)-d*moment
 return F(ceil(c*10**12),10**12),(-T*log(Z[k])/n).lower()
@lru_cache(None)
def refs(d):
 RR=tuple(map(F,["1","9/8","5/4","3/2","7/4","2","5/2","3","4","5","6","8"]))
 WW=tuple(map(F,["1/64","1/32","1/16","1/8","1/4","1/3","1/2","2/3","3/4","1","4/3","3/2","2"]))
 m=N(d)//2;out=[]
 for r,w in product(RR,WW):
  q=r+1/r;z=sum(F(comb(m,k)*comb(m-k,k))*q**(m-2*k)*w**k for k in range(m//2+1))
  out.append((log(r).lower(),log(w).lower(),log(z).upper()/(2*m)))
 return out
def clip(P,a,b,z):
 if not P:return []
 R=[]
 for x,y in zip(P,P[1:]+P[:1]):
  q=z-a*x[0]-b*x[1];w=z-a*y[0]-b*y[1]
  if q>=0:R.append(x)
  if (q<0<w)or(w<0<q):
   t=q/(q-w);R.append((x[0]+t*(y[0]-x[0]),x[1]+t*(y[1]-x[1])))
 return list(dict.fromkeys(R))
def constrain(P,ls):
 for a,b,z in ls:
  P=clip(P,a,b,z)
  if not P:break
 return P
def outlow(x):return F(floor(x*10**9),10**9)
def outhi(x):return F(ceil(x*10**9),10**9)
def interval(P,A,B):
 return min(A*c+B*e for c,e in P),max(A*c+B*e for c,e in P)
def calc(d,V,T):
 # previous exact low and high rows; high uses complete old joint bounds as initial rectangle.
 d0=F(d,2);kfree=-L[d][0];elo=L[d][V];ehi=U[d][V]+T*dim(d)if T>0 else U[d][V]
 if T>0:ehi=min(ehi,V*cinf(d))
 cmin=F(0);cmax=F(d,4);kmin=F(0);kmax=kfree
 sl=F(0);su=dim(d)
 if (d,V,T)in LO:
  r=LO[d,V,T];cmin=max(cmin,F(r['Cmin']));cmax=min(cmax,F(r['Cmax']))
 if (d,V,T)in HA:
  r=HA[d,V,T]
  cmin=max(cmin,F(r['Cmin']));cmax=min(cmax,F(r['Cmax']));kmin=max(kmin,F(r['Kmin']));kmax=min(kmax,F(r['Kmax']))
  elo=max(elo,F(r['Emin']));ehi=min(ehi,F(r['Emax']));sl=max(sl,F(r['Smin']));su=min(su,F(r['Smax']))
 freecap=F(d,4)if T==0 else occupation(d,T)[0]
 cmax=min(cmax,freecap)
 P=[(cmin,elo),(cmax,elo),(cmax,ehi),(cmin,ehi)]
 assert cmin<=cmax and elo<=ehi
 # energy supports for actual arbitrary state and exact checker envelope
 ops=[(F(V-w),F(-1),-z)for w,z in L[d].items()]
 if d==2:ops.append((F(V-6),F(-1),-F(-4078499,3600000)-1))
 ops += [(F(V),F(-1),kmax),(F(-V),F(1),-kmin)]
 P=constrain(P,ops);assert P
 # derive new full joint pressure variational inequalities on same canonical state. Entropy upper references valid for all T.
 if T>0:
  FU=min(U[d][V],PR[d,V,T][1])if (d,V,T)in PR else U[d][V]
  A=[(F(0),F(0),sl),(F(0),1/T,-FU/T)]
  B=[(F(0),F(0),su)]
  gam=F(1,2*d)
  for q,r,z in refs(d):B.append((-gam*(q*V+r),gam*q,z))
  # all independently audited same geometry V,T pressure lower anchors.
  for(m,w,t),(l,u)in PR.items():
   if m==d:B.append((F(w-V,t),1/t,-l/t))
  # certified new off-list forward probes at exact T', no state interpolation.
  for r in probes:
   if r['d']==d:
    w,t=F(r['V']),F(r['T']);l=F(r['floor']);B.append(((w-V)/t,1/t,-l/t))
  # exact finite free canonical pressure lower at all T1,2,4 and target T; ground free kinetic already included.
  for t in sorted({T,F(1),F(2),F(4)}):
   l=occupation(d,t)[1];B.append((-F(V,t),1/t,-l/t))
  P=constrain(P,[(a-d1,b-e1,f-c)for a,b,c in A for d1,e1,f in B]);assert P,(d,V,T)
 c=interval(P,1,0);e=interval(P,0,1);k=interval(P,V,-1)
 nu=interval(P,V-2,-1) # k−2c = (V−2)c−e; ordinary ordered-mode negativity exact finite Gibbs symmetry.
 # all previous positive lower negativity preserved; T0 no uniform local RDM symmetry needed, lower on mean only.
 prevneg=F(0)
 if(d,V,T)in LO:prevneg=max(prevneg,F(LO[d,V,T]['neg']))
 if(d,V,T)in HA:prevneg=max(prevneg,F(HA[d,V,T]['neg']))
 neglo=max(F(0),outlow(nu[0]/(2*d)),prevneg)
 neghi=outhi(max(F(0),nu[1]/(2*d)))if T>0 else F(1,2)
 assert neglo<=neghi,(d,V,T)
 return dict(C=[str(outlow(c[0])),str(outhi(c[1]))],K=[str(outlow(k[0])),str(outhi(k[1]))],E=[str(outlow(e[0])),str(outhi(e[1]))],staggered_nn=[str(outlow(1-F(4,d)*c[1])),str(outhi(1-F(4,d)*c[0]))],neg=[str(neglo),str(neghi)],free_C_upper=str(freecap),vertices=len(P))
Tvals=list(map(F,["0","1/20","1/10","1/5","3/10","2/5","1/2","3/5","3/4","1","2","4"]))
out=[];pairs=[]
for d,V in product([1,2],[1,2,4]):
 rows={T:calc(d,V,T)for T in Tvals}
 for t,v in rows.items():
  out.append(dict(d=d,V=V,T=str(t),**v))
  
 for a,b in combinations(Tvals,2):
  result={}
  for k in ['C','K','E','staggered_nn','neg']:
   x,y=map(F,rows[a][k]);z,w=map(F,rows[b][k]);inc=z-y;dec=x-w
   result[k]=dict(status='increase'if inc>0 else 'decrease'if dec>0 else 'overlap',margin=str(max(inc,dec,F(0))))
  pairs.append(dict(d=d,V=V,cold=str(a),hot=str(b),result=result))
print('FINAL',json.dumps(dict(rows=out,pairs=pairs),separators=(',',':')))
