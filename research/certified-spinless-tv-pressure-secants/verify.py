from intervals import *
from itertools import product
from functools import lru_cache
from math import comb
from pathlib import Path
import json,hashlib
def gitsha(path):
 b=Path(path).read_bytes();return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
check(gitsha('final_composite.json')=='6bcf0ddb4f5069ef66262153e7b0ff2fe44e3f55' and gitsha('supplement_rows.json')=='e607a12f92020ec2ced5aa8fa3eef5ca7e7d1eb6')
SRC={"1_1":"d4966b37d007ee2072dc81d6bea695d86b4df2df","1_2":"305d72c1ab87cf456bbbe9f2e4f2a1ba2e31c5e4","1_4":"f37e472ec3710b7a0df4db5289dcd733d1a6eaed","2_1":"2919bbe903a11aeb476472fb01b064872364beb3","2_2":"e2c4d7e68908aeef8d2e51fa43793d8177e270d7","2_4":"fa442f26db8767646d0b715b2135086c819e6bff"}
for key,h in SRC.items():check(gitsha(f'source_{key}.json')==h)
L={1:{0:F(-317286574613,500000000000),1:F(-9449,16800),2:F(-7801,16800),4:F(-667,2100)},2:{0:F(-791053391,10**9),1:F(-51507572943109,10**14),2:F(-91807,300000),4:F(-849311,4800000),8:F(-326717,2880000)}}
U={1:{1:F(-97244096431,200000000000),2:F(-343733149667,10**12),4:F(-203719291371,10**12)},2:{1:F(-46031047701,10**11),2:F(-145573223,500000000),4:F(-4003314469,25000000000)}}
def geom(d):return (32,1)if d==1 else (8,8)
def N(d):a,b=geom(d);return a*b
def dim(d):n=N(d);return log(comb(n,n//2)).upper()/n
@lru_cache(None)
def cosk(k,L):
 j=k%L;j=min(j,L-j);return cos(PI*F(2*j,L))
def free_F(d,T):
 a,b=geom(d);m=a*b
 Z=[I(1)]+[I(0)]*(m//2)
 for x,y in product(range(a),range(b)):
  w=exp((2*cosk(x,a)+(2*cosk(y,b)if d==2 else I(0)))/T)
  Z=[Z[0]]+[Z[i]+w*Z[i-1]for i in range(1,len(Z))]
 f=-T*log(Z[-1])/m
 return f.lower(),f.upper()
RR=tuple(map(F,["1","9/8","5/4","3/2","7/4","2","5/2","3","4","5","6","8"]))
WW=tuple(map(F,["1/64","1/32","1/16","1/8","1/4","1/3","1/2","2/3","3/4","1","4/3","3/2","2"]))
@lru_cache(None)
def anchors(d):
 m=N(d)//2;out=[]
 for r,w in product(RR,WW):
  q=r+1/r;z=sum(F(comb(m,k)*comb(m-k,k))*q**(m-2*k)*w**k for k in range(m//2+1))
  out.append((log(r).lower(),log(w).lower(),log(z).upper()/(2*m)))
 return out
def clip(P,a,b,z):
 if not P:return []
 if a==b==0:return P if z>=0 else []
 R=[]
 for i,A in enumerate(P):
  B=P[(i+1)%len(P)];x=z-a*A[0]-b*A[1];y=z-a*B[0]-b*B[1]
  if x>=0 and (not R or R[-1]!=A):R.append(A)
  if (x<0 and y>0)or (x>0 and y<0):
   t=x/(x-y);q=(A[0]+t*(B[0]-A[0]),A[1]+t*(B[1]-A[1]))
   if not R or R[-1]!=q:R.append(q)
 if len(R)>1 and R[0]==R[-1]:R.pop()
 return R
def add(P,ls):
 for a,b,z in ls:
  P=clip(P,a,b,z)
  if not P:break
 return P
def aff(A,p):a,b,z=A;return a*p[0]+b*p[1]+z
def mn(A,P):return min(aff(A,p)for p in P)
def mx(A,P):return max(aff(A,p)for p in P)
def thermal_bounds(FS,d,v,t):
 key=(d,v,t);l,u=FS[key];cl=F(0);cu=F(d,2);kl=F(0);ku=-L[d][0];sl=F(0);su=dim(d);el=L[d][v];eu=F(v*d,2)
 for (dd,w,t2),(a,b) in FS.items():
  if dd!=d:continue
  if t2==t:
   if w>v:cl=max(cl,(a-u)/(w-v))
   elif w<v:cu=min(cu,(u-a)/(v-w))
  if w==v:
   if t2<t:
    sl=max(sl,(a-u)/(t-t2));el=max(el,(t*a-t2*u)/(t-t2))
   elif t2>t:
    su=min(su,(u-a)/(t2-t));eu=min(eu,(t2*u-t*a)/(t2-t))
  if w>0 and w!=v:
   h=F(v,w)
   if t2==t/h:
    if h<1:kl=max(kl,(h*a-u)/(1-h))
    else:ku=min(ku,(u-h*a)/(h-1))
 check(cl<=cu and kl<=ku and sl<=su and el<=eu)
 return cl,cu,kl,ku,sl,su,el,eu
def calc(FS,d,v,t,secants=True):
 l,u=FS[d,v,t];cl,cu,kl,ku,sl,su,el,eu=thermal_bounds(FS,d,v,t)if secants else (F(0),F(d,2),F(0),-L[d][0],F(0),dim(d),L[d][v],F(v*d,2))
 P=[(cl,el),(cu,el),(cu,eu),(cl,eu)]
 # All old same-geometry H(w) supports (including checker) and kinetic upper/lower.
 low=[(F(v-w),F(-1),-z)for w,z in L[d].items()]
 if d==2:low.append((F(v-6),F(-1),-F(-4078499,3600000)-1))
 low += [(F(v),F(-1),ku),(F(-v),F(1),-kl)]
 P=add(P,low);check(P)
 # Lower entropy affine: 0 already implied by sl, (E−F_U)/T.
 A=[(F(0),F(0),sl),(F(0),1/t,-u/t)]
 # Upper entropy: T secant / dimension, F_L, and exact prior canonical matching references.
 gamma=F(1,2*d)
 B=[(F(0),F(0),su),(F(0),1/t,-l/t)]+[(-gamma*(q*v+r),gamma*q,z)for q,r,z in anchors(d)]
 P=add(P,[(a-d1,b-e1,f-c)for a,b,c in A for d1,e1,f in B])
 check(P)
 # Smin exactly max of affine lower functions at minimum E, since both lower slopes nonnegative.
 emin=mn((0,1,0),P);emax=mx((0,1,0),P)
 smin=max(aff(a,(0,emin))for a in A)
 # For entropy max, exact feasibility of S>=x on projected polygon: all upper affine >=x.
 # Return outward upper after 24 rational bisections, stopping earlier when cap is feasible.
 def feasible(x):return bool(add(P,[(-a,-b,c-x)for a,b,c in B]))
 lo=smin;hi=min(mx(b,P)for b in B);check(lo<=hi)
 if not feasible(hi):
  for _ in range(24):
   mid=(lo+hi)/2
   if feasible(mid):lo=mid
   else:hi=mid
 Cmin=mn((1,0,0),P);Cmax=mx((1,0,0),P);Kmin=mn((v,-1,0),P);Kmax=mx((v,-1,0),P)
 neg=max(F(0),mn((F(v-2,2*d),F(-1,2*d),0),P))
 M=max(F(0),1-(8 if d==2 else 32)*Cmax)
 nn=1-F(4,d)*Cmax
 return dict(Cmin=Cmin,Cmax=Cmax,Kmin=Kmin,Kmax=Kmax,Emin=emin,Emax=emax,Smin=smin,Smax=hi,neg=neg,M2=M,strong_prob=M,staggered_nn_lower=nn,vertices=len(P),secants=[cl,cu,kl,ku,sl,su,el,eu])
R=json.load(open('final_composite.json'));R2={(r['d'],r['V'],F(r['T'])):r for r in json.load(open('supplement_rows.json'))}
old={};new={};orig={}
for r in R:
 d,v,t=r['d'],r['V'],F(r['T']);key=d,v,t;rr=R2[key]
 old[key]=(F(r['old']),min(U[d][v],F(rr['paired_upper'][0])))
 new[key]=(F(r['new']),min(F(r['upper']),old[key][1]))
 orig[key]=(L[d][v]-t*dim(d),U[d][v])
 check(new[key][0]>=old[key][0]and new[key][1]<=old[key][1])
for d,t in product([1,2],map(F,[1,2,4])):
 old[d,0,t]=new[d,0,t]=free_F(d,t)
 if d==2: old[d,8,t]=new[d,8,t]=(L[d][8]-t*dim(d),F(8*d,2))
for d,v in product([1,2],[1,2,4]):
 old[d,v,F(0)]=new[d,v,F(0)]=(L[d][v],U[d][v])
# Old official physical prior rows. At T4 use prior T5 weaker monotone extension for C/neg/NN only.
prev={(r['d'],r['V'],F(r['T'])):r['matching']for r in json.load(open('prior_comparators.json'))}
DOWNS={'Cmax','Kmax','Emax','Smax'}
KEYS=['Cmin','Cmax','Kmin','Kmax','Emin','Emax','Smin','Smax','neg','M2','strong_prob','staggered_nn_lower']
def down(x,m=10**9):x=F(x)*m;return F(x.numerator//x.denominator,m)
def up(x):return -down(-x)
def outgrid(o):return {k:str((up if k in DOWNS else down)(o[k]))for k in KEYS}
res=[]
for r in R:
 d,v,t=r['d'],r['V'],F(r['T'])
 A=outgrid(calc(orig,d,v,t,False));B=outgrid(calc(old,d,v,t));C=outgrid(calc(new,d,v,t))
 # Conservative comparison max/min with frozen earlier physical witness at exact T or next T=5.
 for k,x in prev.get((d,v,t),prev.get((d,v,F(5)),{})).items():
  if k not in KEYS:continue
  f=F(x);A[k]=str(min(F(A[k]),f)if k in DOWNS else max(F(A[k]),f))
 # New vs strongest of prior and old smaller-block pressure; keep stronger previous on nonwins.
 changes=[];newonly=[]
 for k in KEYS:
  a,b,c=map(F,[A[k],B[k],C[k]])
  base=min(a,b)if k in DOWNS else max(a,b)
  if (c<base if k in DOWNS else c>base):changes.append(k)
  C[k]=str(min(c,base)if k in DOWNS else max(c,base))
  if (F(C[k])<a if k in DOWNS else F(C[k])>a):newonly.append(k)
 row=dict(d=d,V=v,T=str(t),prior=A,old_composite=B,new=C,strict_vs_strongest=changes,strict_vs_prior=newonly)
 res.append(row);print(row,flush=True)
Path('rows.json').write_text(json.dumps(res,indent=2)+'\n')
print('STRICT', {k:sum(k in r['strict_vs_strongest']for r in res)for k in KEYS},flush=True)
