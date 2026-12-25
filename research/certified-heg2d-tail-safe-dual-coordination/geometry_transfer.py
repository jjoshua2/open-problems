from fractions import Fraction as F
from math import comb,factorial,isqrt
import sympy as sp,json
def at(x,n):
 a=sum((-1)**i*x**(2*i+1)/(2*i+1)for i in range(n));b=a+(-1)**n*x**(2*n+1)/(2*n+1);return min(a,b),max(a,b)
a,b=at(F(1,5),64);c,d=at(F(1,239),36);pl,ph=16*a-4*d,16*b-4*c
def sq(x,S=10**45):
 l=isqrt(x.numerator*S*S//x.denominator);return F(l,S),F(l if F(l*l,S*S)==x else l+1,S)
def up(x,S=10**15):return F(-((-x.numerator*S)//x.denominator),S)
def low(x,S=10**15):return F(x.numerator*S//x.denominator,S)
slo,shi=sq(pl)[0],sq(ph)[1];cl,ch=1/shi,1/slo
# Independent tighter exact interval implementations.
a,b=at(F(1,2),80);c,d=at(F(1,3),80);pl,ph=4*(a+c),4*(b+d)
slo,shi=sq(pl)[0],sq(ph)[1];cl,ch=1/shi,1/slo
# exact quadrature at fixed 1/400 step for disk union angles. 
# arccos(u)=2atan(sqrt((1-u)/(1+u))), upper via 21 terms through even index 20 (x<1).
def arc(t,r):
 if t<=r:return F(0)
 x=sq((t-r)/(t+r),10**24)[1]
 y=x/(1+sq(1+x*x,10**24)[0])
 # 4 atan(y) upper, y < .5; distinct expansion with range reduction.
 assert y<F(1,2)
 s=4*sum((-1)**i*y**(2*i+1)/(2*i+1)for i in range(31))
 return up(s,10**12)
R=F('1.55');J=F('.011801725369');srlo,srhi=sq(F(3),10**18)
derlo=1/srhi-2*ph/9;derhi=1/srlo-2*pl/9
assert derhi<0
def lineup(alpha,d):
 x=d-6
 return alpha*alpha*(2*srhi+x*(derhi if x>=0 else derlo))
def f_lower(alpha,d):
 x=pl/d
 s=sum((-1)**i*x**(2*i+1)/factorial(2*i+1)for i in range(10))  # negative last term lower
 c=sum((-1)**i*x**(2*i)/factorial(2*i)for i in range(11)) # positive last term upper
 assert s>0 and c>0
 return alpha*alpha*d*s/c

# Use exact integer angular quadrature after outward 10^-12 angular rounding.
S=10**12
piQ=int(low(pl,S)*S)
slopes=[F(v,1000)for v in (-168,-154,-140,-126,-112,-98,-94)]
for s in slopes:
 assert 2*srhi-f_lower(F(1),5)<=s<=f_lower(F(1),7)-2*srhi
def geom2(alpha):
 R=F('1.55');T=[F(i,400)for i in range(1,1001)]
 aa=[int(arc(t,alpha)*S)for t in T];rr=[int(arc(t,R)*S)for t in T]
 w=[2*i-1 for i in range(1,1001)]
 # all d, k exact lower area, baseline by rational sine/cos.
 values={}
 for d in range(3,64):
  base=f_lower(alpha,d)
  for k in range(7):
   m=min(k,d)
   v=F(sum(z*max(0,piQ-m*p-(d-m)*q)for z,p,q in zip(w,aa,rr)),S*400**2)
   values[k,d]=max(v,base)
 vals={}
 for s in slopes:
  vals[s]=[]
  for k in range(7):
   g=[(low(v-alpha**2*(2*srhi+s*(d-6)),10**10),d)for (kk,d),v in values.items()if kk==k]
   g.append((low(alpha**2*(F(piQ,S)-2*srhi-s*58),10**10),64))
   mu,d=min(g);vals[s].append((k,max(F(0),mu),d))
 return vals
# All radial coefficients below are pinned to one of four globally positive certified duals per row.
# Compute portable geometry once using the earlier independently audited angular quadrature.
X=json.load(open('frozen.json'));norm=2*srhi
alphas=list(map(F,['.95','.97','.976','.98']))
GEO={a:geom2(a) for a in alphas}
old={F('.95'):F('.004595349166'),F('.97'):F(3521541681,250000000000),F('.976'):F(22595557543,10**12),F('.98'):F(165512459,5000000000)}
def transfer(w,cores,J):
 rows=[];means=[]
 for alpha,B in cores.items():
  vals=GEO[alpha]
  Rout=F('1.15');s2lo=sq(F(2),10**18)[0]
  assert max(x*x+y*y-s2lo*x*y for x in (alpha,Rout)for y in (alpha,Rout))<alpha*alpha
  count=(1+2*Rout/alpha)**2;maxnear=count.numerator//count.denominator
  for k in range(7):
   mu,s,d=max((mu,s,d)for s,v in vals.items()for kk,mu,d in v if kk==k)
   if mu<=0:G=Gr=F(0)
   else:
    base=1-norm*(1-alpha**2)/mu;coef=1+norm*alpha**2/mu
    # common nonnegative slack constraint b/B+j/J<=1, maximize linear penalty.
    G=max(F(0),low(base-max(coef*B,J),10**12))
    Gr=max(F(0),low(base-max((coef+maxnear)*B,J),10**12))
   rows.append(dict(witness=w,alpha=str(alpha),k=k,mu=str(mu),slope=str(s),d=d,B=str(B),J=str(J),G=str(G),range=str(Gr),maxnear=maxnear))
  for s,v in vals.items():
   mm=[mu for k,mu,d in v];ls={F(0)}
   for i in range(7):
    for j in range(i+1,7):
     if mm[i]>mm[j]:ls.add(F(j-i)/(mm[i]-mm[j]))
   for lam in ls:
    A=min(F(7),min(F(k)+lam*mm[k]for k in range(7)))
    const=A-lam*norm*(1-alpha**2);co=A+lam*norm*alpha**2
    L=low(const-max(co*B,J),10**12)
    means.append(dict(witness=w,alpha=str(alpha),slope=str(s),lambda_=str(lam),A=str(A),B=str(B),J=str(J),L=str(L)))
 return rows,means
prior,oldmeans=transfer('prior',old,F('.011801725369'))
assert [max(F(x['G'])for x in prior if x['k']==k)for k in range(5)]==list(map(F,['.935641131775','.917706014574','.883134734688','.782343411766','.256695088209']))
assert max(F(x['L'])for x in oldmeans)==F('4.236393975605')
print('baseline old 28 geometry rows, 616 mean rows reproduce prior registered maxima',len(prior),len(oldmeans))
rows=[];means=[]
for i,v in enumerate(X):
 J=F(next(a['cap'] for a in v['bounds']if F(a['a'])==F('1.15')))
 cores={F(a['b']):F(a['cap']) for a in v['bounds']if F(a['a'])==0 and F(a['b']) in alphas}
 assert list(cores)==alphas
 a,b=transfer(i,cores,J);rows.extend(a);means.extend(b)
best=[]
for k in range(7):
 new=max((x for x in rows if x['k']==k),key=lambda x:F(x['G']));oldg=max(F(x['G'])for x in prior if x['k']==k)
 nr=max((x for x in rows if x['k']==k),key=lambda x:F(x['range']));oldr=max(F(x['range'])for x in prior if x['k']==k)
 best.append(dict(k=k,G=new,oldG=str(oldg),range=nr,oldrange=str(oldr)))
 print('k>=',k+1,'G',new['G'],'old',str(oldg),'alpha',new['alpha'],'witness',new['witness'],'range',nr['range'],'old',str(oldr),'alpha',nr['alpha'],'witness',nr['witness'])
bestmean=max(means,key=lambda x:F(x['L']))
print('best mean',bestmean,'old',max(F(x['L'])for x in oldmeans))
out=dict(rows=rows,means=sorted(means,key=lambda x:(x['witness'],F(x['alpha']),F(x['slope']),F(x['lambda_']))),best=best,bestmean=bestmean,oldmean=str(max(F(x['L'])for x in oldmeans)),prior_count=[len(prior),len(oldmeans)])
open('geometry-result.json','w').write(json.dumps(out,separators=(',',':')))
