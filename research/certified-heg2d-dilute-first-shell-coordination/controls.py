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

u=[F(a,b)for a,b in zip(DATA[-1][1],DATA[-1][2])];H=exactH(u);C=2*ch-sum(u)
def expI(y):
 assert 0<=y<=20
 n=80;s=sum(y**k/factorial(k)for k in range(n));tail=y**n/factorial(n)/(1-y/(n+1))
 return 1/(s+tail),1/s
def erfcI(s):
 assert 0<=s<=2
 # sin-like alternating tail. n=40, sum through k39 (negative), next positive.
 q=sum((-1)**k*s**(2*k+1)/(factorial(k)*(2*k+1))for k in range(40))
 nxt=s**81/(factorial(40)*81)
 assert q>=0 and s*s<40
 return 1-2*ch*(q+nxt),1-2*cl*q
def taylorI(H,a,b):
 m=(a+b)/2;r=(b-a)/2
 t=[sum(H[i]*comb(i,j)*m**(i-j)for i in range(j,len(H)))for j in range(len(H))]
 rad=sum(abs(t[j])*r**j for j in range(1,len(H)));return t[0]-rad,t[0]+rad
def wi(a,b):
 al,ah=a*a,b*b;hl,hh=taylorI(H,al,ah)
 el=expI(ah)[0];eh=expI(al)[1]
 if b<=2:
  # direct erfc/s decreasing, s=0 singular upper unnecessary.
  ql=erfcI(b)[0]/b
  l=ql+min(el*hl,el*hh,eh*hl,eh*hh)
  if a==0:return l,None
  qu=erfcI(a)[1]/a
  return l,qu+max(el*hl,el*hh,eh*hl,eh*hh)
 fl=mills(ah,32)[0];fu=mills(al,32)[1]
 return min(el*(fl+hl),eh*(fl+hl)),max(el*(fu+hh),eh*(fu+hh))
# threshold search for certified lower over interval: point samples exact upper at endpoints and middle; positive target
# chosen as 99% of nominal upper, adaptive split. If threshold cannot be proven by modest budget, reduce threshold.
def min_cert(a,b):
 mids=[a+(b-a)*F(i,200)for i in range(1,201)]
 hi=min(wi(s,s)[1]for s in mids)
 assert hi>0
 for f in (F(99,100),F(95,100),F(9,10),F(3,4),F(1,2)):
  target=low(hi*f,10**14);assert target>0
  stack=[(a,b)];cnt=0;ok=True
  while stack:
   lo,hi2=stack.pop();l,_=wi(lo,hi2);cnt+=1
   if l>=target:continue
   if cnt>300000 or hi2-lo<F(1,10**7):ok=False;break
   m=(lo+hi2)/2
   stack.append((lo,m));stack.append((m,hi2))
  if ok:return target,cnt
 raise RuntimeError(('min fail',a,b,hi))

# Fixed proposals from numerical screen, not proof. Exact w interval tester.
Alo,Ahi=sq(2*pl/sq(F(3))[1])[0],sq(2*ph/sq(F(3))[0])[1]
def core(alpha,target):
 lo0=F(0);hi0=up(alpha*Ahi,10**10)
 stack=[(lo0,hi0)];count=0
 while stack:
  lo,hi=stack.pop();l,_=wi(lo,hi);count+=1
  if l>=target:continue
  assert count<300000 and hi-lo>F(1,10**8),(alpha,target,lo,hi,l)
  m=(lo+hi)/2;stack.extend([(lo,m),(m,hi)])
 return count
slack=F('1.106103248757836')-F('1.106102586708')
cores={F('.95'):F('.004595349166')}
for alpha,threshold in [(F('.97'),F('.000094')),(F('.976'),F('.0000586')),(F('.98'),F('.000040'))]:
 n=core(alpha,threshold);cores[alpha]=up(2*slack/threshold,10**12)
 print('core',str(alpha),str(threshold),n,str(cores[alpha]),flush=True)
# exact quadrature at fixed 1/400 step for disk union angles. 
# arccos(u)=2atan(sqrt((1-u)/(1+u))), upper via 21 terms through even index 20 (x<1).
def arc(t,r):
 if t<=r:return F(0)
 x=sq((t-r)/(t+r),10**18)[1];assert x<1
 s=2*sum((-1)**i*x**(2*i+1)/(2*i+1)for i in range(21))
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
def geom(alpha,R):
 # Numerical proposal fixed. Integrate t where 0..5/2 sufficient for useful bound; discard outer tail positive.
 T=[F(i,400)for i in range(1,1001)]
 aa=[arc(t,alpha)for t in T];rr=[arc(t,R)for t in T]
 w=[(2*i-1)*F(1,400**2)for i in range(1,1001)] # t_hi²-t_lo²
 results=[]
 # exact rational finite d=3..63, tail d>=64 using f>=pi
 for k in range(7):
  gaps=[]
  for d in range(3,64):
   m=min(k,d)
   val=sum(v*max(F(0),pl-m*p-(d-m)*q)for v,p,q in zip(w,aa,rr))
   base=f_lower(alpha,d)
   gaps.append((low(max(val,base)-lineup(alpha,d),10**10),d))
  gaps.append((low(alpha**2*pl-lineup(alpha,64),10**10),64))
  mu,d=min(gaps);results.append((k,mu,d))
 return results
rows=[]
for alpha,B in cores.items():
 for R0 in [F('1.15'),F('1.55')]:
  r=geom(alpha,R0);print('geometry',alpha,R0,flush=True)
  normhi=2*srhi
  for k,mu,d in r:
   if mu<=0: G=F(0)
   else:G=max(F(0),low((1-B)-normhi*(1-alpha**2*(1-B))/mu-(J if R0>F('1.15')else 0),10**12))
   # actual coordination range no discarded neighbor: count at most floor disk packing ratio per discarded tag.
   # 7 angular max: 2 outer vs mixed squared distances at pi/4, use sqrt2 lower; max convex in each radius.
   Rout=F('1.15');s2lo=sq(F(2),10**18)[0]
   assert max(x*x+y*y-s2lo*x*y for x in (alpha,Rout)for y in (alpha,Rout))<alpha*alpha
   count=(1+2*Rout/alpha)**2
   # all retained disks inside larger disk centered at deleted point and disjoint; for asymptotic torus shortest period >2*(Rout+alpha/2)a.
   maxnear=count.numerator//count.denominator
   good=max(F(0),G-maxnear*B)
   row=dict(alpha=str(alpha),R=str(R0),k=k,mu=str(mu),d=d,B=str(B),G=str(G),maxnear=maxnear,range=str(good))
   rows.append(row);print(k,float(mu),d,float(G),float(good),flush=True)
print('RESULT',json.dumps(rows,separators=(',',':')))
