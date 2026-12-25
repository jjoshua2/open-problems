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

# Independent tighter exact interval implementations.
a,b=at(F(1,2),80);c,d=at(F(1,3),80);pl,ph=4*(a+c),4*(b+d)
slo,shi=sq(pl)[0],sq(ph)[1];cl,ch=1/shi,1/slo
# Recurrence for L_n(2y), independent from binomial coefficient formula.
p0=[F(1)];p1=[F(1),F(-2)]
h=[F(0)]*len(H)
for n in range(1,20):
 if n%2==1:
  for j,v in enumerate(p1):h[j]+=u[n//2]*v
 p2=[F(0)]*(n+2)
 for j,v in enumerate(p1):p2[j]+=(2*n+1)*v/(n+1);p2[j+1]-=2*v/(n+1)
 for j,v in enumerate(p0):p2[j]-=n*v/(n+1)
 p0,p1=p1,p2
assert h==H
def poly_bounds(H,a,b):
 n=len(H)-1
 cs=[sum(H[i]*comb(i,j)*a**(i-j)*(b-a)**j for i in range(j,n+1))for j in range(n+1)]
 bs=[sum(cs[j]*F(comb(k,j),comb(n,j))for j in range(k+1))for k in range(n+1)]
 return min(bs),max(bs)
def expalt(y):
 s=sum(y**k/factorial(k) for k in range(100))
 t=y**100/factorial(100)/(1-y/101)
 return 1/(s+t),1/s
def erfcalt(x):
 s=sum((-1)**k*x**(2*k+1)/(factorial(k)*(2*k+1))for k in range(60))
 t=x**121/(factorial(60)*121)
 return 1-2*ch*(s+t),1-2*cl*s
def wi(a,b):
 assert 0<=a<=b<2
 hl,hh=poly_bounds(H,a*a,b*b)
 el,eh=expalt(b*b)[0],expalt(a*a)[1]
 return erfcalt(b)[0]/b+min(el*hl,el*hh,eh*hl,eh*hh),None
Alo,Ahi=sq(2*pl/sq(F(3))[1])[0],sq(2*ph/sq(F(3))[0])[1]
slack=F('1.106103248757836')-F('1.106102586708')
cores={F('.95'):F('.004595349166')}
for alpha,threshold in [(F('.97'),F('.000094')),(F('.976'),F('.0000586')),(F('.98'),F('.000040'))]:
 n=core(alpha,threshold);cores[alpha]=up(2*slack/threshold,10**12)
 print('core',str(alpha),str(threshold),n,str(cores[alpha]),flush=True)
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
rows=[];means=[]
for alpha,B in cores.items():
 vals=geom2(alpha);norm=2*srhi
 # Same audited nonnegative reserve: expected core removed and intershell count obey b/B + j/J<=1.
 # At R=1.55 all good given no [1.15,1.55]; strict outer boundary <1.15.
 Rout=F('1.15');s2lo=sq(F(2),10**18)[0]
 assert max(x*x+y*y-s2lo*x*y for x in (alpha,Rout)for y in (alpha,Rout))<alpha*alpha
 count=(1+2*Rout/alpha)**2;maxnear=count.numerator//count.denominator
 for k in range(7):
  mu,s,d=max((mu,s,d)for s,v in vals.items()for kk,mu,d in v if kk==k)
  if mu<=0:G=Gr=F(0)
  else:
   base=1-norm*(1-alpha**2)/mu;coef=1+norm*alpha**2/mu
   G=max(F(0),low(base-max(coef*B,J),10**12))
   Gr=max(F(0),low(base-max((coef+maxnear)*B,J),10**12))
  rows.append(dict(alpha=str(alpha),k=k,mu=str(mu),slope=str(s),d=d,B=str(B),G=str(G),range=str(Gr),maxnear=maxnear))
  print('optimized',alpha,k,float(mu),float(G),float(Gr),d,s,flush=True)
 # Lower mean ordered number of near retained neighbors. For fixed common slope, optimize rational lambda.
 for s,v in vals.items():
  mm=[mu for k,mu,d in v]
  ls={F(0)}
  for i in range(7):
   for j in range(i+1,7):
    if mm[i]>mm[j]:ls.add(F(j-i)/(mm[i]-mm[j]))
  for lam in ls:
   A=min(F(k)+lam*mm[k]for k in range(7))
   # m>=7 trivial since A<=6 (mu6 clipped baseline; if mu6>0 then use 7).
   A=min(A,F(7))
   # Conservative: subtract expected ordered intershell count, rather than losing all neighbors of marked tag.
   const=A-lam*norm*(1-alpha**2)
   co=A+lam*norm*alpha**2
   L=low(const-max(co*B,J),10**12)
   means.append(dict(alpha=str(alpha),slope=str(s),lambda_=str(lam),A=str(A),L=str(L)))
print('MEANBEST',max(means,key=lambda x:F(x['L'])))
e=json.loads("{\"rows\":[{\"alpha\":\"19/20\",\"k\":0,\"mu\":\"10224376381/2000000000\",\"slope\":\"-21/125\",\"d\":7,\"B\":\"2297674583/500000000000\",\"G\":\"115266336701/125000000000\",\"range\":\"437988974739/500000000000\",\"maxnear\":11},{\"alpha\":\"19/20\",\"k\":1,\"mu\":\"37512268407/10000000000\",\"slope\":\"-7/50\",\"d\":6,\"B\":\"2297674583/500000000000\",\"G\":\"898161088979/1000000000000\",\"range\":\"850988763267/1000000000000\",\"maxnear\":11},{\"alpha\":\"19/20\",\"k\":2,\"mu\":\"12322622161/5000000000\",\"slope\":\"-47/500\",\"d\":5,\"B\":\"2297674583/500000000000\",\"G\":\"42557680841/50000000000\",\"range\":\"801981760723/1000000000000\",\"maxnear\":11},{\"alpha\":\"19/20\",\"k\":3,\"mu\":\"1201984193/1000000000\",\"slope\":\"-47/500\",\"d\":4,\"B\":\"2297674583/500000000000\",\"G\":\"702458547849/1000000000000\",\"range\":\"651909707023/1000000000000\",\"maxnear\":11},{\"alpha\":\"19/20\",\"k\":4,\"mu\":\"3139782923/10000000000\",\"slope\":\"-47/500\",\"d\":4,\"B\":\"2297674583/500000000000\",\"G\":\"0\",\"range\":\"0\",\"maxnear\":11},{\"alpha\":\"19/20\",\"k\":5,\"mu\":\"673364499/10000000000\",\"slope\":\"-47/500\",\"d\":5,\"B\":\"2297674583/500000000000\",\"G\":\"0\",\"range\":\"0\",\"maxnear\":11},{\"alpha\":\"19/20\",\"k\":6,\"mu\":\"0\",\"slope\":\"-47/500\",\"d\":6,\"B\":\"2297674583/500000000000\",\"G\":\"0\",\"range\":\"0\",\"maxnear\":11},{\"alpha\":\"97/100\",\"k\":0,\"mu\":\"9971235777/2000000000\",\"slope\":\"-21/125\",\"d\":7,\"B\":\"3521541681/250000000000\",\"G\":\"37425645271/40000000000\",\"range\":\"780693297811/1000000000000\",\"maxnear\":11},{\"alpha\":\"97/100\",\"k\":1,\"mu\":\"36746590739/10000000000\",\"slope\":\"-63/500\",\"d\":6,\"B\":\"3521541681/250000000000\",\"G\":\"458853007287/500000000000\",\"range\":\"76275818061/100000000000\",\"maxnear\":11},{\"alpha\":\"97/100\",\"k\":2,\"mu\":\"3048290987/1250000000\",\"slope\":\"-47/500\",\"d\":5,\"B\":\"3521541681/250000000000\",\"G\":\"27597960459/31250000000\",\"range\":\"182046725181/250000000000\",\"maxnear\":11},{\"alpha\":\"97/100\",\"k\":3,\"mu\":\"762399133/625000000\",\"slope\":\"-47/500\",\"d\":4,\"B\":\"3521541681/250000000000\",\"G\":\"390221818211/500000000000\",\"range\":\"312747901229/500000000000\",\"maxnear\":11},{\"alpha\":\"97/100\",\"k\":4,\"mu\":\"3273375903/10000000000\",\"slope\":\"-47/500\",\"d\":4,\"B\":\"3521541681/250000000000\",\"G\":\"220219677367/1000000000000\",\"range\":\"65271843403/1000000000000\",\"maxnear\":11},{\"alpha\":\"97/100\",\"k\":5,\"mu\":\"702015133/10000000000\",\"slope\":\"-47/500\",\"d\":5,\"B\":\"3521541681/250000000000\",\"G\":\"0\",\"range\":\"0\",\"maxnear\":11},{\"alpha\":\"97/100\",\"k\":6,\"mu\":\"0\",\"slope\":\"-47/500\",\"d\":6,\"B\":\"3521541681/250000000000\",\"G\":\"0\",\"range\":\"0\",\"maxnear\":11},{\"alpha\":\"122/125\",\"k\":0,\"mu\":\"2473566303/500000000\",\"slope\":\"-21/125\",\"d\":7,\"B\":\"22595557543/1000000000000\",\"G\":\"929125399207/1000000000000\",\"range\":\"340287133117/500000000000\",\"maxnear\":11},{\"alpha\":\"122/125\",\"k\":1,\"mu\":\"36509697489/10000000000\",\"slope\":\"-63/500\",\"d\":6,\"B\":\"22595557543/1000000000000\",\"G\":\"455992715881/500000000000\",\"range\":\"663434298789/1000000000000\",\"maxnear\":11},{\"alpha\":\"122/125\",\"k\":2,\"mu\":\"2430032277/1000000000\",\"slope\":\"-47/500\",\"d\":5,\"B\":\"22595557543/1000000000000\",\"G\":\"879116517927/1000000000000\",\"range\":\"315282692477/500000000000\",\"maxnear\":11},{\"alpha\":\"122/125\",\"k\":3,\"mu\":\"1530564743/1250000000\",\"slope\":\"-47/500\",\"d\":4,\"B\":\"22595557543/1000000000000\",\"G\":\"391171705883/500000000000\",\"range\":\"533792278793/1000000000000\",\"maxnear\":11},{\"alpha\":\"122/125\",\"k\":4,\"mu\":\"1656998259/5000000000\",\"slope\":\"-47/500\",\"d\":4,\"B\":\"22595557543/1000000000000\",\"G\":\"256695088209/1000000000000\",\"range\":\"2035988809/250000000000\",\"maxnear\":11},{\"alpha\":\"122/125\",\"k\":5,\"mu\":\"177681679/2500000000\",\"slope\":\"-47/500\",\"d\":5,\"B\":\"22595557543/1000000000000\",\"G\":\"0\",\"range\":\"0\",\"maxnear\":11},{\"alpha\":\"122/125\",\"k\":6,\"mu\":\"0\",\"slope\":\"-47/500\",\"d\":6,\"B\":\"22595557543/1000000000000\",\"G\":\"0\",\"range\":\"0\",\"maxnear\":11},{\"alpha\":\"49/50\",\"k\":0,\"mu\":\"4921343907/1000000000\",\"slope\":\"-21/125\",\"d\":7,\"B\":\"165512459/5000000000\",\"G\":\"916645407089/1000000000000\",\"range\":\"552517997289/1000000000000\",\"maxnear\":11},{\"alpha\":\"49/50\",\"k\":1,\"mu\":\"9087884183/2500000000\",\"slope\":\"-63/500\",\"d\":6,\"B\":\"165512459/5000000000\",\"G\":\"449432603223/500000000000\",\"range\":\"267368898323/500000000000\",\"maxnear\":11},{\"alpha\":\"49/50\",\"k\":2,\"mu\":\"189407063/78125000\",\"slope\":\"-47/500\",\"d\":5,\"B\":\"165512459/5000000000\",\"G\":\"432445039761/500000000000\",\"range\":\"250381334861/500000000000\",\"maxnear\":11},{\"alpha\":\"49/50\",\"k\":3,\"mu\":\"12278149089/10000000000\",\"slope\":\"-47/500\",\"d\":4,\"B\":\"165512459/5000000000\",\"G\":\"765476373937/1000000000000\",\"range\":\"401348964137/1000000000000\",\"maxnear\":11},{\"alpha\":\"49/50\",\"k\":4,\"mu\":\"417652011/1250000000\",\"slope\":\"-47/500\",\"d\":4,\"B\":\"165512459/5000000000\",\"G\":\"226724274559/1000000000000\",\"range\":\"0\",\"maxnear\":11},{\"alpha\":\"49/50\",\"k\":5,\"mu\":\"716564283/10000000000\",\"slope\":\"-47/500\",\"d\":5,\"B\":\"165512459/5000000000\",\"G\":\"0\",\"range\":\"0\",\"maxnear\":11},{\"alpha\":\"49/50\",\"k\":6,\"mu\":\"0\",\"slope\":\"-47/500\",\"d\":6,\"B\":\"165512459/5000000000\",\"G\":\"0\",\"range\":\"0\",\"maxnear\":11}]}"); assert all(F(x['G'])>=F(y['G']) and F(x['range'])>=F(y['range']) for x,y in zip(rows,e['rows'])); assert max(F(x['L']) for x in means)>=F(847278795121,200000000000); print('ALTERNATE GEOMETRY AND BERNSTEIN CORE PASS',len(rows),len(means),max(F(x['L']) for x in means))
