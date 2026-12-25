from fractions import Fraction as F
from mpmath import iv
iv.dps=65
I=iv.mpf;pi=iv.pi
def v(x):return I(x.numerator)/x.denominator
def high(x):
 s,m,e,b=x._mpi_[1];return F((-1 if s else 1)*m*(1<<max(e,0)),1<<max(-e,0))
def ceil44(x):return F((x.numerator*(1<<44))//x.denominator+1,1<<44)
def floor44(x):return F((x.numerator*(1<<44))//x.denominator,1<<44)
n=3/(32*pi);T=(3*pi*pi*n)**(I(2)/3)/2;beta=1/T;a=beta/2;mu=v(F(".1442485"))
assert T>I(".45") and T<I(".47")
assert F(1,8)+F(".15")<F(".612")*F(".45")
assert (pi*I(".45"))**2/I(".94")-I(".612")>I("1.51")
assert 1-iv.exp(-I("1.51"))>I(".77")
assert iv.exp(I(".612"))/I(".77")<3 and iv.exp(I(".306"))/I(".77")<2
def mills(K):
 return 2/pi**2*iv.exp(beta*mu-a*v(K*K))*(v(K)/(2*a)+1/(4*a*a*v(K)))
r=F(4);cum=mills(r);tails={}
# reverse cumulative right k² / left Fermi all 280 bins, independently exact geometry 
for i in reversed(range(120,400)):
 l=F(i,100);assert r-l==F(1,100)
 cum+=2/pi**2*v((r-l)*r*r)/(1+iv.exp(beta*(v(l*l)/2-mu)))
 tails[l]=cum;r=l
assert r==F(6,5) and len(tails)==280
ks=[F(i,20)for i in range(24,72)]
rho=[ceil44(high(v(k**3)/(3*pi*pi)))for k in ks]
e=[ceil44(min(high(mills(k)),high(tails[k])))for k in ks]
assert len(e)==48 and all(x>0 for x in e)
w0=F(".0129404")
# selected from exact author log; K=2,2.05,...,3.55. Recompute slopes from points, check directions.
sel=list(range(16,48));t=[];x=y=F(0)
for j in sel:
 X=rho[j];Y=max(F(0),w0-e[j]);t.append((Y-y)/(X-x));x,y=X,Y
assert all(F(0)<z<1 for z in t) and all(a>=b for a,b in zip(t,t[1:]))
t.append(F(0));lam=F(1);cost=F(0)
for p in range(2,11):
 lam+=t[0]**(p-1)
 for i,j in enumerate(sel):
  cost+=(t[i]**(p-1)-t[i+1]**(p-1))*e[j]+F(p-1,p)*(t[i]**p-t[i+1]**p)*rho[j]
assert floor44(lam)==F("2276932192265/2199023255552") and ceil44(cost)==F("4653434507/17592186044416")
print("PASS independent 65-digit reverse bins, exact rank tangent lambda",floor44(lam),"cost",ceil44(cost))
