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

import json
cstar=F('1.106102586708')
Alo,Ahi=sq(2*pl/sq(F(3))[1])[0],sq(2*ph/sq(F(3))[0])[1]
out=[]
for row in json.loads("[{\"contacts\":[\"25416447/1000000\",\"6637891/200000\"],\"target\":\"core\",\"budget\":4.8e-7,\"nominal_gain\":1.3784980631886927,\"minrel\":0.0000022031898669292415,\"tailok\":true,\"lam\":[\"-1/4000\",\"210874761953/1000000000000000\",\"1/4000\",\"1/4000\",\"-52675616441/250000000000000\",\"-1/4000\"],\"u\":[\"26777509485189/1000000000000000\",\"-25565227191213317267/5000000000000000000000\",\"7591934302869538523/10000000000000000000000\",\"-753561326581390711/5000000000000000000000\",\"191139470119650967/10000000000000000000000\",\"-121063312030871603/5000000000000000000000\",\"28731172208821187/2500000000000000000000\",\"-819372069988207/200000000000000000000\",\"5728857491846233/5000000000000000000000\",\"-2874890422631423/10000000000000000000000\"]},{\"contacts\":[\"25416447/1000000\",\"6637891/200000\"],\"target\":\"gap\",\"budget\":4.8e-7,\"nominal_gain\":1.3796344712196964,\"minrel\":0.000015706172426605636,\"tailok\":true,\"lam\":[\"1/4000\",\"1/4000\",\"1/4000\",\"-249390712833/1000000000000000\",\"-1/4000\",\"-1/4000\"],\"u\":[\"26777946476167/1000000000000000\",\"-12783735056891907753/2500000000000000000000\",\"1518410565662665249/2000000000000000000000\",\"-150712528391758623/1000000000000000000000\",\"191139510740349033/10000000000000000000000\",\"-121063312005058027/5000000000000000000000\",\"28731172208821187/2500000000000000000000\",\"-2560537718911611/625000000000000000000\",\"11457714983635109/10000000000000000000000\",\"-2874890422631423/10000000000000000000000\"]},{\"contacts\":[\"181461/12500\",\"25416447/1000000\",\"6637891/200000\"],\"target\":\"core\",\"budget\":4.8e-7,\"nominal_gain\":1.3785015346060834,\"minrel\":0.0000022057204204186662,\"tailok\":true,\"lam\":[\"-95754935287/500000000000000\",\"1/4000\",\"38336117551/200000000000000\",\"-1/4000\"],\"u\":[\"26777507906181/1000000000000000\",\"-12782609035182411841/2500000000000000000000\",\"3795965486010336099/5000000000000000000000\",\"-1507121628862052617/10000000000000000000000\",\"47784826502906099/2500000000000000000000\",\"-15132912679124641/625000000000000000000\",\"22984937305567909/2000000000000000000000\",\"-5121075418911989/1250000000000000000000\",\"11457715002160629/10000000000000000000000\",\"-1437445216985037/5000000000000000000000\"]},{\"contacts\":[\"181461/12500\",\"25416447/1000000\",\"6637891/200000\"],\"target\":\"gap\",\"budget\":4.8e-7,\"nominal_gain\":1.3793725937686772,\"minrel\":0.00001729431285877602,\"tailok\":true,\"lam\":[\"1/4000\",\"1/4000\",\"-249661049689/1000000000000000\",\"-1/4000\"],\"u\":[\"26777676139311/1000000000000000\",\"-12783067292621867079/2500000000000000000000\",\"151841915216904427/200000000000000000000\",\"-1507136927365843479/10000000000000000000000\",\"19114060626521549/1000000000000000000000\",\"-242126700232231837/10000000000000000000000\",\"114924691812222343/10000000000000000000000\",\"-5121075418911989/1250000000000000000000\",\"5728857480173029/5000000000000000000000\",\"-1437445216985037/5000000000000000000000\"]}]"):
 u=list(map(F,row['u']));H=exactH(u)
 assert H[-1]>0
 tail=[sum(H[k]*comb(k,j)*F(35)**(k-j)for k in range(j,len(H)))for j in range(len(H))]
 assert min(tail)>0
 R,br=bracket(H);marg=[];roots=[]
 for a,b in br:
  hmin,hmax=hor(H,a,b)
  for M in (32,128,512,2048):
   fl,fh=mills(b,M)
   if fl+hmin>0:break
  assert fl+hmin>0,(row['contacts'],row['target'],a,b,fl+hmin)
  fu=mills(a,M)[1];marg.append(low((fl+hmin)/fu,10**18));roots.append(dict(lo=str(low(a,10**28)),hi=str(up(b,10**28)),M=M,min=str(marg[-1])))
 C=up(2*ch-sum(u),10**15);assert C>cstar
 print('POS',row['contacts'],row['target'],len(br),float(min(marg)),float(C),flush=True)
 bounds=[]
 for a,b in [(F(0),F('.5')),(F(0),F('.95')),(F(0),F('.97')),(F(0),F('.976')),(F(0),F('.98')),(F('1.15'),F('1.55'))]:
  lo=low(a*Alo,10**10);hi=up(b*Ahi,10**10);v,n=min_cert(lo,hi);cap=up(2*(C-cstar)/v,10**12)
  bounds.append(dict(a=str(a),b=str(b),w=str(v),cap=str(cap),cells=n))
  print('WINDOW',a,b,float(v),float(cap),n,flush=True)
 out.append(dict(row=row,C=str(C),roots=roots,bounds=bounds,tailmin=str(min(tail))))
print('RESULT',json.dumps(out,separators=(',',':')))
