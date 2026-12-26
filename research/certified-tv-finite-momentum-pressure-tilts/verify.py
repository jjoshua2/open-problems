#!/usr/bin/env python3
"""All certificate decisions use directed fixed-point integer arithmetic.
Analytic GT/Fischer and variational arguments in README. TDL midpoint error explicit."""
from fractions import Fraction as F
from math import isqrt
from itertools import combinations
D=1<<90
def check(c):
 if not c: raise RuntimeError("failed enclosure")
def ceildiv(x,d):return -((-x)//d)
class I:
 __slots__=('l','u')
 def __init__(self,x=0):
  if isinstance(x,I):self.l=x.l;self.u=x.u;return
  z=F(x)*D;self.l=z.numerator//z.denominator;self.u=ceildiv(z.numerator,z.denominator)
 @classmethod
 def raw(cls,l,u):
  a=object.__new__(cls);a.l=l;a.u=u;return a
 def __add__(a,b):
  b=I(b);return I.raw(a.l+b.l,a.u+b.u)
 __radd__=__add__
 def __neg__(a):return I.raw(-a.u,-a.l)
 def __sub__(a,b):return a+-I(b)
 def __rsub__(a,b):return I(b)+-a
 def __mul__(a,b):
  b=I(b);z=(a.l*b.l,a.l*b.u,a.u*b.l,a.u*b.u);return I.raw(min(z)//D,ceildiv(max(z),D))
 __rmul__=__mul__
 def __truediv__(a,b):
  b=I(b);check(b.l>0 or b.u<0)
  if b.u<0:return (-a)/(-b)
  z=(a.l*D//b.l,a.l*D//b.u,a.u*D//b.l,a.u*D//b.u)
  w=(ceildiv(a.l*D,b.l),ceildiv(a.l*D,b.u),ceildiv(a.u*D,b.l),ceildiv(a.u*D,b.u))
  return I.raw(min(z),max(w))
 def __rtruediv__(a,b):return I(b)/a
 def __pow__(a,n):
  check(isinstance(n,int) and n>=0);b=I(1)
  while n:
   if n&1:b=b*a
   a=a*a;n//=2
  return b
 def sqrt(a):
  check(a.l>=0);l=isqrt(a.l*D);u=isqrt(a.u*D)
  return I.raw(l,u+(u*u<a.u*D))
 def lower(a):return F(a.l,D)
 def upper(a):return F(a.u,D)
def expand(a,r):
 r=I(r);return I.raw(a.l-r.u,a.u+r.u)
def exp_pos(x):
 # point or nonnegative interval, norm down to <=1/4.
 check(x.l>=0)
 m=0
 while x.u>D//4:x=x/2;m+=1
 s=I(1);v=I(1)
 for k in range(1,27):v=v*x/k;s=s+v
 rem=v*x/27/(1-x/28)
 s=I.raw(s.l,s.u+rem.u)
 for _ in range(m):s=s*s
 return s
def exp(a):
 a=I(a)
 if a.l>=0:return exp_pos(a)
 if a.u<=0:return 1/exp_pos(-a)
 return I.raw((1/exp_pos(I.raw(-a.l,-a.l))).l,exp_pos(I.raw(a.u,a.u)).u)
def log1_2(a):
 # [1,2] (endpoints may have interval rounding +/-1 ulp)
 u=(a-1)/(a+1);u2=u*u
 s=u;v=u
 for k in range(1,35):v=v*u2;s+=v/(2*k+1)
 # |u|<=1/3 plus tiny rounding, remainder geometric
 rem=2*v*u2/71/(1-u2)
 return expand(2*s,max(abs(rem.l),abs(rem.u))/F(D))
LN2=log1_2(I(2))
def logpt(x):
 check(x>0);k=x.bit_length()-D.bit_length()
 a=I.raw(x,x)
 if k>=0:a=a/(1<<k)
 else:a=a*(1<<(-k))
 check(a.l>=D-2 and a.u<=2*D+2)
 return log1_2(a)+k*LN2
def log(a):
 a=I(a);check(a.l>0)
 return I.raw(logpt(a.l).l,logpt(a.u).u)
def atan(x,N=45):
 a=sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(N))
 b=a+(-1)**N*x**(2*N+1)/(2*N+1)
 return I.raw(I(min(a,b)).l,I(max(a,b)).u)
PI=16*atan(F(1,5))-4*atan(F(1,239))
def cos(a):
 v=I(1);s=v;z=a*a
 for j in range(1,33):v=-v*z/((2*j-1)*(2*j));s+=v
 # Lagrange/Taylor even degree 64; next nonzero term 66, bound by alternating
 rem=v*z/(65*66)
 return expand(s,F(max(abs(rem.l),abs(rem.u)),D))

# Exact finite t-V momentum-moment pressure tilts, no oscillator/spatial approximation.
# Directed version of earlier independently audited intervals above; no floating decisions.
from collections import Counter
from itertools import product
from functools import lru_cache
from math import comb,floor,ceil
import json
LOW=[{"T":"0","Q_L":"7808193407/18750000000","prob_L":"7808193407/18750000000","C_U":"10941806593/150000000000","new_C_U":"36472689/500000000"},{"T":"1/40","Q_L":"22035613876120951297/59303888253612881250","prob_L":"22035613876120951297/59303888253612881250","C_U":"37268274377491929953/474431106028903050000"},{"T":"1/20","Q_L":"9542504424920951297/29303888253612881250","prob_L":"9542504424920951297/29303888253612881250","C_U":"19761383828691929953/234431106028903050000","new_C_U":"77733643/1000000000"},{"T":"9/100","Q_L":"35910102019488561673/143734994282515931250","prob_L":"35910102019488561673/143734994282515931250","C_U":"107824892263027369577/1149879954260127450000"},{"T":"1/10","Q_L":"3295949699320951297/14303888253612881250","prob_L":"3295949699320951297/14303888253612881250","C_U":"11007938554291929953/114431106028903050000","new_C_U":"41455073/500000000"},{"T":"11/100","Q_L":"30008891966930464267/142342770789741693750","prob_L":"30008891966930464267/142342770789741693750","C_U":"112333878822811229483/1138742166317933550000"},{"T":"3/25","Q_L":"6764571735162853891/35411664760838643750","prob_L":"6764571735162853891/35411664760838643750","C_U":"28647093025675789859/283293318086709150000"},{"T":"3/20","Q_L":"3641294372362853891/27911664760838643750","prob_L":"3641294372362853891/27911664760838643750","C_U":"24270370388475789859/223293318086709150000"},{"T":"79/500","Q_L":"79229939203955152463/695007172035417618750","prob_L":"79229939203955152463/695007172035417618750","C_U":"615777232831462466287/5560057376283340950000"},{"T":"159/1000","Q_L":"155509273381631256223/1389318232324448118750","prob_L":"155509273381631256223/1389318232324448118750","C_U":"1233808958942816862527/11114545858595584950000"},{"T":"4/25","Q_L":"953491677220951297/8678888253612881250","prob_L":"953491677220951297/8678888253612881250","C_U":"7725396576391929953/69431106028903050000"},{"T":"17/100","Q_L":"25314567844301975989/283075613748029550000","prob_L":"25314567844301975989/283075613748029550000","C_U":"257761045903727574011/2264604909984236400000"},{"T":"9/50","Q_L":"9727386078983399053/141040030807780350000","prob_L":"9727386078983399053/141040030807780350000","C_U":"131312644728796950947/1128320246462242800000"},{"T":"1/5","Q_L":"386759039264822117/14004447867531150000","prob_L":"386759039264822117/14004447867531150000","C_U":"13617688828266327883/112035582940249200000","new_C_U":"94633403/1000000000"},{"T":"11/50","Q_L":"0","prob_L":"0","C_U":"47013710612176535571/370797137447580400000"},{"T":"6/25","Q_L":"0","prob_L":"0","C_U":"340900409790644707/2580436904866800000"},{"T":"243/1000","Q_L":"0","prob_L":"0","C_U":"2932700238469517675569/22064646654480555600000"},{"T":"61/250","Q_L":"0","prob_L":"0","C_U":"244797040168615333621/1838056853118400400000"},{"T":"1/4","Q_L":"0","prob_L":"0","C_U":"3955666591128775961/29345194313416400000"},{"T":"13/50","Q_L":"0","prob_L":"0","C_U":"150769618944262262479/1096462578223239600000"},{"T":"7/25","Q_L":"0","prob_L":"0","C_U":"25938977083021431727/181416360193914800000"},{"T":"3/10","Q_L":"0","prob_L":"0","C_U":"32099621210398983649/216106748820747600000","new_C_U":"108625677/1000000000"},{"T":"7/20","Q_L":"0","prob_L":"0","C_U":"71234271465001001431/438805171373504400000"},{"T":"2/5","Q_L":"0","prob_L":"0","C_U":"3183692801323857211/18038341493976400000","new_C_U":"25123259/200000000"},{"T":"21/50","Q_L":"0","prob_L":"0","C_U":"196195923846203004293/1076415514120513200000"},{"T":"11/25","Q_L":"0","prob_L":"0","C_U":"100685139806487287963/535265269301221200000"},{"T":"9/20","Q_L":"0","prob_L":"0","C_U":"81582982998544144697/427035220337362800000"},{"T":"23/50","Q_L":"0","prob_L":"0","C_U":"68848211793248715853/354881854361457200000"},{"T":"12/25","Q_L":"0","prob_L":"0","C_U":"14133259720434589733/70679055153859050000"},{"T":"1/2","Q_L":"0","prob_L":"0","C_U":"515349021799058879/2506631672365150000","new_C_U":"14375163/100000000"},{"T":"11/20","Q_L":"0","prob_L":"0","C_U":"24141610927494714435397806277/111640958354405250000000000000"},{"T":"3/5","Q_L":"0","prob_L":"0","C_U":"2087133371993128585036164207/9240087123127750000000000000","new_C_U":"40995497/250000000"},{"T":"3/4","Q_L":"0","prob_L":"0","C_U":"1938720561898284210036164207/7586660713407750000000000000","new_C_U":"186627939/1000000000"},{"T":"1","Q_L":"0","prob_L":"0","C_U":"44377132508321143263791/149013877113318000000000","new_C_U":"211890731/1000000000"},{"T":"2","Q_L":"0","prob_L":"0","C_U":"37494828595482089099269/84054651081081000000000","new_C_U":"172873987/500000000"},{"T":"5","Q_L":"0","prob_L":"0","C_U":"31563133633134205763791/38931471805599000000000"},{"T":"10","Q_L":"0","prob_L":"0","C_U":"1"}]
PRESS=[{"d":1,"V":1,"T":"1","L":"-720379923/1000000000","U":"-310072401/500000000"},{"d":1,"V":1,"T":"2","L":"-598529533/500000000","U":"-542591969/500000000"},{"d":1,"V":1,"T":"4","L":"-2371468959/1000000000","U":"-2198106933/1000000000"},{"d":1,"V":2,"T":"1","L":"-73344293/125000000","U":"-47071739/100000000"},{"d":1,"V":2,"T":"2","L":"-50925693/50000000","U":"-897944797/1000000000"},{"d":1,"V":2,"T":"4","L":"-1080138951/500000000","U":"-1985854699/1000000000"},{"d":1,"V":4,"T":"1","L":"-404070819/1000000000","U":"-246929469/1000000000"},{"d":1,"V":4,"T":"2","L":"-74071603/100000000","U":"-587953241/1000000000"},{"d":1,"V":4,"T":"4","L":"-446926133/250000000","U":"-159994221/100000000"},{"d":2,"V":1,"T":"1","L":"-79580477/100000000","U":"-460310477/1000000000"},{"d":2,"V":1,"T":"2","L":"-598688249/500000000","U":"-891822833/1000000000"},{"d":2,"V":1,"T":"4","L":"-1191761387/500000000","U":"-1981803739/1000000000"},{"d":2,"V":2,"T":"1","L":"-62044343/100000000","U":"-145573223/500000000"},{"d":2,"V":2,"T":"2","L":"-37394541/40000000","U":"-238944361/500000000"},{"d":2,"V":2,"T":"4","L":"-1983970033/1000000000","U":"-767059221/500000000"},{"d":2,"V":4,"T":"1","L":"-48045347/125000000","U":"-80066289/500000000"},{"d":2,"V":4,"T":"2","L":"-3698661/6250000","U":"-80066289/500000000"},{"d":2,"V":4,"T":"4","L":"-1339254381/1000000000","U":"-697637241/1000000000"}]
PR={(x['d'],x['V'],F(x['T'])):(F(x['L']),F(x['U'])) for x in PRESS}
@lru_cache(None)
def cf(x):
 x=F(x)%1;return cos(2*PI*min(x,1-x))
@lru_cache(None)
def free(d,T):
 a,b=(32,1) if d==1 else (8,8);N=a*b;k=N//2
 Z=[I(1)]+[I(0)]*k;A=[I(0)]*(k+1);B=A[:];Q=A[:];aa=I(0);bb=I(0)
 for i,j in product(range(a),range(b)):
  x=cf(F(i,a));y=cf(F(1,4)-F(i,a))
  w=exp(2*(x+(cf(F(j,b)) if d==2 else I(0)))/T);aa+=w;bb+=w*x
  for n in range(k,0,-1):
   z,ai,bi,qi=Z[n-1],A[n-1],B[n-1],Q[n-1]
   Q[n]+=w*(qi+2*(x*ai+y*bi)+z);A[n]+=w*(ai+x*z);B[n]+=w*(bi+y*z);Z[n]+=w*z
 check(Z[k].l>0 and aa.l>0)
 v=bb/aa; check(0<v.l<=v.u<D)
 # Per bond factor via matching Fischer: use lower r² so log1−r² upper, u≥0 exact lower.
 u=(-log(1-v*v)/(2*d)).lower();check(u>=0)
 c=F(d,4)-d*Q[k]/Z[k]/N**2
 return log(Z[k]),c,(N//2)*log(aa/N),u
# Exact Open 4x4 square bins for checker, stripe and boundary occupancy moment.
HQ=Counter();HS=Counter();H0=Counter();HC=Counter();HE=Counter()
maskQ=sum(1<<i for i in range(16) if (i%4+i//4)%2==0)
maskS=sum(1<<i for i in range(16) if i%4==0 or i%4==2)
for p in range(1<<16):
 n=p.bit_count()
 e=sum((p>>i&1)*(p>>(i+1)&1) for i in range(16) if i%4!=3)+sum((p>>i&1)*(p>>(i+4)&1) for i in range(12))
 q=(p&maskQ).bit_count();s=(p&maskS).bit_count()
 HQ[q,n-q,e]+=1;HS[s,n-s,e]+=1;H0[n,e]+=1;HC[n,e]+=p&1;HE[n,e]+=(p>>1)&1
check(sum(H0.values())==2**16 and sum(HQ.values())==sum(HS.values())==2**16)
# Exact shape edges and matching tile/seam coverage; source geometry square8x8 P.
cover=Counter()
for ox,oy in product(range(4),repeat=2):
 for px,py in product(range(2),repeat=2):
  z=lambda x,y:((ox+4*px+x)%8)+8*((oy+4*py+y)%8)
  for x,y in product(range(4),repeat=2):
   if x<3:cover[tuple(sorted((z(x,y),z(x+1,y))))]+=1
   if y<3:cover[tuple(sorted((z(x,y),z(x,y+1))))]+=1
check(len(cover)==128 and set(cover.values())=={12})
seams=Counter()
for x,y in product(range(8),repeat=2):
 for dx,dy in [(1,0),(0,1)]:
  if (x+dx)//4!=x//4 or (y+dy)//4!=y//4:
   v=(y%4 in (0,3)) if dx else (x%4 in (0,3))
   seams['corner' if v else 'edge']+=1
check(seams=={'corner':16,'edge':16})
# Four (two in chain) matchings, unit total cover of all physical edges.
for d in (1,2):
 a,b=(32,1) if d==1 else (8,8);C=Counter()
 for axis in range(d):
  for parity in range(2):
   sitecnt=Counter()
   for x,y in product(range(a),range(b)):
    if (x if axis==0 else y)%2!=parity:continue
    j=((x+1)%a,y) if axis==0 else (x,(y+1)%b)
    i=(x,y);sitecnt[i]+=1;sitecnt[j]+=1;C[tuple(sorted((i,j)))]+=1
   check(len(sitecnt)==a*b and set(sitecnt.values())=={1})
 check(len(C)==d*a*b and set(C.values())=={1})
# Exact fixed rank periodic chain joint histogram (plus,minus,occupied bonds)
HR=Counter()
for f in (0,1):
 C=Counter({(f,f,0,0):1})
 for i in range(1,32):
  Z=Counter()
  for (last,r,s,e),cnt in C.items():
   for q in (0,1):
    rr=r+q*(1-i%2);ss=s+q*(i%2);ee=e+last*q
    if rr+ss<=16 and rr<=16 and ss<=16:Z[q,rr,ss,ee]+=cnt
  C=Z
 for (last,r,s,e),cnt in C.items():
  if r+s==16:HR[r,e+last*f]+=cnt
check(sum(HR.values())==comb(32,16))
for r in range(17):check(sum(c for (z,e),c in HR.items() if z==r)==comb(16,r)**2)
def convolve(a,b):
 c=[I(0)]*(len(a)+len(b)-1)
 for j,x in enumerate(a):
  for k,y in enumerate(b):c[j+k]+=x*y
 return c
@lru_cache(None)
def bareatom(d,x): # x=V/T
 if d==1:return log(sum(cnt*exp(-x*e) for (r,e),cnt in HR.items())).lower()
 W=[exp(-x*e) for e in range(25)]
 mats=[]
 for H in (H0,HC,HE):
  X=[I(0)]*17
  for (n,e),cnt in H.items():X[n]+=cnt*W[e]
  mats.append(X)
 P,C,E=mats;D=convolve(P,P)
 Z=convolve(D,D)[32]
 seam=16*(convolve(convolve(C,C),D)[32]+convolve(convolve(E,E),D)[32])/Z
 return (log(Z)-x*seam).lower()
@lru_cache(None)
def atom_hist(d,x,mode): # x effective inverse distribution coupling
 if d==1:
  W=[exp(-x*e) for e in range(17)];B=[I(0)]*17
  for (r,e),cnt in HR.items():B[r]+=cnt*W[e]
  return B
 x=F(4,3)*x;W=[exp(-x*e) for e in range(25)]
 H=HQ if mode=='Q' else HS
 A=[[I(0) for s in range(9)] for r in range(9)]
 for (r,s,e),cnt in H.items():A[r][s]+=cnt*W[e]
 B=[[I(0) for s in range(17)] for r in range(17)]
 for r,s,i,j in product(range(9),repeat=4):B[r+i][s+j]+=A[r][s]*A[i][j]
 C=[I(0)]*33
 for r,s,i,j in product(range(17),repeat=4):
  if r+s+i+j==32:C[r+i]+=B[r][s]*B[i][j]
 return C
@lru_cache(None)
def base(d,V,T):
 N=32 if d==1 else 64;k=N//2
 Z,c,H,u=free(d,T);logdim=log(comb(N,k))
 Einf=F(V*d*k*(k-1),N-1)
 lower={'uniform':(logdim-Einf/T).lower(),'free':(Z-N*V*c/T).lower(),'atomic':bareatom(d,F(V)/T)}
 if (d,V,T) in PR:lower['prior']=-N*PR[d,V,T][1]/T
 return max(lower.values()),lower,H,u,logdim,Einf
@lru_cache(None)
def zu(d,V,T,mode,pair):
 L,l,H,u,dim,Einf=base(d,V,T)
 x=F(V)/T+(u if pair else 0)
 return (H+log(sum(atom_hist(d,x,mode)))).upper()
@lru_cache(None)
def entropy_deficit(d,V,T):
 # Renyi/convex slope upper (no Gibbs state commutation with observable needed)
 N=32 if d==1 else 64;L,_,_,_,dim,Einf=base(d,V,T)
 bounds=[]
 for a in [F(9,8),F(5,4),F(3,2),F(2),F(3)]:
  t=T/a;U=zu(d,V,t,'Q',True)
  if (d,V,t) in PR:U=min(U,-N*PR[d,V,t][0]/t)
  q=((I(U)-a*L+(a-1)*dim)/(a-1)).upper()
  check(q>=0);bounds.append((q,a))
 q,a=min(bounds)
 return q,a
LAMS=tuple(map(F,['1/40','1/20','3/40','1/10','1/8','3/20','7/40','1/5','1/4','3/10','2/5','1/2','3/5','3/4','1','5/4','3/2','2','3','4']))
NEG=tuple(map(F,['1/10','1/4','1/2','1','2','4']))
def gridup(x):return F(ceil(x*10**12),10**12)
def griddn(x):return F(floor(x*10**12),10**12)
@lru_cache(None)
def weights(N,l,observable):
 k=N//2;A=[]
 for r in range(k+1):
  m=F(4*r,N)-1
  f=m*m if observable=='M2' else F(abs(m)>F(1,2))
  A.append(exp(l*N*f))
 return A
def bound(d,V,T,mode,obs):
 N=32 if d==1 else 64;k=N//2;L,lb,H,u,dim,Einf=base(d,V,T)
 h=atom_hist(d,F(V)/T+u,mode);h0=atom_hist(d,F(V)/T,mode)
 Q,a=entropy_deficit(d,V,T);unif=[I(comb(k,r)**2) for r in range(k+1)]
 def b(hist,l,nlog,den):
  z=sum(x*y for x,y in zip(hist,weights(N,l,obs)))
  return (nlog+log(z)-den)
 # Direct positive tilt, without and with pair Fischer. Compare same denominator.
 direct,ld=min(((b(h,l,H,L)/(l*N)).upper(),l) for l in LAMS)
 nopair,l0=min(((b(h0,l,H,L)/(l*N)).upper(),l) for l in LAMS)
 ent,le=min((((I(Q)+b(unif,l,I(0),dim))/(l*N)).upper(),l) for l in LAMS)
 upv=min(F(1),direct,nopair,ent)
 # Negative bias gives low-temperature-independent lower, not proof of phase.
 lo,ln=max(((-b(h,-l,H,L)/(l*N)).lower(),l) for l in NEG)
 el,en=max(((-(I(Q)+b(unif,-l,I(0),dim))/(l*N)).lower(),l) for l in NEG)
 lov=max(F(0),lo,el)
 check(lov<=upv+F(1,10**12))
 return dict(lo=str(griddn(lov)),hi=str(gridup(upv)),direct=str(gridup(direct)),direct_lambda=str(ld),plain=str(gridup(nopair)),plain_lambda=str(l0),entropy=str(gridup(ent)),entropy_lambda=str(le),negative_direct=str(griddn(lo)),negative_lambda=str(ln),negative_entropy=str(griddn(el)),negative_entropy_lambda=str(en))
out=[]
for d,V,T in product((1,2),(1,2,4),map(F,[2,4,6,7,8,12,16,24])):
 for mode in (['Q'] if d==1 else ['Q','stripe']):
  m=bound(d,V,T,mode,'M2');p=bound(d,V,T,mode,'event')
  N=32 if d==1 else 64;amin=F(1,2)+F(4,N)
  mark=min(F(1),F(m['hi'])/(amin*amin));p['Markov']=str(gridup(mark));p['hi']=str(min(F(p['hi']),gridup(mark)))
  L,l,H,u,dim,Einf=base(d,V,T);q,a=entropy_deficit(d,V,T)
  out.append(dict(d=d,V=V,T=str(T),mode=mode,M2=m,event=p,base_L=str(griddn(L/N)),base_method=max(l,key=l.get),GT_pair_u=str(griddn(u)),entropy_deficit_per_site=str(gridup(q/N)),entropy_alpha=str(a),uniform_M2=str(F(1,N-1))))
# D4 orbit verification and exact named prior dominance / high-low comparison, no monotonic assumption.
orbits=[];seen=set()
for x,y in product(range(8),repeat=2):
 if (x,y) in seen:continue
 O={(sx*a%8,sy*b%8) for a,b in [(x,y),(y,x)] for sx,sy in product((-1,1),repeat=2)}
 seen|=O;orbits.append(sorted(O))
check(len(seen)==64 and sorted(O for O in orbits if len(O)<4)==[[(0,0)],[(0,4),(4,0)],[(4,4)]])
low=[];comparisons=[]
for r in LOW:
 T=F(r['T']);Q=F(r['Q_L']);P=F(r['prob_L']);c=min(F(r['C_U']),F(r.get('new_C_U',r['C_U'])))
 stripe=c;nonstripe=(1-Q)/4;gap=Q-max(stripe,nonstripe)
 low.append(dict(T=str(T),Q_L=str(Q),event_L=str(P),C_U=str(c),stripe_U=str(stripe),nonstripe_orbit_U=str(nonstripe),all_mode_gap=str(max(F(0),gap)),stripe_gap=str(max(F(0),Q-stripe)),scope='D4-twirled ground only' if T==0 else 'canonical Gibbs'))
 for t in out:
  if t['d']==2 and t['V']==4 and t['mode']=='Q' and F(t['T'])>T:
   gm=Q-F(t['M2']['hi']);gp=P-F(t['event']['hi'])
   comparisons.append(dict(T_low=str(T),T_high=t['T'],M2_gap=str(max(F(0),gm)),event_gap=str(max(F(0),gp))))
print(json.dumps(dict(high=out,low=low,contrasts=comparisons),sort_keys=True,indent=1))
