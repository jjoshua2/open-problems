from fractions import Fraction as F
from math import comb,isqrt,factorial
import sympy as sp,json
from itertools import product
from functools import lru_cache
def at(x,n):
 a=sum((-1)**i*x**(2*i+1)/(2*i+1)for i in range(n));b=a+(-1)**n*x**(2*n+1)/(2*n+1);return min(a,b),max(a,b)
a,b=at(F(1,5),64);c,d=at(F(1,239),36);pl,ph=16*a-4*d,16*b-4*c
def up(x,S=10**15):return F(-((-x.numerator*S)//x.denominator),S)
def low(x,S=10**15):return F(x.numerator*S//x.denominator,S)
def sq(x,S=10**30):
 l=isqrt(x.numerator*S*S//x.denominator);return F(l,S),F(l if F(l*l,S*S)==x else l+1,S)
def cb(x,S=10**30):
 l,h=0,1
 while F(h,S)**3<=x:h*=2
 while h-l>1:
  m=(l+h)//2
  if F(m,S)**3<=x:l=m
  else:h=m
 return F(l,S),F(h,S)
def pm(a,b):
 out=[F(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):out[i+j]+=x*y
 return out
def power(a,n):
 o=[F(1)]
 for i in range(n):o=pm(o,a)
 return o
A=list(map(F,("-0.987","-0.902","-0.753","-0.582","-0.191","0.101","0.62394")))
h=F(1,8);contacts=[F(x)/h for x in ("1.1422","1.871","2.245")]
B=[F(1)]
for a in A:B=pm(B,[a*a,-2*a,F(1)])
def laur(P):
 # P((w+w^-1)/2), exact Laurent coefficients
 b={j:F(0)for j in range(-20,21)}
 for k,c in enumerate(P):
  for l in range(k+1):b[k-2*l]+=c*F(comb(k,l),2**k)
 assert all(b[j]==b[-j]for j in range(21))
 return b
def evalp(P,x):return sum(c*x**j for j,c in enumerate(P))
def hv(b,s,order=0):
 assert order in (0,1,2)
 fac=[F(1,720),F(-1,120),F(1,24)][order]
 return fac*sum(v*((-1)**k)*comb(6,k)*max(F(0),j+3-k-s)**(6-order)for j,v in b.items()for k in range(7))
cols=[pm(B,power([F(1),F(-1)],j))for j in range(7)]
lc=[laur(p)for p in cols]
M=[[evalp(p,F(1))for p in cols]]+[[hv(b,s,o)for b in lc]for s in contacts for o in (0,1)]
def S(x):return sp.Rational(x.numerator,x.denominator)
mat=sp.Matrix([[S(x)for x in row]for row in M]);rhs=sp.Matrix([1,0,0,0,0,0,0]);det=abs(F(mat.det()))
assert F('1.5e-23')<det<F('1.6e-23')
q=[F(x)for x in mat.inv()*rhs];assert mat*sp.Matrix([S(x)for x in q])==rhs
assert [int(x*10**4//1)for x in q]==[561,2443,7655,9544,16007,-7513,29555]
P=[sum(q[j]*cols[j][i]for j in range(7)if i<len(cols[j]))for i in range(21)];b=laur(P)
assert evalp(P,F(1))==1 and sum(b.values())==1 and all(hv(b,s)==hv(b,s,1)==0 for s in contacts)
x=sp.Symbol('x')
def pp(p):return sp.Poly(sum(S(c)*x**j for j,c in enumerate(p)),x,domain='QQ')
QP=pp(q);assert q[0]>0 and q[-1]>0 and QP.count_roots(0,None)==0
print('Q positive all u>=0')
# exact piecewise H(s) polynomial via truncated-power expansion.
def hp(n):
 P=[F(0)]*7
 for j,v in b.items():
  for k in range(7):
   t=j+3-k
   if t<=n:continue
   for i in range(7):P[i]+=v*F((-1)**(k+i)*comb(6,k)*comb(6,i)*t**(6-i),720)
 return P
pieces=[]
def pos_interval(p,l,u,known=()):
 z=pp(p);assert l<=u
 if z.is_zero:return
 # endpoints factored with signs so positive on interval
 for t in (l,u):
  while z.eval(S(t))==0:
   f=sp.Poly(x-S(t) if t==l else S(t)-x,x,domain='QQ');z=z.exquo(f)
 for t in known:
  if l<t<u:
   while z.eval(S(t))==0:
    # interior only even multiplicity allowed
    f=sp.Poly((x-S(t))**2,x,domain='QQ');z=z.exquo(f)
 assert z.count_roots(S(l),S(u))==0 and z.eval(S((l+u)/2))>0
 assert evalp(p,l)>=0 and evalp(p,u)>=0
for n in range(23):
 p=hp(n);assert evalp(p,F(n))==hv(b,F(n))and evalp(p,F(n+1))==hv(b,F(n+1))
 pos_interval(p,F(n),F(n+1),contacts);pieces.append(p)
 # source direct lower inequality exact independent of variation-diminishing argument
 u=min(F(n+1),F('8.24'))
 if u>n:
  ff=[2*v for v in p]
  for i,v in enumerate(power([F('1.03'),-h],2)):ff[i]-=F('0.619')*v
  pos_interval(ff,F(n),u)
 u=min(F(n+1),F('7.84'))
 if u>n:
  ff=[2*v for v in p];ff[1]-=F('0.0044')*h
  pos_interval(ff,F(n),u)
assert hv(b,F(0))==F(1,2) and hv(b,F(23))==0
print('H positivity and lower slack all exact pieces PASS')
g0=(66*b[0]+52*b[1]+2*b[2])/(120*h)
m2=h*h*(F(1,2)+2*sum(j*j*b[j]for j in range(1,21)))
assert g0<F('0.9654036') and m2<F('0.15364976')
assert g0+ph*m2<F('1.4481086')
# density reference n=3/(4pi); scale g by rho; use exact rational near minimizer.
rho=F(128959073,80000000)
C=g0/rho+F(3,4)*rho*rho*m2
print('g0,m2',float(g0),float(m2),'density1',float(g0+ph*m2),'rho',rho,'cost',float(C))
# verify exact source density1 scaling .97 too
assert g0/F('0.97')+ph*F('0.97')**2*m2<F('1.4494386')

# Universal compact split direct U(r)=2H(r/(rho h))/r; H decreasing to first prescribed contact.
for n,p in enumerate(pieces):
 u=min(F(n+1),contacts[0])
 if u>n:
  dp=[-i*p[i]for i in range(1,len(p))]
  pos_interval(dp,F(n),u)
def Ulo(r):
 s=r/(rho*h);assert 0<s<contacts[0]
 return low(2*hv(b,s)/r,10**14)
def recipLW(k):
 t=h*rho*k
 z=1-t*t/2+t**4/24-t**6/720
 assert z>max(A) and t<1
 # Q(1-z') >= Q(0) for actual z' between z and 1; derivative exact positive in small u range
 dq=[i*q[i]for i in range(1,len(q))]
 pos_interval(dq,F(0),1-z)
 val=q[0]
 for x0 in A:val*=(z-x0)**2
 return low(3*(1-t*t/24)**6*val/(k*k),10**14)
# AIRR d3_M16 independently positive (refer exact separate checker); use fixed coefficient cert and source scale.
AIRR={"name":"d3_M16","c":["8401563/10000000","14436413/100000000","93899/2000000","-66647/4000000","310577/20000000","-9853593/100000000","384233/2000000","-21114309/50000000","45394667/50000000","-179134391/100000000","63312849/20000000","-23105211/5000000","104779189/20000000","-86925323/20000000","48820267/20000000","-3282083/4000000","124033/1000000"],"P":["1","-1373783/5000000","-705053/18750000","-860359/18750000","9850007/328125000","-41165647/2953125000","5594554/580078125","-53256997/11730468750","220498238/158361328125","-1322562286/4486904296875","2220815852/51150708984375","-4725102584/1074164888671875","677027872/2245981130859375","-1680860416/123528962197265625","6421967488/16676409896630859375","-12162688/1973942395927734375","48128/1136194959990234375"],"R":["8401563/10000000","14436413/50000000","93899/1500000","-66647/7500000","310577/131250000","-3284531/984375000","384233/324843750","-7038103/17595703125","90789334/791806640625","-358268782/13460712890625","28139044/5683412109375","-246455584/358054962890625","1676467024/24705792439453125","-146400544/32507621630859375","3124497088/16676409896630859375","-60015232/13817596771494140625","48128/1136194959990234375"],"H":["1598437/5000000","1547957/75000000","-3146993/187500000","-246803/109375000","-3033703/2953125000","8857/21093750","-1239176/10557421875","29836858/791806640625","-3125768/345146484375","94545532/51150708984375","-317411728/1074164888671875","843910048/24705792439453125","-555037984/205881603662109375","2232992768/16676409896630859375","-2681216/727241935341796875","48128/1136194959990234375"],"S1":"6373783/5000000","a":"78302283237/500000000000","C":"898347171162827/1000000000000000","Pmin":"3922953081/1000000000000000","roots":[{"lo":"54126920659385290188466111017/10000000000000000000000000000","hi":"27063460329692645094233055509/5000000000000000000000000000","F_scaled_lower":"1710339767705486934371607/10000000000000000000000000","H_lower":"-213782167195768800598789/1250000000000000000000000","margin":"5151883708533098831/625000000000000000000000"},{"lo":"80809991803882246754421881037/10000000000000000000000000000","hi":"40404995901941123377210940519/5000000000000000000000000000","F_scaled_lower":"585987565067551354193743/5000000000000000000000000","H_lower":"2666227404715686180498899/1250000000000000000000000","margin":"22501794367860592152378679/10000000000000000000000000"},{"lo":"146246752582328826973905662393/10000000000000000000000000000","hi":"73123376291164413486952831197/5000000000000000000000000000","F_scaled_lower":"165615533803383454469559/2500000000000000000000000","H_lower":"274064333854665584126477/5000000000000000000000000","margin":"121059080292286498613119/1000000000000000000000000"},{"lo":"171988990003753763453826772391/10000000000000000000000000000","hi":"21498623750469220431728346549/1250000000000000000000000000","F_scaled_lower":"565824172617273227359801/10000000000000000000000000","H_lower":"81472462123608666951211627/625000000000000000000000","margin":"1304125218150355944446745833/10000000000000000000000000"},{"lo":"21664310564570786991289978707/1000000000000000000000000000","hi":"216643105645707869912899787071/10000000000000000000000000000","F_scaled_lower":"451599400597950791719887/10000000000000000000000000","H_lower":"26114054142510811787680077/1250000000000000000000000","margin":"209364032540684445093160503/10000000000000000000000000"},{"lo":"267280644308126981565451341951/10000000000000000000000000000","hi":"2088130033657242043480088609/78125000000000000000000000","F_scaled_lower":"45937472311442260204297/1250000000000000000000000","H_lower":"64690616589163263243646199653/125000000000000000000000","margin":"646906211829104943878722200827/1250000000000000000000000"}]}
HC=list(map(F,AIRR['H']));PC=list(map(F,AIRR['P']));a0=F(AIRR['a']);CA=F(AIRR['C'])
# for short s≤1 check Q derivative polynomial R has no roots in y≤1/(4a)
RC=pp(list(map(F,AIRR['R'])));assert RC.count_roots(0,S(F('1.4')**2/(4*a0)))==0 and RC.eval(0)>0
def hp_bound(H,l,u):
 t=(l+u)/2;d=(u-l)/2
 v=[sum(H[i]*comb(i,j)*t**(i-j)for i in range(j,len(H)))for j in range(len(H))]
 rad=sum(abs(v[j])*d**j for j in range(1,len(v)));return v[0]-rad,v[0]+rad
def expI(y):
 n=80;s=sum(y**k/factorial(k)for k in range(n));assert y<n+1;tail=y**n/factorial(n)/(1-y/(n+1))
 return 1/(s+tail),1/s
def erfcI(s):
 assert 0<=s<=2;n=40
 q=sum((-1)**k*s**(2*k+1)/factorial(2*k+1)*F(factorial(2*k+1),factorial(k)*(2*k+1))for k in range(n))
 nxt=s**81/F(factorial(40)*81)
 assert q>=0 and s*s<40
 return 1-2*(q+nxt)/sq(pl)[0],1-2*q/sq(ph)[1]
def UAlo(r):
 y=r*r/(4*a0);slo,shi=sq(y)
 E=erfcI(shi)[0];hl,hh=hp_bound(HC,y,y);el,eh=expI(y)
 v=min(e*x*h*p for e in (el,eh) for x in (slo,shi) for h in (hl,hh) for p in (1/sq(ph)[1],1/sq(pl)[0]))
 return low((E+v)/r,10**14)

# Exact 3D density-normalized Kepler, variable-radius Blichfeldt gauge, and finite graph transfer.
cstar=F('0.895929255149')
K=up(8*ph/(3*sq(F(2))[0]),10**12) # normalized 8 times pi/sqrt18
M3=up(5*sq(F(2))[1],10**12)
assert K<F(6) and M3<F('7.072')
rows=[];core=[]
for alpha in [F(i,100)for i in range(25,141,5)]:
 w1,w2=Ulo(alpha),UAlo(alpha);assert w1>0 and w2>0
 B=min(up(2*(C-cstar)/w1,10**12),up(2*(CA-cstar)/w2,10**12),F(1))
 core.append((alpha,B))
 print('core',float(alpha),float(B),float(w1),float(w2))
for R in [F(i,100)for i in (175,180,185,190,195,200,210,220,230,240,250,275,300)]:
 for alpha,B in core:
  if alpha>=R:continue
  # Expected original near counts in (alpha,R]; subtract tag with any close neighbor if strict lower shell, no near core.
  G=[max(F(0),low(1-B-m*K/R**3,10**12))for m in (1,2,3,4)]
  # Blichfeldt moment uses mandatory radius >=alpha among non-discarded; not necessarily near retained graph.
  Gvar=max(F(0),low(1-B-(M3-alpha**3*(1-B))/(R**3-alpha**3),10**12))
  # Caro-Wei expected degree lower, subtract ordered core count not truncated tag bound.
  # Recompute true close count bound even if >1.
  Btrue=min(up(2*(C-cstar)/Ulo(alpha),10**12),up(2*(CA-cstar)/UAlo(alpha),10**12))
  mean=max(F(0),low(R**3/K-1-Btrue,10**12))
  # Local Blichfeldt gauge: pair overlap weight at r in units with n=3/(4pi).
  # overlap=pi(4s+d)(2s-d)^2/12; scaled n=> (4s+d)(2s-d)^2/16.
  slo,shi=sq(R*R/2)
  v0=shi**3
  va=(1-alpha**2/R**2)*(4*shi+alpha)*(2*shi-alpha)**2/16
  assert va>0
  need=2*(R**3/M3-1)
  gauge=max(F(0),low((need-v0*Btrue)/va,10**12))
  rows.append(dict(R=str(R),alpha=str(alpha),B=str(Btrue),G=list(map(str,G)),var=str(Gvar),mean=str(mean),gauge=str(gauge)))
print('K',K,'M3',M3)
for R in (F('1.9'),F('2'),F('2.2'),F('2.5'),F('3')):
 a=[r for r in rows if F(r['R'])==R]
 print('R',R,'sample alpha1',next(r for r in a if F(r['alpha'])==1),'best broad',max(a,key=lambda r:F(r['G'][0])))
print('RESULT',json.dumps(dict(K=str(K),M3=str(M3),rows=rows),separators=(',',':')))
