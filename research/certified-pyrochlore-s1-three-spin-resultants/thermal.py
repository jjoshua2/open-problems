from fractions import Fraction as F
from math import factorial
import json
U=F('-1.462948907');MU=4*(U+2)
def lo(x,S=10**12):return F(x.numerator*S//x.denominator,S)
def hi(x,S=10**12):return -lo(-x,S)
def expnegup(y):
 assert y>=0
 return 1/sum(y**k/factorial(k)for k in range(80))
def lnup1(x):
 assert 1<=x<=2
 z=(x-1)/(x+1)
 return 2*sum(z**(2*k+1)/(2*k+1)for k in range(40))+2*z**81/(81*(1-z*z))
def lnup(x):
 assert x>=1
 n=0
 while x>2:x/=2;n+=1
 return lnup1(x)+n*lnup1(F(2))
m={0:1}
for _ in range(4):
 n={}
 for a,k in m.items():
  for b in range(abs(a-1),a+2):n[b]=n.get(b,0)+k
 m=n
D=[m[s]*(2*s+1)for s in range(5)]
assert D==[3,18,30,21,9]
TTEST=[('0','.5','1/40','5/36'),('.05','.431','.018406','.109873'),('.1','.393','.014312','.090090'),('.15','.358','.010921','.072421'),('.2','.326','.008199','.057174'),('.25','.296','.006079','.044443'),('.3','.27','.004456','.034024'),('.35','.245','.003211','.025501'),('.4','.222','.00224','.018434'),('.45','.202','.001465','.012451'),('.5','.183','.00083','.007265'),('.55','.165','.000298','.002680')]
rows=[]
for ts,bs,ls,ms in TTEST:
 t,b,l,coef=map(F,(ts,bs,ls,ms));assert t*b<1
 z=hi(sum(d*expnegup(b*s*(s+1))for s,d in enumerate(D)),10**20)
 logz=hi(lnup(z),10**15)
 mu=min(F(8),hi((MU+t*logz)/(1-t*b),10**12))
 q2=lo(coef/2-l*mu);assert q2>0
 dim=min(F(8),hi(MU+4*t*lnup(F(3))))
 r=dict(T=str(t),beta=str(b),lambda_=str(l),m=str(coef),logZ_upper=str(logz),mu_upper=str(mu),q1_lower=str(lo(F(3,10)-mu/40)),q1_upper=str(F(1807,2000)),q2_lower=str(q2),q2_upper=str(hi(F(1,4)+mu/12)),q3_upper=str(hi(min(mu/20,F(3,50)*mu-F(1,36)))),q2_dimension_only_lower=str(max(F(0),lo(coef/2-l*dim))))
 rows.append(r)
 print(t,'mu',float(mu),'q1 low',float(F(r['q1_lower'])),'q2 low',float(q2),'dim',float(F(r['q2_dimension_only_lower'])))
# nonwin at .6: selected tetra entropy cap crosses no-Q2 class floor mu>=32/7, numeric supporting lines fail.
t,b=F('.6'),F('.149')
z=hi(sum(d*expnegup(b*s*(s+1))for s,d in enumerate(D)),10**20)
mu=hi((MU+t*hi(lnup(z),10**15))/(1-t*b))
assert mu>F(32,7)
print('RESULT',json.dumps(dict(U=str(U),MU=str(MU),q1_all_T='1/10',zero_q1_energy='1',zero_q2_energy='-6/7',rows=rows,nonwin=dict(T=str(t),mu_upper=str(mu),scope='selected family numerical nonwin, not impossibility')),separators=(',',':')))
