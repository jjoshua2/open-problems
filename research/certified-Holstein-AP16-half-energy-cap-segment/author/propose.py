from fractions import Fraction as F
import json
p=json.load(open('segment.json'));c0,c1,c2=map(F,p['quadratic']);D=2**40
def ev(x):return c0+x*(c1+x*c2)
def ceil(x):return -((-x.numerator)//x.denominator)
def floor(x):return x.numerator//x.denominator
lo,hi=F(0),F(1);assert ev(lo)>0>ev(hi)
k=None;method=None
for i in range(257):
 if lo==hi:
  assert ev(lo)==0;k=ceil(D*lo);method='exact midpoint root';break
 assert ev(lo)>0>ev(hi)
 L,H=ceil(D*lo),ceil(D*hi)
 if L==H:k=L;method='isolated outward dyadic';break
 # If exactly one grid boundary lies in bracket, exact equality can identify root.
 x=ceil(D*lo);y=floor(D*hi)
 if x==y and ev(F(x,D))==0:
  lo=hi=F(x,D);k=x;method='exact grid root';break
 if i==256:break
 m=(lo+hi)/2;f=ev(m)
 if f==0:lo=hi=m
 elif f>0:lo=m
 else:hi=m
out=dict(rootInterval=[str(lo),str(hi)],bisections=i,method=method,D=D)
if k is None:
 out.update(status='coefficient-guard-nonwin',reason='fixed bisection cap')
else:
 assert 1<=k<=D and ev(F(k,D))<=0 and ev(F(k-1,D))>0
 b=[D*a+k*d for a,d in zip(p['residual']['coeff'],p['delta'])];assert b[0]==D and all(abs(v)<2**63 for v in b)
 out.update(status='candidate-frozen',k=k,fraction=str(F(k,D)),integerCoefficients=b,polyAtTick=str(ev(F(k,D))),polyAtPrevious=str(ev(F(k-1,D))))
json.dump(out,open('candidate.json','w'),indent=2)
print('Sole fixed earliest feasible fraction',out.get('fraction'),out['status'],'no physical score evaluated')
