from fractions import Fraction as F
def ln(x):
 x=F(x);assert x>0;k=0
 while x<1:x*=2;k-=1
 while x>2:x/=2;k+=1
 def unit(y):
  z=(y-1)/(y+1);a=2*sum(z**(2*j+1)/F(2*j+1)for j in range(48))
  return a,a+2*z**97/F(97)/(1-z*z)
 a,b=unit(x);l,u=unit(F(2));return (a+k*(l if k>=0 else u),b+k*(u if k>=0 else l))
def add(*args):return sum(a[0]for a in args),sum(a[1]for a in args)
def mul(a,x):return tuple(sorted((F(a)*x[0],F(a)*x[1])))
def absmax(x):return max(abs(x[0]),abs(x[1]))
def cmp(L,U,cap,beta,t):
 assert cap[1]>0 and 1-t*beta[1]>0
 m=L-U-t*cap[1];assert m>0
 return m
L=F(-3,8);U=F(1,4)-ln(2)[0];r=F(5);cap=add(ln(4),mul(F(-5,8),ln(r)))
print('CHAIN conditional calibration .179 strict margin',float(cmp(L,U,cap,ln(r),F('.179'))))
dim=ln(2);ucap=mul(F(1,2),add(ln(8),mul(L-F(1,4),ln(r))))
print('CHAIN baseline strict dim .098315599 and uncond .126957542',float(cmp(L,U,dim,(0,0),F('.098315599'))),float(cmp(L,U,ucap,mul(F(1,2),ln(r)),F('.126957542'))))
L=F('-.429');U=F('-.4339677');cp=mul(F(1071,2000),ln(3));be=mul(F(1,2),ln(3))
assert cmp(L,U,cp,be,F('.008444062'))>0 and F('.008444062')<F('.00980')<F('.011389')
print('KAGOME conditional pair .008444062 strict, prior larger patches nonwin',float(cmp(L,U,cp,be,F('.008444062'))))
L=F(-1,2);U=F('-.506390785')
u=F(2560,703);v=F(4096,703);Z=F(16124,703);pt=F(25,139);R=F(64,25)
assert R==(v/u)**2
atr=mul(F(2,3),ln(v));d=add(ln(u),mul(F(-1,3),ln(v)))
A3=add(ln(Z*pt),mul(F(1,4),ln(R/(u*v))))
A4=ln(4);b4=mul(F(4,3),ln(5));bet=ln(5)
C3=add(A3,mul(L,d));T3=F('.011924457')
print('TRIANGLE conditional only strict',float(cmp(L,U,C3,d,T3)))
Ctri=mul(F(1,3),add(ln(24),mul(F(-5,6),ln(5))))
print('TRIANGLE unconditioned comparison strict',float(cmp(L,U,Ctri,mul(F(2,9),ln(5)),F('.010437595'))))
CK4=mul(F(1,4),add(ln(480),mul(F(-3,2)+2*L,ln(5))))
print('K4 unconditioned same-reference strict',float(cmp(L,U,CK4,mul(F(1,2),ln(5)),F('.011888774'))))
A=mul(F(1,2),add(A3,A4));b=mul(F(1,2),add(d,b4));cap=add(A,mul(L,b));T=F('.015049977')
m=cmp(L,U,cap,b,T)
old=F('.013103740');old4=F('.011888772')
assert T>old>old4 and T3<old
# Check finite boundary correction and sufficient compatible M.
K3=absmax(A3)+F(3,4)*(absmax(atr)+absmax(d)+absmax(add(atr,mul(-1,ln(R)))))
K4=absmax(A4)+F(9,4)*(absmax(bet)+absmax(mul(F(1,3),bet)))
C=(ln(2)[1]+K3)/2+ln(2)[1]+K4
Cf=F(40759609664947668918049403,4800000000000000000000000)
assert C<=Cf
for t,M in [(T,495802192),(F('.012'),80),(F('.013'),128),(F('.014'),268),(F('.015'),6004)]:
 assert M%4==0 and 1-t*b[1]>0
 mv=L-U-t*(cap[1]+Cf/M);assert mv>0
 print('FINITE explicit compatible side',M,'T',t,'strict margin',float(mv))
def eupper(t):
 numerator=U+t*A[1];den=1-t*b[0];assert numerator<0 and den>0
 return numerator/den
assert eupper(old)+F(1,2)<=-F(991734586996651750808171511215,1177585897288675393787424866739592)
assert eupper(T/2)+F(1,2)<=-F(51126282062083093796973338734255,15828378905421366743116437054692744)
print('MIXED strict .015049977 margin',float(m),'cap',float(cap[1]),'C',float(C),'exchange at old',float(eupper(old)+F(1,2)),'half',float(eupper(T/2)+F(1,2)))
