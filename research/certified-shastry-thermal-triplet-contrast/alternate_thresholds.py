from fractions import Fraction as F
from math import factorial
S=10**12
def lo(x):return F(x.numerator*S//x.denominator,S)
def hi(x):return -lo(-x)
def exlow(x):
 # e^x=(e^(x/16))^16, lower Taylor then directed rational squarings.
 z=x/16;v=lo(sum(z**k/factorial(k)for k in range(20)))
 for _ in range(4):v=lo(v*v)
 return v
def logup(y):
 # decreasing f(t)=1/(1+t); left rectangles exact upper, then outward rounding.
 M=8192;y=hi(y)
 return hi(y*sum(hi(1/(1+y*F(j,M)))for j in range(M))/M)
a=F(65227935,10**8);U=F(-430736149,10**9);L=F(-4584783,10**7);g=F(4,5)
for ts,lo_q,lo_p_hi,hi_q,hi_p_lo in [
 ('.005','.63','.009','.648','.404'),('.01','.6','.003','.644','.373'),('.02','.5','.0001','.632','.316'),('.05','.5','.08','.587','.187'),
 ('.06','.5','1','.569','.155'),('.08','.5','1','.529','.103'),('.1','.5','1','.485','.063'),('.14','.5','1','.39','.007')
]:
 t=F(ts);q=F(lo_q);d=1-q/a
 p=min(F(1),3*F(11,4)/exlow(d/t))
 q=F(hi_q);d=1-q/a;C=t*logup(3/exlow(d/t))/2
 A=(U+F(3,8)+C)/(g-q);r=F(3,4)+2*(L-g*A)
 assert p<=F(lo_p_hi) and r>=F(hi_p_lo)
 print('ALT_CERTIFIED',ts,lo_q,lo_p_hi,hi_p_lo,'pup',float(p),'plow',float(r),flush=True)
