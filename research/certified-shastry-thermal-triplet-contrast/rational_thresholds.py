from fractions import Fraction as F
from math import factorial
a=F(65227935,10**8);g=F(4,5);U=F(-430736149,10**9);L=F(-4584783,10**7)
assert 0<a<g
# e <= sum 0..4 + geometric tail from 1/5! with ratio <=1/6.
eup=F(11,4);assert sum(F(1,factorial(k))for k in range(5))+F(1,120)/(1-F(1,6))<eup

def explower(x,n=64):
 assert x>=0
 return sum(x**k/factorial(k)for k in range(n+1))
def log1pupper(y,n=48):
 assert y>=0
 z=y/(2+y);assert 0<=z<1
 # z= y/(2+y), log(1+y)=2*atanh z. Positive tail bounded by geometric series.
 return 2*sum(z**(2*k+1)/F(2*k+1)for k in range(n))+2*z**(2*n+1)/F(2*n+1)/(1-z*z)
def dec_lo(v,k=8):
 return (v.numerator*10**k//v.denominator)/10**k
def dec_hi(v,k=8):
 return (-((-v).numerator*10**k//(-v).denominator))/10**k
def lowg_upper(q,t):
 d=1-q/a;assert 0<d<=1 and t>0
 return min(F(1),3*eup/explower(d/t)),d
def highg_lower(q,t):
 d=1-q/a;assert 0<d<=1 and q<g and t>0
 # finite F(q)/site>=-3/8-correction using decoupled triplet reference, correction enclosed upward.
 y=3/explower(d/t)
 correction=t*log1pupper(y)/2
 A=(U+F(3,8)+correction)/(g-q)
 D=L-g*A
 p=F(3,4)+2*D
 return A,p,correction,d
for qs in ['.5','.55','.6','.63']:
 q=F(qs)
 for ts in ['.005','.01','.02','.05']:
  t=F(ts);p,d=lowg_upper(q,t);print('LOW',qs,ts,'Delta',str(d),'triplet_up',dec_hi(p), 'singlet_low',dec_lo(1-p),flush=True)
for qs,ts in [('.648','.005'),('.644','.01'),('.632','.02'),('.619','.03'),('.604','.04'),('.587','.05'),('.569','.06'),('.529','.08'),('.485','.1'),('.39','.14')]:
 q,t=F(qs),F(ts);A,p,C,d=highg_lower(q,t)
 generic=F(3,4)+2*(L-g*(U+F(3,8)+t*F(7,10))/(g-a))
 print('HIGH',ts,'q',qs,'Delta',str(d),'correction_up',dec_hi(C),'NN_up',dec_hi(A),'triplet_low',dec_lo(p),'singlet_up',dec_hi(1-p),'generic_triplet_low',dec_lo(generic),flush=True)
 # verify explicit outward rounded values as Fractions rather than float.
 assert F(str(dec_hi(A)))>=A and F(str(dec_lo(p)))<=p and F(str(dec_hi(C)))>=C
# Selected exact conservative claims, simultaneous at same dimensionless physical T.
for ts,lo_q,lo_p_hi,hi_q,hi_p_lo in [
 ('.005','.63','.009','.648','.404'),
 ('.01','.6','.003','.644','.373'),
 ('.02','.5','.0001','.632','.316'),
 ('.05','.5','.08','.587','.187')
]:
 t=F(ts);p,d=lowg_upper(F(lo_q),t);A,r,C,d2=highg_lower(F(hi_q),t)
 assert p<=F(lo_p_hi) and r>=F(hi_p_lo), (ts,float(p),float(r))
 print('CERTIFIED_CONTRAST',ts,lo_q,lo_p_hi,'.8',hi_p_lo,flush=True)
