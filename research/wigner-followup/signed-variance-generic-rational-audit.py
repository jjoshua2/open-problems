from fractions import Fraction as F
from math import factorial
def exlo(x,n=40):return sum(x**k/F(factorial(k))for k in range(n+1))
# Generic core r interval 2/5..31/50, lambda=1/100, s<=17/50.
assert F(31,50)**2*F(20,23)<F(17,50)
# Source jet and f(0) ratios over t>=24, monotone in t.
assert exlo(F(33,50)*(24-F(11,10)))>50*50000
assert exlo(F(33,50)*24-F(11,10))>1000*(1+F(7,3)*24)
assert F(98,100)/F(1001,1000)>F(97,100)
assert F(102,100)/F(999,1000)<F(103,100)
# z windows separation lower via exp(-.25)<=4/5 and exp(-.36)>=16/25
sep=F(3,5)*(F(97,100)*36**2*F(16,25)-F(103,100)*25**2*F(4,5))
assert sep>173
# L upper via Fourier positivity, f0<=1 for t<4, source tail t>=4
Lmax=F(5,2)+F(320,147)+F(160,147)*F(3,8)**4*F(38,3)
assert Lmax<5
def el(x):assert 0<x<128;return (1-x/F(128))**128
M1=F(999,1000)*F(20,39)*F(1,5)*el(F(17,50)*25)
M2=F(999,1000)*F(20,39)*F(1,7)*el(F(17,50)*37)
var=M1*M2*sep**2/5
rr=F(2,5)**3*var
assert rr>F(1,10**11)
print('Lmax ceiling milli',-(-Lmax.numerator*1000//Lmax.denominator))
print('separation floor milli',sep.numerator*1000//sep.denominator)
print('window1 lower floor 1e-12',M1.numerator*10**12//M1.denominator)
print('window2 lower floor 1e-12',M2.numerator*10**12//M2.denominator)
print('r3 moment variance subtraction floor 1e-12',rr.numerator*10**12//rr.denominator)
