from fractions import Fraction as F
from math import isqrt
def at(x,n):
 s=sum((-1)**i*x**(2*i+1)/(2*i+1)for i in range(n));t=s+(-1)**n*x**(2*n+1)/(2*n+1)
 return min(s,t),max(s,t)
a,b=at(F(1,5),20);c,d=at(F(1,239),10);pilo=16*a-4*d
s3hi=F(isqrt(3*10**40)+1,10**20)
c=F(9068,10000);assert pilo>2*c*s3hi
alpha,R=F(95,100),F(115,100)
B=F('0.004595349166');J=F('0.011801725369')
g=(1-B)-(1-alpha**2*(1-B))/(c*(R**2-alpha**2))
assert g>F(7285,10000) and g-J>F(7167,10000)
print('G lower',g,float(g),'G minus J lower',g-J,float(g-J))
print('PASS exact rational geometric conversion')