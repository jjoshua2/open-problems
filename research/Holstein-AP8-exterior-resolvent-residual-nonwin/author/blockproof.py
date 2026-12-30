from fractions import Fraction as F
from math import factorial as f
# normalized displacement A[n,k]=sqrt(f(n)f(k))* exp(-9/4)* (sqrt(9/2))**(n+k) times rational polynomial. Factor diagonal sqrt(f(n)*(9/2)^n) -> A=exp(-9/4) D R D.
# Congruence of c^2 I - A^T A by D^-1 gives c^2 D^-2 - exp(-9/2) R^T D^2 R.
x=F(9,2); c=F(9,10)
# outward exp(-9/2) upper from exp positive lower Taylor
u=1/sum((x**j/F(f(j)) for j in range(101)),F(0))
def det(a):
 if len(a)==1:return a[0][0]
 return sum((-1)**j*a[0][j]*det([row[:j]+row[j+1:] for row in a[1:]]) for j in range(len(a)))
for s in range(10):
 ns=list(range(max(0,7-s),10-s)); w=[F(f(n))*x**n for n in ns]
 R=[[sum(F((-1)**(n-j),f(n-j)*f(k-j)*f(j))*x**(-j) for j in range(min(n,k)+1)) for k in ns] for n in ns]
 G=[[sum(w[l]*R[l][i]*R[l][j] for l in range(len(ns))) for j in range(len(ns))] for i in range(len(ns))]
 A=[[(c*c/w[i] if i==j else 0)-u*G[i][j] for j in range(len(ns))] for i in range(len(ns))]
 minors=[det([row[:k] for row in A[:k]]) for k in range(1,len(ns)+1)]
 assert all(v>0 for v in minors)
 print(s,ns,'positive exact minors',[(v.numerator.bit_length(),v.denominator.bit_length()) for v in minors])
print('CERTIFIED block norm < 9/10; sign reversal parity conjugation')
