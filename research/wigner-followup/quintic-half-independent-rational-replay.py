from fractions import Fraction as Q
def chi(x):return 1-10*x**3+15*x**4-6*x**5
best=None
for k in range(1000):
    l=Q(k,1000);r=Q(k+1,1000)
    assert 0<=chi(r)<=chi(l)<=1
    z=Q(1,2) if l<=Q(1,2)<=r else (r if r<Q(1,2) else l)
    upper=120*chi(l)**2*z**2*(1-z)**2
    assert upper<Q(15,4)
    if best is None or upper>best[0]:best=(upper,k)
U,k=best
print(1000,k,str(U),str(Q(15,4)-U),U.numerator*10**9//U.denominator)
