from fractions import Fraction as Q
def atan_bounds(n,m):
 s=sum(((-1)**k*Q(1,(2*k+1)*n**(2*k+1)) for k in range(m)),Q(0));t=s+(-1)**m*Q(1,(2*m+1)*n**(2*m+1))
 return min(s,t),max(s,t)
a,b=atan_bounds(5,32);c,d=atan_bounds(239,10)
pi_lo=16*a-4*d;pi_hi=16*b-4*c
assert pi_lo>Q(314159265358979,100000000000000)
Tlo=Q(22099,20000);assert Tlo**3<Q(2187,16000)*pi_lo**2
# At uniform smearing R=1, exact Coulomb half-self and neutral background costs sum .9.
R=Q(1);Cself=Q(3,5)/R;Cback=Q(3,10)*R**2
assert Cself+Cback==Q(9,10)
L=Q(10023,20000)
assert Tlo-L==Q(60380,100000) and L+Q(9,10)==Q(140115,100000)
assert Q(9,10)-(Tlo-L)==Q(29620,100000)
print('Exact constants PASS: pi Machin enclosure, T_F floor 22099/20000, classical .9, high-/low-density coefficients')
