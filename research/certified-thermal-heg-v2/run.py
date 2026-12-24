"""Rational certificate for r_s=2, theta=1 spin-unpolarized UEG free energy.
No floating-point calculations in the certificate, only integer/Fraction.
"""
import json
from fractions import Fraction as Q
from math import isqrt, comb
from itertools import product

class I:
    def __init__(self, l, h=None):
        self.l, self.h = Q(l), Q(l if h is None else h)
        assert self.l <= self.h
    def __add__(self, b):
        b = cast(b)
        return I(self.l+b.l, self.h+b.h)
    __radd__ = __add__
    def __neg__(self):
        return I(-self.h,-self.l)
    def __sub__(self, b): return self + (-cast(b))
    def __rsub__(self,b): return cast(b)+(-self)
    def __mul__(self,b):
        b=cast(b)
        opts=(self.l*b.l,self.l*b.h,self.h*b.l,self.h*b.h)
        return I(min(opts),max(opts))
    __rmul__=__mul__
    def __truediv__(self,b):
        b=cast(b)
        assert b.l*b.h>0
        return self*I(1/b.h,1/b.l)
    def __rtruediv__(self,b): return cast(b)/self

def cast(a): return a if isinstance(a,I) else I(a)
def sqrt(a):
    a=cast(a)
    assert a.l >= 0
    D=10**38
    def lower(q):
        return Q(isqrt(q.numerator*D*D//q.denominator),D)
    return I(lower(a.l),lower(a.h)+Q(1,D))

def atan_inv(n,terms):
    # alternating series, next sign sets bound
    s=sum(((-1)**i*Q(1,(2*i+1)*n**(2*i+1)) for i in range(terms)), Q())
    t=s+(-1)**terms*Q(1,(2*terms+1)*n**(2*terms+1))
    return I(min(s,t),max(s,t))

PI=16*atan_inv(5,32)-4*atan_inv(239,12)
SQPI=sqrt(PI)
KF=I(Q("0.9595791463387565033124101631233477"),Q("0.9595791463387565033124101631233478"))
assert 32*KF.l**3 <= 9*PI.l and 32*KF.h**3 >= 9*PI.h
TF=KF*KF/2

def log_pos(z,terms=12):
    # log z=2*atanh((z-1)/(z+1)); bound omitted geometric series
    t=(z-1)/(z+1); u=abs(t)
    s=2*sum((t**(2*i+1)/Q(2*i+1) for i in range(terms)), Q())
    err=2*u**(2*terms+1)/(Q(2*terms+1)*(1-u*u))
    return I(s-err,s+err)

N=58
def coeffs(z):
    a=z/(1+z)
    # polynomial L_z(y)=sum_{j=0}^{N} a^(j+1)y(1-y)^j
    coeff=[Q() for _ in range(N+2)]
    for j in range(N+1):
        for k in range(j+1):
            coeff[k+1]+=a**(j+1)*(-1)**k*comb(j,k)
    return coeff, a**(N+2)/(1-a)

def moment(z,p):
    c,tail=coeffs(z)
    def g(m):
        if p==2: return SQPI/(4*m*sqrt(m))
        assert p==4
        return 3*SQPI/(8*m*m*sqrt(m))
    s=I(0)
    for m in range(1,len(c)):
        s+=c[m]*g(m)
    return I(s.l,(s+tail*g(1)).h)


def ideal_bracket(tau,zl,zh):
    # x=k/(kF sqrt(tau)), normalization int x²n dx = 1/(3 tau^(3/2)).
    tr=I(tau)*sqrt(tau)
    density=1/(3*tr)
    ml=moment(zl,2);mh=moment(zh,2)
    assert ml.h < density.l and density.h < mh.l
    M4=I(moment(zl,4).l,moment(zh,4).h)
    logz=I(log_pos(zl).l,log_pos(zh).h)
    # At target T=TF, trial is ideal canonical T'=tau*T.
    # F_ideal_relative = T [log z + tau^(3/2)(3tau-5) M4].
    F=TF*(logz+tr*(3*tau-5)*M4)
    return F

# Actual ideal free energy at target T.
f0=ideal_bracket(Q(1),Q("0.9787678"),Q("0.9787680"))
# A colder free-gas trial density matrix, evaluating at physical T.
tau=Q(89,100);zl=Q("1.225085729");zh=Q("1.225085731")
ff=ideal_bracket(tau,zl,zh)
c,_=coeffs(zl)
s=I(0)
for m in range(1,len(c)):
    for n in range(1,len(c)):
        s+=c[m]*c[n]/((m+n)*sqrt(m*n))
assert s.l>0
xm=3*KF*tau*tau*s/8
upper=(ff-xm).h
print("upper exploratory decimals",float(ff.l),float(ff.h),float(xm.l),float(upper),flush=True)

# Lower: Golden-Thompson / DPP negativity / shift-matching convolution.
# Smear each electron uniformly in a ball R=r_s=2. Coulomb remainder for d<2R:
# h(d)=1/R*(1/x - 6/5 + x²/2 -3x³/16 +x⁵/160), x=d/R.
# h is nonnegative/decreasing. Partition in a-cubes, all unlike-spin cell shifts.
R=Q(2); a=Q(9,10)
H=Q(0);count=0
for d in product(range(-6,7),repeat=3):
    w=sum((abs(i)+1)**2 for i in d)
    distance_upper=(a*sqrt(w)).h
    if distance_upper>=2*R:continue
    x=distance_upper/R
    h=(1/x-Q(6,5)+x*x/2-Q(3,16)*x**3+x**5/160)/R
    assert h>0
    H+=h;count+=1
assert H>0
# Exact rational lower on correction using 1-exp(-x), no logarithm.
def exp_minus(x):
    x=cast(x)
    assert x.l>=0 and x.h<10
    # Round input outward to small-denominator fractions, evaluate alternating Taylor.
    D=10**22
    l=Q((x.l*D).__floor__(),D); h=Q((x.h*D).__ceil__(),D)
    def check(t):
        term=Q(1);v=Q(1)
        for j in range(1,41):term*=-t/j;v+=term
        nxt=term*(-t)/41
        assert abs(nxt)<abs(term)
        return I(v+nxt,v)
    return I(check(h).l,check(l).h)
density=3/(32*PI)
lam=density*a**3/2
p=1-exp_minus(lam)
q=1-exp_minus(H/TF)
assert p.l>0 and q.l>0
correction=TF*p*p*q/(density*a**3)
lower=f0.l-Q(9,20)+correction.l
print("lower exploratory decimals",float(f0.l),count,float(H),float(correction.l),float(lower),flush=True)
D=10**7
lo=Q((lower*D).__floor__(),D);hi=Q((upper*D).__ceil__(),D)
assert lo>Q("-0.9806620") and hi<Q("-0.6175871")
print(json.dumps({"interval":[str(lo),str(hi)]}))
