import json,sys,math
from fractions import Fraction as F
from math import comb,isqrt
import sympy as s
Q=10**12
def dn(x,q=Q):return F(x.numerator*q//x.denominator,q)
def up(x,q=Q):return -dn(-x,q)
def sqrtup(x,q=Q):return F(isqrt(x.numerator*q*q//x.denominator)+1,q)
def expneg(x):
    # exact rational Taylor at x/m <=1; outward fixed precision products
    assert x>=0
    if not x:return F(1),F(1)
    m=math.ceil(x);y=x/m;term=total=F(1)
    for j in range(1,25):term*=y/j;total+=term
    upper=total+term*y/25*F(26,25)
    lo,hi=dn(1/upper,10**22),up(1/total,10**22);a=b=F(1)
    while m:
        if m%2:a=dn(a*lo,10**22);b=up(b*hi,10**22)
        lo=dn(lo*lo,10**22);hi=up(hi*hi,10**22);m//=2
    return a,b
def Uker(r,a):
    assert r>0
    if r>=2*a:return F(0)
    z=r/a
    return (2-z)**4*(z*z+8*z+10)/(160*r)
def vker(r,a):
    return F(6,5)/a if not r else 1/r-Uker(r,a)
def bern(P,l,u):
    n=P.degree()
    c=[sum(F(P.nth(j))*comb(j,k)*l**(j-k)*(u-l)**k for j in range(k,n+1)) for k in range(n+1)]
    return [sum(c[j]*F(comb(k,j),comb(n,j)) for j in range(k+1)) for k in range(n+1)]
# Rebuild both exact parent Barta certificates with same admitted rational witnesses.
# Independent alternate local expression and exact Bernstein transform.
def parent(c):
    R,L,a=map(F,[c['R'],c['L'],c['a']]);lam=F(c['lambda_lower'])
    x=s.symbols('x',positive=True);t=s.symbols('t',positive=True)
    w=sum(s.Rational(z)*t**i for i,z in enumerate(c['coeff']))
    assert w.subs(t,0)==1 and w.subs(t,1)==0 and L==R/2
    h=(2-x)**4*(x*x+8*x+10)/160
    p=s.Rational(3,16)*x*x*(4+x)*(2-x)**2
    assert s.integrate(p,(x,0,2))==1
    v=s.cancel(s.integrate(p,(x,0,t))/t+s.integrate(p/x,(x,t,2)))
    assert s.expand(1-t*v-h.subs(x,t))==0
    u=s.cancel(h/x)
    assert s.simplify(s.diff(u,x,2)-s.diff(u,x)/x-3*(x*x-4)**2*(x*x+2)/(32*x**3))==0
    assert s.expand(s.diff(h,x)+3*(2-x)**3*(x*x+6*x+4)/80)==0
    r=L*t
    ex=s.diff(w,t)/(2*L)+s.cancel((w-h.subs(x,r/a))/r)-w*w/2-lam
    last=F(0);nchecks=0;minimum=None
    for row in c['parts']:
        lo,hi=F(row['lo']),F(row['hi'])
        assert lo==last and hi>lo;last=hi
        plus=row['plus_active']
        assert (R+L*hi<=2*a if plus else R+L*lo>=2*a)
        assert R-L*hi>0 and R-L*lo<=2*a and 2*R-L*hi>2*a
        z=ex-h.subs(x,(R-r)/a)/(R-r)
        if plus:z-=h.subs(x,(R+r)/a)/(R+r)
        pol=s.Poly(s.cancel(z*(R-r)*(R+r if plus else 1)),t)
        prev=lo
        for b,e in row['cover']:
            b,e=F(b),F(e);assert b==prev and b<e;prev=e
            vmin=min(bern(pol,b,e));assert vmin>=0
            minimum=vmin if minimum is None else min(minimum,vmin);nchecks+=1
        assert prev==hi
    assert last==1
    outside=-2*(Uker(L,a)+Uker(R,a));assert outside==F(c['outside_lower'])>lam
    # Finite exact max bound on |w| over [0,1], for positive-transform gradient/kinetic reserve.
    W=max(abs(z) for i in range(64) for z in bern(s.Poly(w,t),F(i,64),F(i+1,64)))
    W=up(W)
    for row in c['rows']:
        n=row['N'];floor=dn(n*(lam-vker(F(0),a))+sum((n-d)*Uker(d*R,a) for d in range(1,n)))
        assert floor==F(row['lower_total'])
    return dict(R=R,L=L,a=a,lam=lam,outside=outside,exterior_gap=outside-lam,W=W,checks=nchecks,bernstein_min=minimum)

aux=json.load(sys.stdin)
for c in aux:
    R,L,a=map(F,[c['R'],c['L'],c['a']]);lam=F(c['lambda_lower'])
    x=s.symbols('x',positive=True);t=s.symbols('t',positive=True)
    w=sum(s.Rational(z)*t**i for i,z in enumerate(c['coeff']))
    assert w.subs(t,0)==1 and w.subs(t,1)==0
    h=(2-x)**4*(x*x+8*x+10)/160
    r=L*t
    ex=s.diff(w,t)/(2*L)+s.cancel((w-h.subs(x,r/a))/r)-w*w/2-lam
    split=(2*a-R)/L;assert 0<split<1
    rows=[]
    for lo,hi,plus in [(F(0),split,True),(split,F(1),False)]:
        z=ex-h.subs(x,(R-r)/a)/(R-r)
        if plus:z-=h.subs(x,(R+r)/a)/(R+r)
        poly=s.Poly(s.cancel(z*(R-r)*(R+r if plus else 1)),t)
        cover=[]
        def splitbox(lo,hi,depth=0):
            v=min(bern(poly,lo,hi))
            if v>=0:cover.append([str(lo),str(hi)]);return
            if depth>=16:raise ValueError((R,lo,hi,v))
            m=(lo+hi)/2
            splitbox(lo,m,depth+1);splitbox(m,hi,depth+1)
        splitbox(lo,hi)
        rows.append(dict(lo=str(lo),hi=str(hi),plus_active=plus,cover=cover))
    c['parts']=rows;c['outside_lower']=str(-2*(Uker(L,a)+Uker(R,a)));c['rows']=[]
    c['verified']=parent(c)
print(json.dumps(aux,default=str))
