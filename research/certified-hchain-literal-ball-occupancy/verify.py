
import json,sys,math,hashlib
from pathlib import Path
from fractions import Fraction as F
from math import comb,isqrt
import sympy as s
D=json.load(sys.stdin,parse_float=F) if len(sys.argv)==1 else json.loads(Path(sys.argv[1]).read_text(),parse_float=F)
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
# Exact compact hydrogenic product upper. χ=1 through b, linear to 0 at L.
# Tail_k(r)=∫_r∞ t^k e^-2t dt, exact polynomial times exp.
def tail(k,r):
    poly=sum(F(math.factorial(k),math.factorial(k-j)*2**(j+1))*r**(k-j) for j in range(k+1))
    e=expneg(2*r)
    return (e[0]*poly,e[1]*poly)
def integral(k,b,L):
    x,y=tail(k,b),tail(k,L)
    return max(F(0),x[0]-y[1]),x[1]-y[0]
def local_trial(L):
    out=[]
    for i in range(1,50):
        b=L*F(i,50);d=L-b
        J2,J3,J4=(integral(k,b,L) for k in (2,3,4))
        # weighted norm integrand r²*(L−r)² on linear segment.
        normlo=F(1,4)-tail(2,b)[1]+(L*L*J2[0]-2*L*J3[1]+J4[0])/d**2
        if normlo<=0:continue
        excess=J2[1]/(2*d*d*normlo)
        out.append((excess,b,normlo))
    return min(out)

# Reconstruct kernel positivity, cutoff derivative and squared-distance convexity.
x,r,t=s.symbols('x r t',positive=True)
h=(2-x)**4*(x*x+8*x+10)/160
p=s.Rational(3,16)*x*x*(4+x)*(2-x)**2
assert s.integrate(p,(x,0,2))==1
v=s.cancel(s.integrate(p,(x,0,t))/t+s.integrate(p/x,(x,t,2)))
assert s.expand(1-t*v-h.subs(x,t))==0
u=s.cancel(h/x)
assert s.simplify(s.diff(u,x,2)-s.diff(u,x)/x-3*(x*x-4)**2*(x*x+2)/(32*x**3))==0
assert s.expand(s.diff(h,x)+3*(2-x)**3*(x*x+6*x+4)/80)==0
def cover(poly,lo,hi):
    leaf=[]
    def go(a,b,depth):
        z=min(bern(poly,a,b))
        if z>=0:leaf.append((a,b,z));return
        if depth>=20:raise AssertionError(('Bernstein fail',a,b,z))
        m=(a+b)/2;go(a,m,depth+1);go(m,b,depth+1)
    go(lo,hi,0)
    return leaf
def verify_witness(c):
    R,a,rc,lam=map(F,[c['R'],c['a'],c['rc'],c['lambda']]);L=R/2
    assert 0<rc<L and R<=2*a<3*R/2 and a>rc
    lp=sum(F(z)*t**i for i,z in enumerate(c['left']))
    rp=sum(F(z)*t**i for i,z in enumerate(c['right']))
    assert lp.subs(t,0)==1 and rp.subs(t,1)==0 and lp.subs(t,1)==rp.subs(t,0)
    wl=lp.subs(t,r/rc);wr=rp.subs(t,(r-rc)/(L-rc))
    if c['kind']=='step':
        gamma=Uker(2*rc,a)/2;mu=F(c['fac'])*Uker(2*rc,a)
        r0=rc;pin=s.S.Zero
        pair_cert=[]
    else:
        gamma=F(c['gamma']);mu=gamma*F(c['outfactor']);r0=F(c['r0']);k=int(c['k'])
        assert 0<r0<rc and k in (1,2) and gamma>0
        pin=s.Rational(str(gamma))*((r-r0)/(rc-r0))**k
        # sufficient pair residual test at average radius r: U(2r)+2p(r)>=2gamma.
        # multiply by 2r; 2rc<2a, kernel exact active.
        def pc(a0,b0,P):
            poly=s.Poly(s.expand(h.subs(x,2*r/a)+4*r*(P-gamma)),r)
            return cover(poly,a0,b0)
        pair_cert=pc(F(0),r0,s.S.Zero)+pc(r0,rc,pin)
    assert gamma>0 and mu>=gamma
    # split exact local intervals at rc, r0, and spectator cutoff R+r=2a.
    cuts=sorted(set([F(0),r0,rc,L]+([2*a-R] if 0<2*a-R<L else [])))
    blocks=[]
    for lo,hi in zip(cuts,cuts[1:]):
        mid=(lo+hi)/2
        w=wl if mid<rc else wr
        P= s.S.Zero if mid<r0 else pin if mid<rc else s.Rational(str(mu))
        spectator=h.subs(x,(R-r)/a)/(R-r)
        plus=R+mid<2*a
        if plus:spectator+=h.subs(x,(R+r)/a)/(R+r)
        assert R-hi>0 and R-lo<=2*a and 2*R-hi>2*a
        assert R+hi<=2*a if plus else R+lo>=2*a
        expr=s.diff(w,r)/2+(w-h.subs(x,r/a))/r-w*w/2-spectator-P-lam
        pol=s.Poly(s.cancel(expr*r*(R-r)*(R+r if plus else 1)),r)
        z=cover(pol,lo,hi)
        blocks.append(dict(lo=lo,hi=hi,plus=plus,cover=z))
    outside=-2*(Uker(L,a)+Uker(R,a))-mu
    assert outside>=lam
    # dual compact support, exactly separates interior balls.
    ell=min(a-rc,R-a-rc)
    if ell>0:
        assert ell+rc<=a and ell+a+rc<=R and 2*ell<R
        K=5*a**6/ell**5
        # exact charge-assisted defect cost and event cost.
        coeff=min(gamma+1/(2*K),(3*gamma+mu)/4,mu)
        ecoeff=min(mu,2*gamma+1/K)
        # charge alone + outside count gives much weaker bound
        charge_only=min(1/(2*K),mu/4)
    else:
        ell=F(0);K=None;coeff=min(gamma,mu);ecoeff=min(mu,2*gamma);charge_only=F(0)
    return dict(name=c['name'],R=R,a=a,rc=rc,lambda_lower=lam,gamma=gamma,mu=mu,dual_support_radius=ell,dual_Dirichlet_norm=K,defect_coeff_pair_only=min(gamma,mu),defect_coeff_charge_joint=coeff,event_coeff_pair_only=min(mu,2*gamma),event_coeff_charge_joint=ecoeff,defect_coeff_charge_only=charge_only,blocks=blocks,pair_certificate=pair_cert,outside_floor=outside)
verified=[verify_witness(c) for c in D['witnesses']]
rows=[]
for c in D['sources']:
    raw=c['raw'].encode()
    assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==c['sha']==c['live']
    j=json.loads(raw,parse_float=F);n=c['n'];R=F(c['R'])
    assert j['instance_id']==c['id'] and j['boundary']=='O' and j['n_sites']==n and j['params']['basis']=='none' and j['params']['R']==R and j['params']['N_up']==j['params']['N_dn']==n//2
    compact_ex,b,z=local_trial(R/2);compactU=n*(compact_ex-F(1,2))
    key=f'{n},{int(R)}'
    prior=F(D['upper_total'][key]) if key in D['upper_total'] else None
    if n==2:
        univ=-1-F(2997570,500003)/R**6
        prior=univ if prior is None else min(prior,univ)
    U=compactU if prior is None else min(prior,compactU)
    vals=[]
    for w in verified:
        if w['R']!=R:continue
        a=w['a'];l=w['lambda_lower']
        # same physical nuclear distances, positive residual retained
        Ltilt=n*(l-vker(F(0),a))+sum((n-d)*Uker(d*R,a) for d in range(1,n))
        gap=U-Ltilt;assert gap>=0
        base=max(F(0),dn(1-gap/(n*w['defect_coeff_pair_only'])))
        joint=max(F(0),dn(1-gap/(n*w['defect_coeff_charge_joint'])))
        ev=max(F(0),dn(1-gap/w['event_coeff_pair_only']))
        jev=max(F(0),dn(1-gap/w['event_coeff_charge_joint']))
        co=max(F(0),dn(1-gap/(n*w['defect_coeff_charge_only']))) if w['defect_coeff_charge_only'] else F(0)
        # actual vacancy and multi counts from D_bad and integer relation
        # vacancy (#empty)=n_out+sum(m−1) <=D; multiplies <=D/2.
        multi=min(F(1),up((1-joint)/2))
        vals.append(dict(witness=w['name'],radius=w['rc'],energy_upper=U,tilted_floor=Ltilt,budget=gap,mean_single_lower=joint,mean_single_pair_only_lower=base,all_single_probability_lower=jev,all_single_pair_only_lower=ev,mean_single_charge_only_lower=co,fraction_multi_upper=multi))
    bestmean=max(vals,key=lambda q:q['mean_single_lower'])
    bestall=max(vals,key=lambda q:q['all_single_probability_lower'])
    rows.append(dict(id=c['id'],R=R,N=n,results=vals,best_mean=bestmean,best_all=bestall))
print(json.dumps(dict(witnesses=verified,rows=rows),default=str,indent=2))
