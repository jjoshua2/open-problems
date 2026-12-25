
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
parent_data={int(r):parent(z['certificate']) for r,z in D['parents'].items()}
auxiliary_data=[parent(c) for c in D['auxiliary']]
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
# SPD exact LDL and linear solves, all rational.
def ldl(A,shift=F(0)):
    n=len(A);L=[[F(int(i==j)) for j in range(n)] for i in range(n)];d=[]
    for i in range(n):
        v=A[i][i]-shift-sum(L[i][k]**2*d[k] for k in range(i))
        if v<=0:return None
        d.append(v)
        for j in range(i+1,n):
            L[j][i]=(A[j][i]-sum(L[j][k]*L[i][k]*d[k] for k in range(i)))/v
    return L,d
def solve(L,d,p):
    n=len(p);x=[]
    for i in range(n):x.append(p[i]-sum(L[i][j]*x[j] for j in range(i)))
    y=[x[i]/d[i] for i in range(n)];z=[F(0)]*n
    for i in range(n-1,-1,-1):z[i]=y[i]-sum(L[j][i]*z[j] for j in range(i+1,n))
    return z
def gram_floor(A,unif):
    lo=int(unif*10**10); hi=int(A[0][0]*10**10)+1
    assert ldl(A,F(lo,10**10)) is not None
    while hi-lo>1:
        m=(lo+hi)//2
        if ldl(A,F(m,10**10)):lo=m
        else:hi=m
    return F(lo,10**10)
outs=[]
for c in D['sources']:
    raw=c['raw'].encode();hsh=hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()
    j=json.loads(raw,parse_float=F);n=c['n'];R=F(c['R'])
    assert hsh==c['sha']==c['live'] and j['instance_id']==c['id'] and j['boundary']=='O' and j['n_sites']==n
    assert j['params']['basis']=='none' and j['params']['R']==R and j['params']['N_up']==j['params']['N_dn']==n//2
    p=parent_data[int(R)];a,L=p['a'],p['L'];v0=vker(F(0),a)
    retained=n*(p['lam']-v0)+sum((n-d)*Uker(d*R,a) for d in range(1,n))
    # Lower anchor for energy actual best is separate; never attach retained defect to a stronger unrelated lower.
    Lbest=F(c['Lbest']);assert Lbest>=dn(retained)
    compact_ex,b,norm=local_trial(L);compactU=n*(compact_ex-F(1,2))
    key=f'{n},{int(R)}'; priorU=F(D['upper_total'][key]) if key in D['upper_total'] else None
    if n==2: # universal neutral binding lower from previously audited trial
        univ=-1-F(2997570,500003)/R**6
        priorU=univ if priorU is None else min(priorU,univ)
    U=compactU if priorU is None else min(priorU,compactU)
    gap=U-retained;assert gap>0
    # Positive-reserve controls (joint, not independently spent energy).
    exterior=gap/(n*p['exterior_gap']);assert exterior<1
    # E[1/N sum unordered pair count], expected number of close pairs per electron; not probability for randomly ordered pair.
    pair=[]
    for dr in (1,2,3,4,5,6):
        k=Uker(F(dr),a);cap=min(F(n-1,2),gap/(n*k))
        double=min(F(1),cap)
        pair.append(dict(distance=dr,per_electron=up(cap),per_unordered_pair=up(2*cap/(n-1)),fraction_nuclear_balls_radius_half_with_ge2=up(double),prob_any_ball_ge2=min(F(1),up(n*double))))
    # Coulomb-fit charge q=G^-1 u, u_A=Σ_i v(|x_i-R_A|), not literal occupation.
    G=[[vker(abs(i-j)*R,a) for j in range(n)] for i in range(n)]
    lu=ldl(G);assert lu
    unif=v0-F(7,5)/R-2*Uker(R,a)
    assert unif>0 and 2*R>=2*a
    gram=gram_floor(G,unif);assert gram>=unif-F(1,10**10)
    # for charge modes p, [p^T(q−1)]² bounded D* p^TG^-1p, normalization by n².
    modes={}
    for nm,z in [('uniform',[F(1)]*n),('alternating',[F((-1)**i) for i in range(n)]),('left_minus_right',[F(1 if i<n//2 else -1) for i in range(n)])]:
        sol=solve(*lu,z);assert all(sum(G[i][j]*sol[j] for j in range(n))==z[i] for i in range(n))
        modes[nm]=up(2*gap*sum(z[i]*sol[i] for i in range(n))/n**2)
    # Exterior+close pair+charge defect all come from a single joint energy inequality.
    # kinetic upper from exact positive transform energy ≤ gap and log-derivative ≤ W.
    Tupper=n*(p['W']+sqrtup(2*gap/n))**2/2
    # transverse bounded field bound Tlower: at least (1−exterior) of electron probability
    # lies within cylinder distance≤L from the nuclear axis; divergence≥2/L there,
    # nonnegative outside, |F|≤1; Cauchy integration by parts.
    Tlower=n*(1-exterior)**2/(2*L*L)
    # compare directly with other same-size actual lower at other R, by joint electron/nuclei dilation.
    transfer=[]
    for other in D['sources']:
        if other['n']!=n or other['R']==c['R']:continue
        sc=F(other['R'],c['R']);coef=1/sc**2-1/sc
        bnd=(F(other['Lbest'])-U/sc)/coef
        transfer.append((other['id'],sc,bnd,'lower' if coef>0 else 'upper'))
        if coef>0:Tlower=max(Tlower,bnd)
        else:Tupper=min(Tupper,bnd)
    prior_kin=[Tlower,Tupper]
    for x in auxiliary_data:
        Rp=x['R'];sc=Rp/R;coef=1/sc**2-1/sc
        if not coef:continue
        lp=n*(x['lam']-vker(F(0),x['a']))+sum((n-d)*Uker(d*Rp,x['a']) for d in range(1,n))
        bnd=(lp-U/sc)/coef
        if coef>0 and bnd>Tlower:
            Tlower=bnd;transfer.append(('auxiliary R='+str(Rp),sc,bnd,'lower'))
        if coef<0 and bnd<Tupper:
            Tupper=bnd;transfer.append(('auxiliary R='+str(Rp),sc,bnd,'upper'))
    joint={}
    for dr in (2,4):
        # if at least one electron outside nuclear union OR one close pair,
        # the retained positive penalties together cost >= min(Delta,U(dr))
        joint[str(dr)]=max(F(0),dn(1-gap/min(p['exterior_gap'],Uker(F(dr),a))))
    assert Tlower<=Tupper
    outs.append(dict(id=c['id'],R=R,N=n,cusp_floor=retained,active_energy_floor=Lbest,upper=U,compact_product_U=compactU,compact_b=b,compact_norm_lower=norm,upper_kind='prior_exact' if priorU is not None and U==priorU else 'new_compact_product',reserve_per_electron=up(gap/n),outside_fraction=up(exterior),inside_fraction=dn(1-exterior),pair=pair,uniform_gram_floor=unif,finite_gram_floor=gram,coarse_charge_variance_per_nucleus=up(2*gap/(n*gram)),coarse_charge_variance_uniform=up(2*gap/(n*unif)),charge_modes_squared= modes,joint_all_inside_and_no_close_pair=joint,kinetic_prior=[dn(prior_kin[0]/n),up(prior_kin[1]/n)],kinetic_per_electron=[dn(Tlower/n),up(Tupper/n)],dilation_transfer=transfer))
print(json.dumps(dict(parent=parent_data,auxiliary=auxiliary_data,rows=outs),default=str,indent=2))
