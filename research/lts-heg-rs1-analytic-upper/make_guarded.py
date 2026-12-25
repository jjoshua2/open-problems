from pathlib import Path
s=Path('refined.py').read_text()
s=s.replace('EPS = 1e-9','EPS = 1e-7') # 500x larger than derived termwise arithmetic error; actual margins printed.
s=s.replace('from math import e as E_NUM, exp, factorial, pi, sqrt','from math import factorial, sqrt\nfrom fractions import Fraction as F\n# Exactly specified nearest decimal constants with directed analytic checks below.\npi=3.141592653589793; E_NUM=2.718281828459045')
# Taylor helpers replace system libm exp/sinc/sin/cos in upper source.
start=s.index('def legendre')
s=s[:start]+'''def ex(a):
    a=np.asarray(a,dtype=np.float64)
    require(np.all(np.isfinite(a)) and np.max(a)<700,'exp input range')
    u=np.maximum(a,-690.)
    k=np.rint(u/0.6931471805599453).astype(np.int32)
    z=u-k*0.6931471805599453
    require(np.max(np.abs(z))<.35,'exp reduction')
    v=np.ones_like(z)
    for j in range(16,0,-1): v=1+z*v/j
    return np.ldexp(v,k)
def exp(x):return float(ex(x))
def trig(x):
    x=np.asarray(x,dtype=np.float64)
    require(np.max(np.abs(x))<500,'trig input range')
    n=np.rint(x/(pi/2)).astype(np.int32)
    z=x-n*(pi/2)
    require(np.max(np.abs(z))<.786,'trig reduction')
    zz=-z*z
    p=np.ones_like(z);q=np.ones_like(z)
    for j in range(10,0,-1):
        p=1+zz*p/((2*j)*(2*j+1))
        q=1+zz*q/((2*j-1)*(2*j))
    sin=z*p;cos=q;mod=n%4
    return np.choose(mod,[sin,cos,-sin,-cos]),np.choose(mod,[cos,-sin,-cos,sin])
def sinc_rad(x):
    x=np.asarray(x,dtype=np.float64)
    z=-np.minimum(np.abs(x),.5)**2;v=np.ones_like(z)
    for j in range(10,0,-1):v=1+z*v/((2*j)*(2*j+1))
    return np.where(np.abs(x)<=.5,v,trig(x)[0]/np.maximum(np.abs(x),.5)*np.sign(x))
def erf_positive(x):
    x=np.asarray(x,dtype=np.float64);t=np.minimum(x,6.);v=t.copy();term=t.copy()
    for j in range(1,161):
        term=term*(2*t*t)/(2*j+1);v+=term
    return np.where(x>6,1.,(2/sqrt(pi))*ex(-t*t)*v)
def erfc_positive(x):
    # Adjacent continued fractions, positive recursion, valid all x>0. For small x difference safe.
    if x<1:return 1-float(erf_positive(np.asarray(x)))
    y=x*x
    a=b=0.
    for j in range(160,0,-1):a=j/(2*y*(1+a))
    for j in range(161,0,-1):b=j/(2*y*(1+b))
    require(abs(a-b)<1e-11,'Mills adjacent convergence')
    return exp(-y)/(sqrt(pi)*x*(1+(a+b)/2))
def pow15(x):return x*np.sqrt(x)
def cubeup(x):
    # Approximate proposal followed by exact dyadic check (with 1e-12 reserve).
    p=float(x**(1/3))*(1+1e-12)
    require(F.from_float(p)**3>=F.from_float(float(x)),'cube-root upper')
    return p
def rational_rule(n,xx,ww):
    # Prove exact root brackets from rational signs and weight enclosures by Markov.
    def table(x):
        a,b=F(1),x
        for k in range(2,n+1):a,b=b,((2*k-1)*x*b-(k-1)*a)/k
        return a,b
    d=F(1,10**15)
    prior=F(2)
    for t,u in zip(xx,ww):
        t,u=F.from_float(float(t)),F.from_float(float(u))
        low,high=t-d,t+d
        require(-1<low<high<prior,'root bracket separation')
        prior=low
        a,b=table(low);c,e=table(high)
        require(b*e<0,'Legendre root bracket')
        v,q=table(t);der=n*(t*q-v)/(t*t-1)
        # |P_n''|<=n^4 on [-1,1] by two Markov inequalities and |P_n|<=1.
        l=abs(der)-n**4*d;h=abs(der)+n**4*d
        require(l>0,'weight derivative')
        r0=min(low*low,high*high) if low*high>0 else F(0);r1=max(low*low,high*high)
        wl=2/((1-r0)*h*h);wh=2/((1-r1)*l*l)
        require(u*(1-F(1,10**8))<=wl<=wh<=u*(1+F(1,10**8)),'weight bracket')
    return xx,ww

'''+s[start:]
s=s.replace('return np.array([float(y) for y in x]), np.array([float(a) for a in w])','return rational_rule(n,np.array([float(y) for y in x]),np.array([float(a) for a in w]))')
s=s.replace('np.exp(', 'ex(')
# P stable near zero; Taylor j up to 9, last remainder at x=1 <1e-20.
a=s.index('    series =',s.index('def P('));b=s.index('\n\ndef expand',a)
s=s[:a]+'''    z=np.minimum(x,1.)**2
    series=sum((-1)**j*z**j*(2*j+2)/factorial(2*j+3) for j in range(10))
    si,co=trig(x)
    return KF**3/(2*pi**2)*np.where(x<=1,series,(si-x*co)/np.maximum(x,1.)**3)
'''+s[b:]
s=s.replace('np.sinc(np.outer(de_u * x, q_pi))','sinc_rad(np.outer(de_u * x,q))')
s=s.replace('(pi / A) ** 1.5','pow15(pi / A)').replace('(pi / a) ** 1.5','pow15(pi / a)').replace('(pi / (a1 + a2)) ** 1.5','pow15(pi / (a1+a2))').replace('(pi / (a1 + a2 + a3)) ** 1.5','pow15(pi / (a1+a2+a3))').replace('(4 * y) ** 1.5','pow15(4*y)')
# Ensure FP cancellation guard uses abs UNGROUPED terms as well, not abs of heavily cancelling aggregated co.
s=s.replace('        d = Counter()','        d = Counter(); da=Counter()')
s=s.replace('                d[tuple(key)] += v','                d[tuple(key)] += v;da[tuple(key)] += abs(v)')
s=s.replace('pw[2 * j][0], pw[2 * j][3]))','pw[2 * j][0], pw[2 * j][3],np.array([da[key]for key in d])))')
s=s.replace('co, be, de, ka, c1, k1 = form','co, be, de, ka, c1, k1, absc = form')
s=s.replace('Eb_s, tot_s = Eb[order], tot[order]','Eb_s, tot_s = Eb[order], tot[order]\n    absc_s=absc[order]')
s=s.replace('float(np.abs(co_s) @ ex(grow))','float(absc_s @ ex(grow))*UP')
s=s.replace('float(np.abs(am) @ tot_s)','float((absc_s*ex(-ka_s*x*x)) @ tot_s)')
s=s.replace('    be, Q = mp.mpf(be), mp.mpf(Q)\n    g, m0 = mp.exp(-be * Q * Q), mp.sqrt(mp.pi / be) / 2 * mp.erfc(mp.sqrt(be) * Q)','    g,m0 = exp(-be*Q*Q), sqrt(pi/be)/2*erfc_positive(sqrt(be)*Q)')
s=s.replace('np.array([float(mp.erf(x * sqrt(y) / 2)) for x in z])','erf_positive(z*sqrt(y)/2)')
s=s.replace('cbar ** (1 / 3) * (6 * pi ** 2 * gam) ** (2 / 3)','cubeup(cbar)*cubeup(6*pi**2*gam)**2')
s=s.replace('KF = (9 * pi / 4) ** (1 / 3)','KF = 1.9191582926775128')
# Replace E3 inner 6pt Gauss with explicit monotone bound on small q3 bins.
a=s.index('    G6 = legendre(6)');b=s.index('    q2 = ',a)
s=s[:a]+'''    Sx=S(x)
    require((2*NU*Sx[1:]*Uh(x[:-1])).max()<1-1e-6 and 2*NU*Uh(x[-1])<1-1e-6,'0<s<=1')
    # q3 interval endpoints, monotone envelope s(q)<=1-2 nu S(l) Uh(r).
    xx=np.arange(2*n+1)*h;Sl,Sr=S(xx[:-1]),S(xx[1:]);uu=Uh(xx[1:])
    sb=1-2*NU*Sl*uu+EPS
    jdx=np.arange(1,2*n,dtype=float);zeta=1/(2*jdx+1)
    # positive atanh log-ratio with rigorous omitted-tail upper
    logrr=2*sum(zeta**(2*k+1)/(2*k+1) for k in range(20))+2*zeta**41/(41*(1-zeta*zeta))
    wt=np.zeros(2*n);wt[1:]=sb[1:]*logrr*UP
    pref=lambda y:np.concatenate([[0.],np.cumsum(y)])
    I0=pref(wt);I1r=pref(wt*Sr);I2r=pref(wt*Sr*Sr);I1l=pref(wt*Sl);I2l=pref(wt*Sl*Sl)
    # q3 bin zero: only al=0 first branch; S(q)<=3q/(4 KF), s<=1.
    I2r[1:]+=(3*h/(4*KF))**2/2*UP
    # exact q Uh Gaussian cell integral, positive term differences enlarged for cancellation.
    mom=sum(2*y*i*(ex(-x[:-1]**2/(4*y))-ex(-x[1:]**2/(4*y))+EPS*(ex(-x[:-1]**2/(4*y))+ex(-x[1:]**2/(4*y)))) for i,y in zip(I,a))
    part=lambda F,p,r:F[r]-F[p]
    total=0.
    for i in range(n):
        j=np.arange(i,n);lo,mid,hi=np.maximum(j-i-1,0),j+1,i+j+2
        al=np.minimum(0,Sx[i+1]-Sx[j]);be=Sx[i+1]+Sx[j+1]
        first=al*al*part(I0,lo,mid)+2*al*part(I1r,lo,mid)+part(I2r,lo,mid)
        second=be*be*part(I0,mid,hi)-2*be*part(I1l,mid,hi)+part(I2l,mid,hi)
        # Sum difference error: prefix magnitudes bound each cancellation, |al|<=1, |be|<=2.
        guard=EPS*(1+I0[-1]+I1r[-1]+I2r[-1]+4*I0[-1]+4*I1l[-1]+I2l[-1])
        total+=mom[i]*((first+second+guard)*mom[i:]*np.where(j==i,1,2)).sum()
'''+s[b:]
s=s.replace(" + EPS, parts"," + EPS, parts")
# Remove sample-dependent library accuracy premises, replace with exact range/reduction identity controls.
a=s.index('def functions_ok():');b=s.index("\n\nif __name__",a)
s=s[:a]+'''def functions_ok():
    # Exact rational constants from Machin arctan and exp positive series, ln2 via positive atanh.
    def atan(t,n):
        v=sum((-1)**j*t**(2*j+1)/(2*j+1) for j in range(n));r=t**(2*n+1)/(2*n+1)
        return min(v,v+(-1)**n*r),max(v,v+(-1)**n*r)
    p,q=atan(F(1,5),30);r,t=atan(F(1,239),15);pl,pu=16*p-4*t,16*q-4*r
    pp=F.from_float(pi);assert pp-F(1,10**15)<pl<pu<pp+F(1,10**15)
    z=F(1,3);v=2*sum(z**(2*j+1)/(2*j+1)for j in range(40));u=v+2*z**81/(81*(1-z*z));l=F.from_float(.6931471805599453)
    assert l-F(1,10**16)<v<u<l+F(1,10**16)
    ee=sum(F(1,factorial(j))for j in range(40));eu=ee+F(1,factorial(40))*F(41,40)
    assert F.from_float(E_NUM)-F(1,10**15)<ee<eu<F.from_float(E_NUM)+F(1,10**15)
    k=F.from_float(KF)
    assert (k-F(1,10**14))**3<9*pl/4<9*pu/4<(k+F(1,10**14))**3
    return True
'''+s[b:]
# Add guard on positive grouped errors and underflow floor: clipping exponent below -690 gives absolute error < 3e-300, negligible in all guards.
Path('guarded.py').write_text(s)
