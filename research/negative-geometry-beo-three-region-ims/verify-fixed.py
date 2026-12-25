import json,sys,math,hashlib
from pathlib import Path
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

D=json.load(sys.stdin) if len(sys.argv)==1 else json.loads(Path(sys.argv[1]).read_text())
def tail(k,r,Z):
    poly=sum(F(math.factorial(k),math.factorial(k-j)*(2*Z)**(j+1))*r**(k-j) for j in range(k+1))
    lo,hi=expneg(2*Z*r)
    return lo*poly,hi*poly
def integr(k,a,b,Z):
    x,y=tail(k,a,Z),tail(k,b,Z)
    return max(F(0),x[0]-y[1]),x[1]-y[0]
def core(Z,a,b):
    d=a-b;assert 0<b<a
    J2,J3,J4=(integr(k,b,a,Z) for k in (2,3,4))
    total=F(1,4*Z**3)
    normlo=total-tail(2,b,Z)[1]+(a*a*J2[0]-2*a*J3[1]+J4[0])/d**2
    assert normlo>0
    excess=J2[1]/(2*d*d*normlo);frac=normlo/total
    assert frac>0 and frac<=1
    rep=F(5*Z,8)/frac**2
    return -Z*Z+2*excess+rep,dict(norm_fraction_lower=frac,eps=excess,direct_upper=rep)
def valence(Z,a,b,k,m):
    r=s.symbols('r',positive=True)
    f=(r-a)*(b-r)**k;pol=s.Poly(s.expand(r*r*f*f),r)
    def integrate(P):return F(s.integrate(s.expand(P),(r,a,b)))
    norm=integrate(r*r*f*f)
    T=integrate(r*r*s.diff(f,r)**2)/(2*norm)
    ang=integrate(f*f)/norm
    V=-(Z-2)*integrate(r*f*f)/norm
    inner=s.integrate(pol.as_expr(),r);inner-=inner.subs(r,a)
    J=2*integrate(s.cancel(pol.as_expr()*inner/r))/norm**2
    assert norm>0 and T>=0 and ang>=0 and J>0
    p=max(0,m-2)
    energy=m*(T+V)+p*ang+F(m*(m-1),2)*J
    return energy,dict(norm=norm,kinetic_s=T,angular_p=ang,effective_nuclear=V,monopole_pair=J)
def trial(R):
    if R==F('9.015'):ao,bo,vo,ko=F('.65'),F('.53625'),F('4.35'),4;ab,bb,vb,kb=F('1.4'),F('1.19'),F('4.5'),2
    elif R==F('8.515'):ao,bo,vo,ko=F('.65'),F('.53625'),F('4.15'),4;ab,bb,vb,kb=F('1.3'),F('1.105'),F('4.2'),2
    else:raise AssertionError(R)
    assert vo+vb<R and 0<bo<ao<vo and 0<bb<ab<vb
    oc,ocr=core(8,ao,bo);bc,bcr=core(4,ab,bb)
    ov,ovr=valence(8,ao,vo,ko,5);bv,bvr=valence(4,ab,vb,kb,2)
    # O7 Be4 compact centers, Be spherical exactly neutral; all cross terms cancel.
    # A single distant diffuse down-spin electron has all additional costs ->0.
    U=up(oc+bc+ov+bv)
    return U,dict(O=dict(a=ao,b=bo,outer=vo,k=ko,core=ocr,valence=ovr,energy_upper=oc+ov),Be=dict(a=ab,b=bb,outer=vb,k=kb,core=bcr,valence=bvr,energy_upper=bc+bv),active_spins=[7,4],diffuse_spins=[0,1])
def shell(Z,n):
    e=F(0);k=1
    while n:
        c=min(n,k*k);e-=F(c*Z*Z,2*k*k);n-=c;k+=1
    return e
def sector_bounds(R,za,zb,nu,nd,ra,rb,ina,inb,U):
    assert 0<ina<ra and 0<inb<rb and ra+rb<=R
    # smooth sine/cosine IMS partition, pi <= 22/7 upper
    epsilon=F(22,7)**2/(8*min(ra-ina,rb-inb)**2)
    outside=max(za/ina+zb/(R-ina),zb/inb+za/(R-inb))
    N=nu+nd
    arr=[];minA=[None]*(N+1);minB=[None]*(N+1)
    for au in range(nu+1):
      for ad in range(nd+1):
       for bu in range(nu-au+1):
        for bd in range(nd-ad+1):
         A=au+ad;B=bu+bd;O=N-A-B
         H=shell(za,au)+shell(za,ad)+shell(zb,bu)+shell(zb,bd)
         E=H+F(A*(A-1),4)/ra+F(B*(B-1),4)/rb+F(A*B)/(R+ra+rb)-A*zb/(R-ra)-B*za/(R-rb)-O*outside+za*zb/R-N*epsilon
         arr.append((au,ad,bu,bd,E))
         if minA[A] is None or E<minA[A]:minA[A]=E
         if minB[B] is None or E<minB[B]:minB[B]=E
    assert all(x is not None for x in minA+minB)
    base=min(minA);assert base==min(minB)<=U
    def physical(m):
        probs=[]
        for k in range(1,N+1):
            b=min(m[:k])
            low=F(0) if b<=base else max(F(0),dn((b-U)/(b-base)))
            probs.append(dict(at_least=k,bad_floor=b,prob_lower=low))
        # affine lower envelopes from exact finite sector floors; choose best slope.
        candidates=[F(0)]
        for i in range(N+1):
         for j in range(i+1,N+1):
            s0=(m[i]-m[j])/(j-i)
            if s0>0:
                b=min(x+s0*j for j,x in enumerate(m))
                candidates.append((b-U)/s0)
        expect=max(F(0),dn(max(candidates)))
        return dict(count_floor=m,probabilities=probs,mean_count_lower=expect)
    return dict(ra=ra,rb=rb,innerA=ina,innerB=inb,IMS_error_per_electron=epsilon,outside_potential_cap=outside,all_sector_floor=base,sector_count=len(arr),A=physical(minA),B=physical(minB))
# raw source coverage, actual axial BeO geometry and spin exact; other sources used for negative screens only.
for src in D['sources']:
    raw=src['raw'].encode()
    assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==src['sha']==src['live']
    j=json.loads(raw,parse_float=F);assert j['instance_id']==src['id']
results=[]
for rr in ('9.015','8.515'):
    R=F(rr);src=next(x for x in D['sources'] if x['id']==f'Molecule/BeO-R{rr}_q0_s2_none')
    j=json.loads(src['raw'],parse_float=F);p=j['params']
    assert p['N_up']==7 and p['N_dn']==5 and p['basis']=='none' and p['charge']==0
    assert p['geometry']==[{'el':'Be','r':[0,0,0]},{'el':'O','r':[0,0,R]}]
    U,urec=trial(R)
    records=[]
    # selected support fractions from bounded pre-screen, broad and small O sphere.
    for fa,fb,ia,ib in [('0.55','0.45','0.60','0.50'),('0.35','0.30','0.60','0.40'),('0.325','0.30','0.60','0.40')]:
        ra=R*F(fa);rb=R*F(fb);ina=ra*F(ia);inb=rb*F(ib)
        rec=sector_bounds(R,8,4,7,5,ra,rb,ina,inb,U)
        records.append(rec)
    results.append(dict(id=src['id'],U=U,trial=urec,regions=records))
print(json.dumps(results,default=str,indent=2))
