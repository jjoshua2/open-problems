from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json
P=Path('qmbl_heg_charge_constraints')
def at(q,k):
    s=sum((-1)**i*q**(2*i+1)/(2*i+1)for i in range(k));z=s+(-1)**k*q**(2*k+1)/(2*k+1);return min(s,z),max(s,z)
a,b=at(F(1,5),32);c,d=at(F(1,239),16);pl,ph=16*a-4*d,16*b-4*c
def up(x,S=10**12):return F(-((-x.numerator*S)//x.denominator),S)
def su(x,S=10**14):
    assert x>=0;n=isqrt(x.numerator*S*S//x.denominator);return F(n if F(n*n,S*S)==x else n+1,S)
def sl(x,S=10**14):assert x>=0;return F(isqrt(x.numerator*S*S//x.denominator),S)
def cb(x,S=10**16):
    l,h=0,1
    while F(h,S)**3<=x:h*=2
    while h-l>1:
        m=(l+h)//2
        if F(m,S)**3<=x:l=m
        else:h=m
    return F(l,S),F(h,S)
k3lo=cb(9*pl/4)[0];k3hi=cb(9*ph/4)[1]
Tlo=3*k3lo*k3lo/10;Thi=3*k3hi*k3hi/10;Xlo=3*k3lo/(4*ph)
U1=F(61619,100000);L1=F(10023,20000)
def e3(r):
    hf=Thi-r*Xlo;tr=r*U1+(1-r)*Tlo if r>=1 else U1+F(9,10)*(1-r);U=min(hf,tr)
    e=U+F(9,10)*r-Tlo
    if r<1:e=min(e,(U-r*L1)/(1-r)-Tlo)
    assert e>=0
    return e
C2=F(8749,7875);X2=4*sl(F(2))/(3*ph)
assert C2>X2
def e2(r):return r*(C2-X2)
# Shared universal bound lambda0=d/(2 kF²), c=kF²/d.
def params(dim,r):
    if dim==3:
        return k3lo,k3hi,k3lo*k3lo/3,e3(r),F(3,2)/k3lo**2
    return sl(F(2)),su(F(2)),F(1),e2(r),F(1,2)
def lambda_q(dim,klo,khi,kap,lam):
    s2=kap*kap/(khi*khi)
    if dim==2:
        if s2<=4:return lam
        return lam*(1-sl(1-4/s2))
    # exact rational upper Riemann rectangle height on each t bin; t(1−t) concave.
    Q=128;g=F(0)
    for j in range(Q):
        a,b=F(j,Q),F(j+1,Q);p=min(a*(1-a),b*(1-b))
        g+=su(max(F(0),1-s2*p))/Q
    return min(lam,lam*g)
def caps(dim,r,k):
    klo,khi,c,e,lam=params(dim,r);u=min(F(1),su(e/c))
    if dim==3:
        s=k/klo;rank=F(1)if s>=2 else 3*s/4-s**3/16
    else:rank=min(F(1),2*k/(pl*klo))
    diag=2*u;cross=rank*u
    if k>2*khi:
        diag=u
        high=k*k/8-khi*khi/2
        if high>0:diag=min(diag,2*su(e/high))
        gap=k*(k-2*khi)/2;cross=min(cross,rank*e/gap)
    old=min(F(1),(diag+2*su(cross))**2)
    ll=lambda_q(dim,klo,khi,k,lam)
    B=min(old,(diag+2*su(min(cross,ll*e)))**2)
    return up(old),up(B),up(ll)
old=json.load(open(P/'results.json'));previous={(F(x['rs']),F(x['kappa'])):x for x in old['rows']}
Rs=list(map(F,['.01','.05','.1','.2','.3','.5','.75','1','1.5','2','5','20','50']))
Ks=list(map(F,['.1','.25','.5','1','1.5','2','2.5','3','4','4.4','5','6','8','10']))
R=[]
for dim in (3,2):
    for r in Rs:
        for k in Ks:
            o,b,ll=caps(dim,r,k)
            pc=F(previous[r,k]['best'])if dim==3 else min(o,up(e2(r)/(r*2*(1/k-F(27,25)*F(18,35)))) if 1/k>F(27,25)*F(18,35) else F(1))
            R.append(dict(dim=dim,rs=str(r),kappa=str(k),oldkin=str(o),prior_charge=str(pc),single=str(b),joint=str(b),charge=str(min(pc,b)),lambda_upper=str(ll)))
            if r in (F('.01'),F('.1'),F(1),F(50)) and k in (F(1),F('4.4')):
                print(dim,'r',r,'k',k,'old',float(pc),'new',float(min(pc,b)),'spin/joint',float(b))
U=[]
for d in (3,2):
    for r in map(F,['.0001','.001','.01','.05','.1','.2','.5','1','2','50']):
        _,_,c,e,lam=params(d,r);u=min(F(1),su(e/c))
        oldB=min(F(1),(2*u+2*su(u))**2)
        if d==3:oldB=F(next(a['all_q_B_upper']for a in old['uniform']if F(a['rs'])==r))
        # lambda*c≤1/2 exactly with valid common lower kF in 3D, exact in 2D.
        assert lam*c==F(1,2)
        B=min(oldB,(2+su(F(2)))**2*e/c)
        U.append(dict(dim=d,rs=str(r),old=str(up(oldB)),new=str(up(B))))
        print('uniform',d,r,float(up(oldB)),float(up(B)))
# Exact analytic high density bounds: inherited 3D dimensionless e/c < .12r/(1-r).
assert (Thi-Xlo-L1)/(k3lo*k3lo/3)<F(3,25)
assert (2+su(F(2)))**2*F(3,25)<F(7,5)
assert (2+su(F(2)))**2*(C2-X2)<6
for d in (2,3):
    rows=[a for a in R if a['dim']==d];print('TDL dim',d,'single kinetic strict',sum(F(a['single'])<F(a['oldkin'])for a in rows),'charge strict',sum(F(a['charge'])<F(a['prior_charge']) for a in rows))
print('exact uniform high density B,J<=1.4r/(1-r) in3D, <=6r in2D; arbitrary spin per component; joint balanced only.')
import sys
if '--json'in sys.argv:
 import gzip,base64,hashlib
 data=(json.dumps(dict(rows=R,uniform=U),separators=(',',':'))+'\n').encode();z=gzip.compress(data,mtime=0)
 print('RESULTGZIP',hashlib.sha256(z).hexdigest(),base64.b64encode(z).decode())
