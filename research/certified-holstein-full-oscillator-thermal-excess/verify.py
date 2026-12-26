#!/usr/bin/env python3
"""Exact rational replay, no oscillator truncation. Input projections from pinned certified predecessor data."""
from fractions import Fraction as Q
import json
R=[
 {
  "id": "Holstein/square_inf_e0.5_w1_g1",
  "raw": "d2d9137ecdf9e813839c8e07e1b8183c47cb1217",
  "n": "1/2",
  "U": "0",
  "w": "1",
  "g": "1",
  "T": "1/4",
  "z": 4,
  "vL": "1/4",
  "vU": "3/4",
  "kU": "65665911/50000000",
  "kL": "251804462717/500000000000",
  "C_old": "-83642486319/1000000000000"
 },
 {
  "id": "Holstein/square_inf_e0.5_w1_g1",
  "raw": "d2d9137ecdf9e813839c8e07e1b8183c47cb1217",
  "n": "1/2",
  "U": "0",
  "w": "1",
  "g": "1",
  "T": "1/2",
  "z": 4,
  "vL": "1/4",
  "vU": "3/4",
  "kU": "65665911/50000000",
  "kL": "24446126753/100000000000",
  "C_old": "-27608281673/250000000000"
 },
 {
  "id": "Holstein/square_inf_e0.5_w1_g1",
  "raw": "d2d9137ecdf9e813839c8e07e1b8183c47cb1217",
  "n": "1/2",
  "U": "0",
  "w": "1",
  "g": "1",
  "T": "1",
  "z": 4,
  "vL": "1/4",
  "vU": "3/4",
  "kU": "65665911/50000000",
  "kL": "67273193/31250000000",
  "C_old": "-18120081559/100000000000"
 },
 {
  "id": "Holstein/square_inf_e0.5_w1_g1",
  "raw": "d2d9137ecdf9e813839c8e07e1b8183c47cb1217",
  "n": "1/2",
  "U": "0",
  "w": "1",
  "g": "1",
  "T": "2",
  "z": 4,
  "vL": "1/4",
  "vU": "3/4",
  "kU": "65665911/50000000",
  "kL": "12640059/500000000000",
  "C_old": "-139645325931/500000000000"
 },
 {
  "id": "Holstein/square_inf_e0.5_w1_g1",
  "raw": "d2d9137ecdf9e813839c8e07e1b8183c47cb1217",
  "n": "1/2",
  "U": "0",
  "w": "1",
  "g": "1",
  "T": "4",
  "z": 4,
  "vL": "29623/100000",
  "vU": "3/4",
  "kU": "943657434029/1000000000000",
  "kL": "0",
  "C_old": "-488845033463/1000000000000"
 },
 {
  "id": "Holstein/square_inf_e0.5_w1_g1",
  "raw": "d2d9137ecdf9e813839c8e07e1b8183c47cb1217",
  "n": "1/2",
  "U": "0",
  "w": "1",
  "g": "1",
  "T": "8",
  "z": 4,
  "vL": "41877/125000",
  "vU": "3/4",
  "kU": "123099438371/250000000000",
  "kL": "0",
  "C_old": "-320093910929/500000000000"
 },
 {
  "id": "Holstein/square_inf_e1_w1_g0.7",
  "raw": "923e294327d820f3c95c7bc5436d0ca5ef5432bf",
  "n": "1",
  "U": "0",
  "w": "1",
  "g": "7/10",
  "T": "1/4",
  "z": 4,
  "vL": "7604684701/125000000000",
  "vU": "1",
  "kU": "81056947/50000000",
  "kL": "98661017719/100000000000",
  "C_old": "-3197/200000"
 },
 {
  "id": "Holstein/square_inf_e1_w1_g0.7",
  "raw": "923e294327d820f3c95c7bc5436d0ca5ef5432bf",
  "n": "1",
  "U": "0",
  "w": "1",
  "g": "7/10",
  "T": "1/2",
  "z": 4,
  "vL": "23935437837/1000000000000",
  "vU": "1",
  "kU": "81056947/50000000",
  "kL": "618843280167/1000000000000",
  "C_old": "-128493301/200000000000"
 },
 {
  "id": "Holstein/square_inf_e1_w1_g0.7",
  "raw": "923e294327d820f3c95c7bc5436d0ca5ef5432bf",
  "n": "1",
  "U": "0",
  "w": "1",
  "g": "7/10",
  "T": "1",
  "z": 4,
  "vL": "51543509/1000000000000",
  "vU": "1",
  "kU": "81056947/50000000",
  "kL": "14358761723/500000000000",
  "C_old": "-1241/250000000000"
 },
 {
  "id": "Holstein/square_inf_e1_w1_g0.7",
  "raw": "923e294327d820f3c95c7bc5436d0ca5ef5432bf",
  "n": "1",
  "U": "0",
  "w": "1",
  "g": "7/10",
  "T": "2",
  "z": 4,
  "vL": "20371/100000",
  "vU": "1",
  "kU": "81056947/50000000",
  "kL": "18105203/8000000000",
  "C_old": "-62190661841/500000000000"
 },
 {
  "id": "Holstein/square_inf_e1_w1_g0.7",
  "raw": "923e294327d820f3c95c7bc5436d0ca5ef5432bf",
  "n": "1",
  "U": "0",
  "w": "1",
  "g": "7/10",
  "T": "4",
  "z": 4,
  "vL": "43867/125000",
  "vU": "1",
  "kU": "81056947/50000000",
  "kL": "4583891/200000000000",
  "C_old": "-186689505863/500000000000"
 },
 {
  "id": "Holstein/square_inf_e1_w1_g0.7",
  "raw": "923e294327d820f3c95c7bc5436d0ca5ef5432bf",
  "n": "1",
  "U": "0",
  "w": "1",
  "g": "7/10",
  "T": "8",
  "z": 4,
  "vL": "106461/250000",
  "vU": "1",
  "kU": "123099438371/125000000000",
  "kL": "0",
  "C_old": "-555112785799/1000000000000"
 },
 {
  "id": "HubbardHolstein/chain_inf_e1_U0.2_w0.25_g0.1",
  "raw": "3dd6eb4774895bd29df0fd5bf330c3fde195405c",
  "n": "1",
  "U": "1/5",
  "w": "1/4",
  "g": "1/10",
  "T": "1/4",
  "z": 2,
  "D_L": "0",
  "D_U": "1/2",
  "base_ceil": "-1746277/1000000",
  "F_U": "-1265619/1000000",
  "C_old": None
 },
 {
  "id": "HubbardHolstein/chain_inf_e1_U0.2_w0.25_g0.1",
  "raw": "3dd6eb4774895bd29df0fd5bf330c3fde195405c",
  "n": "1",
  "U": "1/5",
  "w": "1/4",
  "g": "1/10",
  "T": "1/2",
  "z": 2,
  "D_L": "0",
  "D_U": "1/2",
  "base_ceil": "-1221831/500000",
  "F_U": "-1544387/1000000",
  "C_old": None
 },
 {
  "id": "HubbardHolstein/chain_inf_e1_U0.2_w0.25_g0.1",
  "raw": "3dd6eb4774895bd29df0fd5bf330c3fde195405c",
  "n": "1",
  "U": "1/5",
  "w": "1/4",
  "g": "1/10",
  "T": "1",
  "z": 2,
  "D_L": "17767/500000",
  "D_U": "450637/1000000",
  "base_ceil": "-167147/40000",
  "F_U": "-617229/200000",
  "C_old": "-6369/1000000"
 },
 {
  "id": "HubbardHolstein/chain_inf_e1_U0.2_w0.25_g0.1",
  "raw": "3dd6eb4774895bd29df0fd5bf330c3fde195405c",
  "n": "1",
  "U": "1/5",
  "w": "1/4",
  "g": "1/10",
  "T": "2",
  "z": 2,
  "D_L": "13517/100000",
  "D_U": "89309/250000",
  "base_ceil": "-4169317/500000",
  "F_U": "-1425893/200000",
  "C_old": "-63559/500000"
 },
 {
  "id": "HubbardHolstein/chain_inf_e1_U0.2_w0.25_g0.1",
  "raw": "3dd6eb4774895bd29df0fd5bf330c3fde195405c",
  "n": "1",
  "U": "1/5",
  "w": "1/4",
  "g": "1/10",
  "T": "4",
  "z": 2,
  "D_L": "92933/500000",
  "D_U": "310353/1000000",
  "base_ceil": "-18043233/1000000",
  "F_U": "-670901/40000",
  "C_old": "-120959/500000"
 },
 {
  "id": "HubbardHolstein/chain_inf_e1_U4_w0.25_g0.1",
  "raw": "29c6972c779ddd63eb8bf1ce1fc9fffad20a7f06",
  "n": "1",
  "U": "4",
  "w": "1/4",
  "g": "1/10",
  "T": "1/4",
  "z": 2,
  "D_L": "0",
  "D_U": "6789/31250",
  "base_ceil": "-1601293/1000000",
  "F_U": "-614121/1000000",
  "C_old": None
 },
 {
  "id": "HubbardHolstein/chain_inf_e1_U4_w0.25_g0.1",
  "raw": "29c6972c779ddd63eb8bf1ce1fc9fffad20a7f06",
  "n": "1",
  "U": "4",
  "w": "1/4",
  "g": "1/10",
  "T": "1/2",
  "z": 2,
  "D_L": "0",
  "D_U": "23263/100000",
  "base_ceil": "-534003/250000",
  "F_U": "-101183/100000",
  "C_old": None
 },
 {
  "id": "HubbardHolstein/chain_inf_e1_U4_w0.25_g0.1",
  "raw": "29c6972c779ddd63eb8bf1ce1fc9fffad20a7f06",
  "n": "1",
  "U": "4",
  "w": "1/4",
  "g": "1/10",
  "T": "1",
  "z": 2,
  "D_L": "0",
  "D_U": "14383/62500",
  "base_ceil": "-3646859/1000000",
  "F_U": "-248331/100000",
  "C_old": None
 },
 {
  "id": "HubbardHolstein/chain_inf_e1_U4_w0.25_g0.1",
  "raw": "29c6972c779ddd63eb8bf1ce1fc9fffad20a7f06",
  "n": "1",
  "U": "4",
  "w": "1/4",
  "g": "1/10",
  "T": "2",
  "z": 2,
  "D_L": "33583/1000000",
  "D_U": "238949/1000000",
  "base_ceil": "-3809737/500000",
  "F_U": "-1600529/250000",
  "C_old": "-5623/500000"
 },
 {
  "id": "HubbardHolstein/chain_inf_e1_U4_w0.25_g0.1",
  "raw": "29c6972c779ddd63eb8bf1ce1fc9fffad20a7f06",
  "n": "1",
  "U": "4",
  "w": "1/4",
  "g": "1/10",
  "T": "4",
  "z": 2,
  "D_L": "64403/500000",
  "D_U": "62533/250000",
  "base_ceil": "-4302997/250000",
  "F_U": "-15943471/1000000",
  "C_old": "-153743/1000000"
 },
 {
  "id": "HubbardHolstein/chain_32_A_e32_U0.025_w0.5_g0.353553",
  "raw": "f4969297cf9fc5524e0f0d0e4294e9bb8e71930e",
  "n": "1",
  "U": "1/40",
  "w": "1/2",
  "g": "353553390593/1000000000000",
  "T": "1/4",
  "z": 2,
  "D_L": "0",
  "D_U": "1/2",
  "base_ceil": "-2024321/1000000",
  "F_U": "-717187/500000",
  "C_old": None
 },
 {
  "id": "HubbardHolstein/chain_32_A_e32_U0.025_w0.5_g0.353553",
  "raw": "f4969297cf9fc5524e0f0d0e4294e9bb8e71930e",
  "n": "1",
  "U": "1/40",
  "w": "1/2",
  "g": "353553390593/1000000000000",
  "T": "1/2",
  "z": 2,
  "D_L": "0",
  "D_U": "1/2",
  "base_ceil": "-2519491/1000000",
  "F_U": "-336757/200000",
  "C_old": None
 },
 {
  "id": "HubbardHolstein/chain_32_A_e32_U0.025_w0.5_g0.353553",
  "raw": "f4969297cf9fc5524e0f0d0e4294e9bb8e71930e",
  "n": "1",
  "U": "1/40",
  "w": "1/2",
  "g": "353553390593/1000000000000",
  "T": "1",
  "z": 2,
  "D_L": "32003/1000000",
  "D_U": "1/2",
  "base_ceil": "-48093/12500",
  "F_U": "-169979/62500",
  "C_old": "-9223/1000000"
 },
 {
  "id": "HubbardHolstein/chain_32_A_e32_U0.025_w0.5_g0.353553",
  "raw": "f4969297cf9fc5524e0f0d0e4294e9bb8e71930e",
  "n": "1",
  "U": "1/40",
  "w": "1/2",
  "g": "353553390593/1000000000000",
  "T": "2",
  "z": 2,
  "D_L": "95691/1000000",
  "D_U": "215133/500000",
  "base_ceil": "-7191837/1000000",
  "F_U": "-5916591/1000000",
  "C_old": "-65951/500000"
 },
 {
  "id": "HubbardHolstein/chain_32_A_e32_U0.025_w0.5_g0.353553",
  "raw": "f4969297cf9fc5524e0f0d0e4294e9bb8e71930e",
  "n": "1",
  "U": "1/40",
  "w": "1/2",
  "g": "353553390593/1000000000000",
  "T": "4",
  "z": 2,
  "D_L": "42257/250000",
  "D_U": "345613/1000000",
  "base_ceil": "-7632289/500000",
  "F_U": "-13989291/1000000",
  "C_old": "-95301/250000"
 }
]
S=10**44
def down(x,s=S): return Q((x*s)//1,s)
def up(x,s=S): return -down(-x,s)
def ck(x): 
    if not x: raise ArithmeticError("certificate check failed")
class I:
    def __init__(self,a=0,b=None):
        if isinstance(a,I): self.l,self.u=a.l,a.u
        else: self.l=down(Q(a)); self.u=up(Q(a if b is None else b))
    def __add__(self,b):
        b=I(b);return I(self.l+b.l,self.u+b.u)
    __radd__=__add__
    def __neg__(self): return I(-self.u,-self.l)
    def __sub__(self,b):return self+-I(b)
    def __rsub__(self,b):return I(b)+-self
    def __mul__(self,b):
        b=I(b);p=[x*y for x in (self.l,self.u) for y in (b.l,b.u)];return I(min(p),max(p))
    __rmul__=__mul__
    def __truediv__(self,b):
        b=I(b);ck(b.l>0);return self*I(1/b.u,1/b.l)
    def __rtruediv__(self,b): return I(b)/self
def positive_exp(x):
    # exact Taylor with geometric tail; range reduction and outward squaring.
    x=Q(x);ck(0<=x<=80);y=x/128
    a=Q(1);s=a
    for j in range(1,51): a*=y/j;s+=a
    err=(a*y/51)/(1-y/52)
    z=I(s,s+err)
    for j in range(7): z=z*z
    return z
def negexp(x):
    x=Q(x);ck(x>=0)
    if x>80: return I(0,Q(1,2**80))
    return 1/positive_exp(x)
def exp(x):
    x=Q(x)
    return positive_exp(x) if x>=0 else negexp(-x)
def sinh(x):return (exp(x)-exp(-x))/2
def atan(x,n):
    a=sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n))
    b=a+(-1)**n*x**(2*n+1)/(2*n+1)
    return I(min(a,b),max(a,b))
pi=16*atan(Q(1,5),15)-4*atan(Q(1,239),5)
ck(pi.l>Q('3.14159') and pi.u<Q('3.14160'))
# Chain TDL maximum positive kinetic per site at balanced half filling, finite AP32
# closed shell has Kmax/site=4/(32 sin(pi/32)). Rational sine bounds from x-x^3/6 <= sin x <= x.
ck(Q(127,100)<4/pi.u and 4/pi.l<Q(128,100))
x=I(pi.l/32,pi.u/32)
slo=x.l-x.u**3/6;shi=x.u
ck(Q(127,100)<Q(1,8)/shi and Q(1,8)/slo<Q(128,100))
def f(a,r):return Q(r[a])
def jel(v,k,w,g,b):
    r=k/v;ck(r>w)
    return (2*g*v/(1-negexp(b*w)) * ((1-negexp((r+w)*b/2))/(r+w)+negexp(b*w)*(1-negexp((r-w)*b/2))/(r-w))).l
# Negative controls: K_j changes sign; pointwise positivity is FALSE.
# A static positive spectral weight (all nonzero frequencies zero) has no Y suppression.
def K(w,nu): return (w*w-nu*nu)/(w*w+nu*nu)**2
ck(K(Q(1),Q(2))<0 and K(Q(1),Q(0))>0)
for w in (Q(1,4),Q(1),Q(7,2)):
    # Rational toy spacing 1; all partial sums rise then fall.
    partial=K(w,Q(0))
    for j in range(1,41):
        previous=partial;partial+=2*K(w,Q(j))
        ck((partial>=previous)==(j<=w))
    # Finite Abel identity (spectral sequence decreasing; include nonzero zero mode).
    a=[1/(1+Q(j*j)) for j in range(41)];s=[K(w,Q(0))]
    for j in range(1,41):s.append(s[-1]+2*K(w,Q(j)))
    lhs=K(w,Q(0))*a[0]+sum(2*K(w,Q(j))*a[j] for j in range(1,41))
    rhs=sum(s[j]*(a[j]-a[j+1]) for j in range(40))+s[-1]*a[-1]
    ck(lhs==rhs and lhs>0)
out=[]
for r in R:
    n,w,g,T=map(Q,[r['n'],r['w'],r['g'],r['T']]); b=1/T; z=r['z']
    if z==2:
        kL=max(Q(0),f('base_ceil',r)-Q(1,10**6)+Q(127,100)-f('F_U',r))
        kU=Q(128,100)
        vL=max(2*f('D_L',r),kL*kL/(4*z));vU=2*f('D_U',r)
    else:
        kL,kU,vL,vU=map(Q,[r['kL'],r['kU'],r['vL'],r['vU']])
    ck(0<vL<=vU<=1 and 0<=kL<=kU)
    old=-Q(r['C_old']) if r['C_old'] is not None else Q(0)
    c=max(old,jel(vL,kU,w,g,b))
    # Two certified static susceptibility lower bounds, no equality assumption.
    chiC=(I(c)/g * sinh(b*w/2)/((exp(b*w/2)+exp(-b*w/2))/2)).l
    rate=kU/vL
    chiJ=(2*vL*(1-negexp(rate*b/2))/rate).l
    chiL=max(chiC,chiJ)
    # Abel summation over even Matsubara frequencies: S_inf=b^2/(4 sinh^2(bw/2)).
    sh=sinh(b*w/2)
    excessL=(I(g*g*b*chiL/4)/(sh*sh)).l
    excessU=g*g*vU/(w*w)
    # Free Bose occupation and uniform static displacement, for bare phonon count.
    nB=1/(exp(b*w)-1)
    centeredL=nB.l+excessL;centeredU=nB.u+excessU
    # X variance enhancement directly from included zero mode; Y variance reduction
    # via spectral f-sum and local current second moment w/ Jensen 1/(Delta+nu)^2.
    xGain=4*g*g*chiL/(b*w*w)
    nu=2*pi/b
    yGain=Q(0)
    if kL>0:
        # thermal spectral mass 2*k, normalized mean Delta <= 4*z/k.
        G1=(2*kL/((I(4*z/kL)+nu)*(I(4*z/kL)+nu))).l
        den=I(w*w)+nu*nu
        yGain=(I(8*g*g/b)*nu*nu*G1/(den*den)).l
    # safe 15-decimal outward transfer, strict check not dependent on floated display.
    d=10**15
    row=dict(id=r['id'],raw=r['raw'],T=str(T),n=str(n),U=r['U'],g=str(g),w=str(w),kL=str(down(kL,d)),kU=str(kU),variance_lower=str(down(vL,d)),variance_upper=str(vU),old_C_upper=r['C_old'],C_upper=str(-down(c,d)),C_rescued=r['C_old'] is None,chi_lower=str(down(chiL,d)),excess_lower=str(down(excessL,d)),excess_upper=str(up(excessU,d)),nB_lower=str(down(nB.l,d)),nB_upper=str(up(nB.u,d)),centered_occupation_lower=str(down(centeredL,d)),centered_occupation_upper=str(up(centeredU,d)),bare_occupation_lower=str(down(centeredL+(g*n/w)**2,d)),bare_occupation_upper=str(up(centeredU+(g*n/w)**2,d)),X_variance_enhancement_lower=str(down(xGain,d)),Y_variance_suppression_lower=str(down(yGain,d)))
    ck(Q(row['excess_lower'])>0 and Q(row['C_upper'])<0 and excessL<=excessU and Q(row['X_variance_enhancement_lower'])>0)
    out.append(row)
ck(len(out)==27 and sum(x['C_rescued'] for x in out)==7)
print(json.dumps(out,sort_keys=True,indent=1))
