from fractions import Fraction as F
from itertools import product
from math import comb,isqrt,factorial
from functools import lru_cache
import json
PI=F('3.141592653589793238462643383279'); PU=PI+F(1,10**30)
def atan(x,n):
    s=sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n));t=s+(-1)**n*x**(2*n+1)/(2*n+1)
    return min(s,t),max(s,t)
a,b=atan(F(1,2),60);c,e=atan(F(1,3),60);assert PI<4*(a+c)<=4*(b+e)<PU
def cuberoot_hi(q,S=10**12):
    target=q.numerator*S**3//q.denominator
    l,h=0,1
    while h**3<=target:h*=2
    while h-l>1:
        m=(l+h)//2
        if m**3<=target:l=m
        else:h=m
    return F(h,S)
def exp_hi(x,N=48):
    assert x>=0 and x<N+2
    s=term=F(1)
    for j in range(1,N+1):term*=x/j;s+=term
    return s+term*x/(N+1)/(1-x/(N+2))
def up(x,S=10**12):return F(-((-x.numerator*S)//x.denominator),S)
def cap(x):return min(F(1),up(x))
def cos_hi(x): # 12 degree-pairs, last sign positive; remainder alternating decreasing.
    assert 0<=x<=PU
    return sum((-1)**j*x**(2*j)/factorial(2*j) for j in range(13))
for la,sl,inj2 in [('0.49','.998',F(1,4)),('.43','.95',F(3,16)),('.35','.79',F(1,8))]:
    la,sl=F(la),F(sl)
    assert la*la<inj2 and 2*la*PI<PI
    assert (1-cos_hi(2*la*PI))/2>sl
def gaussC(sig):
    rt=F(isqrt(PI.numerator*10**30//PI.denominator),10**15)
    assert rt*rt<PI 
    return 1/(2*sig*rt)+3*sig*sig/2
@lru_cache(None)
def proof(lat,N,lam,s,m,sig):
    mult={'sc':1,'bcc':2,'fcc':4}[lat]
    # Norm and mode mask independent lattice coordinates.
    pp=lambda k:F(comb(2*m,m+k),4**m) if abs(k)<=m else F(0)
    bb=lambda k:pp(k)/2-(pp(k-1)+pp(k+1))/4
    norm=pp(0)**3-3*bb(0)*pp(0)**2/s
    assert norm>0
    mu=N*mult*norm
    maxj=3*(m+1)**2
    q2unit=cuberoot_hi(36*PU**4/(N*mult)**2)
    gj={};g=F(0);count=0
    # Gaussian upper bounds round outward first to avoid huge rational coefficients.
    for j in range(1,maxj+1):
        x=q2unit*j
        gj[j]=up(2*x*exp_hi(sig*sig*x)/3)
    for x,y,z in product(range(-m-1,m+2),repeat=3):
        j=x*x+y*y+z*z
        if j==0 or (lat=='bcc' and (x+y+z)%2) or (lat=='fcc' and ((x-y)%2 or (x-z)%2)):continue
        A=pp(x)*pp(y)*pp(z)-(bb(x)*pp(y)*pp(z)+pp(x)*bb(y)*pp(z)+pp(x)*pp(y)*bb(z))/s
        if not A:continue
        g=max(g,A*A/norm**2*gj[j]);count+=1
    C=up(gaussC(sig));g=up(g)
    return mu,g,C,count
from pathlib import Path
D=json.loads(Path('proposal.json').read_text())
out=[]
for r in D['selected']:
    N,lat,lam,s,c=r['N'],r['lat'],F(r['lam']),F(r['s']),F(r['c'])
    mult={'sc':1,'bcc':2,'fcc':4}[lat]
    count_mean_lo=lam**3*4*PI*N*mult/3
    count_mean_hi=lam**3*4*PU*N*mult/3
    k=count_mean_lo//20;assert k==count_mean_hi//20
    trials=[]
    for name,K in (('void_proposal',0),('low_proposal',k)):
        m,sg=r[name];sig=F(sg);assert sig>0
        mu,g,C,nn=proof(lat,N,lam,s,m,sig)
        v=up(g*(C-c));assert v>=0
        z=F(1) if mu<=K else cap(v/(v+(1-F(K)/mu)**2))
        simp=cap((N-count_mean_lo)/(N-K))
        trials.append(dict(k=int(K),m=m,sig=str(sig),mean_smooth=str(mu),gamma=str(g),C=str(C),variance_rel=str(v),cap=str(z),deterministic_cap=str(simp),strict=z<(N-count_mean_hi)/(N-K),active_modes=nn))
    out.append(dict(id=r['id'],lat=lat,N=N,R_over_L=str(lam),s=str(s),count_mean_lower=str(count_mean_lo),count_mean_upper=str(count_mean_hi),trials=trials))
expected=json.loads(Path('rows1.json').read_text())+json.loads(Path('rows2.json').read_text())
assert out==expected and D['no']==json.loads(Path('nontransfers.json').read_text())
print('all179 rows and11 rectangular nontransfers PASS; strict void',sum(r['trials'][0]['strict'] for r in out),'strict nonzero low',sum(r['trials'][1]['strict'] and r['trials'][1]['k']>0 for r in out))
