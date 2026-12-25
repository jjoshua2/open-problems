
import json,sys,math
from fractions import Fraction as F
from math import comb,isqrt
from functools import lru_cache
from pathlib import Path
inp=json.load(sys.stdin,parse_float=F) if len(sys.argv)==1 else json.loads(Path(sys.argv[1]).read_text(),parse_float=F)
rows=inp['targets']; aux=inp['auxiliary']
Q=10**24
def fl(x,q=Q):return F(x.numerator*q//x.denominator,q)
def ce(x,q=Q):return -fl(-x,q)
def expneg(x):
    assert x>=0
    if not x:return F(1),F(1)
    m=max(1,math.ceil(x));y=x/m;term=F(1);s=term
    for j in range(1,25):term*=y/j;s+=term
    first=term*y/25
    # geometric upper; succeeding ratios <=1/26
    t=s+first*F(26,25)
    lo=fl(1/t);hi=ce(1/s)
    # exponent by squaring and outward product
    a,b=F(1),F(1); k=m
    while k:
        if k&1:a=fl(a*lo);b=ce(b*hi)
        lo=fl(lo*lo);hi=ce(hi*hi);k//=2
    return a,b
def log_unit_hi(x):
    assert 1<=x<=2
    z=(x-1)/(x+1)
    return 2*sum(z**(2*j+1)/F(2*j+1) for j in range(20))+2*z**41/(41*(1-z*z))
def loghi(x):
    assert x>=1
    k=0
    while x>2:x/=2;k+=1
    return ce(k*log_unit_hi(F(2))+log_unit_hi(x))
def cbrtlo(x,q=10**12):
    assert x>=0
    z=x.numerator*q**3//x.denominator
    lo,hi=0,1<<(1+(z.bit_length()+2)//3)
    while hi-lo>1:
        m=(lo+hi)//2
        if m*m*m<=z:lo=m
        else:hi=m
    return F(lo,q)
def sqlo(x,q=10**12):return F(isqrt(x.numerator*q*q//x.denominator),q)
def shell(n):
    s=k=0
    while n:
        p=min(n,k+1);s+=p*(k+1);n-=p;k+=1
    return s
def last(n):
    k=0
    while (k*(k+1))//2<n:k+=1
    return k
def shifted_half_cap(n):
    if not n:return 1
    m=last(n)
    return 2**m*3**(2*m+2)
@lru_cache(None)
def shifted_species(n,R):
    if not n:return (1,)+(0,)*R
    M=shell(n); cap=M+R
    dp=[{} for _ in range(n+1)];dp[0][0]=1
    # any occupied shell > cap-F(n-1) impossible.
    for e in range(1,cap-shell(n-1)+1):
        for k in range(n-1,-1,-1):
            for t,c in list(dp[k].items()):
                for r in range(1,min(e,n-k)+1):
                    v=t+r*e
                    if v+shell(n-k-r)>cap: continue
                    dp[k+r][v]=dp[k+r].get(v,0)+c*comb(e,r)
    return tuple(dp[n].get(M+r,0) for r in range(R+1))
@lru_cache(None)
def relative_counts(a,b,R):
    x,y=shifted_species(a,R),shifted_species(b,R)
    A=[sum(x[i]*y[r-i] for i in range(r+1)) for r in range(R+1)]
    B=[A[r]-(2*A[r-1] if r else 0)+(A[r-2] if r>=2 else 0) for r in range(R+1)]
    assert all(0<=bb<=aa for aa,bb in zip(A,B)) and B[0]>0
    return tuple(B)
def norm_trace(a,b,start,q,R=40):
    assert 0<q<F(1,2) and R>start
    bs=relative_counts(a,b,R)
    cap=shifted_half_cap(a)*shifted_half_cap(b)
    tail=(2*q)**(R+1-start)*2**start*cap
    # b[r]>=0, summation and tail directed up; quantize after full sum
    return ce(sum(F(bs[r])*q**(r-start) for r in range(start,R+1))+tail)
@lru_cache(None)
def offsets(N,w):
    P=N*(N-1)//2
    return [(F(3,2)*cbrtlo((1-F(j,1000)**2)*w*w*F(P**3,N)),F(j,1000)) for j in range(1,1000)]
def best_grid(N,w,m):
    return max((D+alpha*w*m,alpha) for D,alpha in offsets(N,w))
def row(d):
    N,a,b=d['n'],d['a'],d['b'];w,U=F(d['w']),F(d['u']);A=shell(a)+shell(b)-1
    wins=[]; screened=[]
    for s in range(abs(a-b)+2,N+1,2):
        aa,bb=(N+s)//2,(N-s)//2
        m=shell(aa)+shell(bb)-1; floor,alpha=best_grid(N,w,m)
        gap=floor-(U-w);screened.append((s,alpha,gap))
        if gap>0 and not wins:
            wins.append((s,aa,bb,0,alpha,floor,gap))
    # exact support of minimal-shell angular values for actual N3 2+1 and N6 3+3 only
    angular=None
    if (N,a,b) in [(3,2,1),(6,3,3)]:
        floor,alpha=best_grid(N,w,A+1)
        gap=floor-(U-w)
        if gap>0:angular=(a,b,1,alpha,floor,gap)
    out=[]
    for typ,x in [('spin',wins[0] if wins else None),('relative_angular',angular)]:
        if x is None:continue
        if typ=='spin':s,aa,bb,start,alpha,floor,gap=x
        else:aa,bb,start,alpha,floor,gap=x;s=None
        by=[]
        for z in (2,4,6,8,12,16,24,32,48,64,96):
            beta=F(z)/w
            _,q=expneg(beta*alpha*w)
            if q>=F(1,2):continue
            norm=norm_trace(aa,bb,start,q)
            _,g=expneg(beta*gap)
            v=min(F(1),ce(g*norm))
            _,qw=expneg(F(z))
            total=min(F(1),v+2*qw) if typ!='spin' else v
            by.append(dict(betaomega=z,relative_bound=v,total_bound=total,strict=total<1,tail_R=40))
        out.append(dict(kind=typ,S2_ge=s,alpha=alpha,floor_relative=floor,gap=gap,rows=by))
    return dict(id=d['id'],screened_spin=screened,probabilities=out)

def thermal_energy(d,z):
    N,a,b=d['n'],d['a'],d['b'];w,U,L=F(d['w']),F(d['u']),F(d['l'])
    A=shell(a)+shell(b)-1; floor,alpha=best_grid(N,w,A)
    # canonical relative Gibbs energy from convex log partition secant.
    best=None
    for zp in (1,2,3,4,6,8,12,16,24,32):
        if zp>=z:continue
        _,q=expneg(F(zp)*alpha)
        if q>=F(1,4):continue
        r=40 if N<=10 else 65
        norm=norm_trace(a,b,0,q,r)
        lognorm=loghi(max(F(1),norm))
        b0=F(z)/w;b1=F(zp)/w
        Er=((U-w)*b0-floor*b1+lognorm)/(b0-b1)
        candidate=(Er,zp,alpha,floor,norm,r)
        if best is None or candidate<best:best=candidate
    if best is None:return None
    Er,zp,alpha,floor,norm,r=best
    # y=w*x,c=C/w,er=Erel/w. Relative virial via entropy invariant dilation.
    l=(L-w)/w;u=Er/w
    P=N*(N-1)//2;B=F(P**3,N)/w
    lo0=F(2,3)*l;hi0=u
    lo=max(F(A),lo0);hi=hi0
    def fail(y):
        return (3*y-F(A*A)/y)/2<l or y-F(A*A)/y<0 or (y-F(A*A)/y)**2*y<B
    assert not fail(hi)
    x,t=lo,hi
    for _ in range(60):
        m=(x+t)/2
        if fail(m):x=m
        else:t=m
    lo=max(lo,x)
    for _ in range(100):
        h=u-sqlo(B/hi)/2
        if h>=hi:break
        hi=h
    assert lo<=hi
    local=(lo,hi)
    wlo=whi=None
    for e in aux:
        if e['id'].split('_w')[0]!=d['id'].split('_w')[0]:continue
        wp=F(e['id'].split('_w')[-1]); Lp=F(e['l'])
        # Relative dilation, compare full H' trial with COM ground at wp.
        # Ambiguous aux 1/36 convention use upper ωp in BOTH relative and COM terms.
        for i in range(5,1201):
            s=F(i,200);C=2/s-1/s**2
            Z=(F(3,2)*w*w/s**2+wp*wp*s*s/2-2*w*w/s)/w
            if not Z:continue
            bound=(Lp-wp-C*(Er if C>=0 else L-w))/Z
            if Z>0 and bound>lo:lo=bound;wlo=(e['id'],str(s),str(bound))
            if Z<0 and bound<hi:hi=bound;whi=(e['id'],str(s),str(bound))
    assert lo<=hi
    c0=max(sqlo(B/hi),2*(l-hi));c1=min(2*(u-lo),hi-F(A*A)/hi)
    assert 0<c0<=c1
    # COM oscillator thermal mean E_com/ω = I_com*ω = (1+q)/(1−q).
    qlo,qhi=expneg(F(z));comlo=(1+qlo)/(1-qlo);comhi=(1+qhi)/(1-qhi)
    rad=[fl((lo+comlo)/(N*w),10**10),ce((hi+comhi)/(N*w),10**10)]
    cfrac=[fl(c0/(u+comhi),10**10),ce(c1/(l+comlo),10**10)]
    return dict(id=d['id'],betaomega=z,relative_energy_upper=Er,secant_betaomega=zp,alpha=alpha,relative_trace_floor=floor,norm_trace_upper=norm,tail_R=r,rad2=rad,C=[fl(c0*w,10**10),ce(c1*w,10**10)],C_fraction=cfrac,local_radius2_width=(local[1]-local[0]+comhi-comlo)/(N*w),final_radius2_width=(hi-lo+comhi-comlo)/(N*w),transfer_lo=wlo,transfer_hi=whi,COM_y=[comlo,comhi])

def alternate_count(n,R):
    # Newton elementary symmetric identity for the exact infinite oscillator list;
    # to total exponent M+R only finitely many power sums contribute.
    M=shell(n);cap=M+R;arr=[[0]*(cap+1) for _ in range(n+1)];arr[0][0]=1
    for k in range(1,n+1):
        v=arr[k]
        for j in range(1,k+1):
            sign=1 if j%2 else -1
            prev=arr[k-j]
            for t in range(shell(k-j),cap-j+1):
                c=prev[t]
                if c:
                    for e in range(1,(cap-t)//j+1):v[t+j*e]+=sign*c*e
        for t in range(cap+1):
            assert v[t]%k==0
            v[t]//=k
            assert v[t]>=0
    return tuple(arr[n][M:M+R+1])
# Independent alternate integer polynomial recurrence, recheck every species
# used in positive spin/angular and thermal radius outputs, including large dots.
count_controls=[]
for n in (0,1,2,3,4,5,6,9,20,30):
    R=65 if n>=20 else 40
    x=alternate_count(n,R);y=shifted_species(n,R)
    assert x==y
    count_controls.append(dict(n=n,R=R,terms=len(x),exact_match=True))
prob=[row(d) for d in rows]
# bounded representative radius test: strong/weak confinement and both large matched cells
ids=['harmonic_3_O_2_1_w4','harmonic_6_O_3_3_w100','harmonic_6_O_3_3_w0.01','harmonic_40_O_20_20_w1','harmonic_60_O_30_30_w1']
thermal=[thermal_energy(d,z) for d in rows if d['id'].split('/')[1] in ids for z in (8,16,32,64)]
thermal=[r for r in thermal if r is not None]
# joint population union bounds and strict large-cloud comparison at matched βω
joint=[]
for r in prob:
    if len(r['probabilities'])==2:
        a,b=r['probabilities']
        for z in (8,16,32,64):
            x=next(q for q in a['rows'] if q['betaomega']==z)
            y=next(q for q in b['rows'] if q['betaomega']==z)
            joint.append(dict(id=r['id'],betaomega=z,desired_spin_and_angular_weight_lower=max(F(0),fl(1-x['total_bound']-y['total_bound'],10**10))))
cmp=[]
for z in (8,16,32,64):
    a=next(r for r in thermal if '40_O_20_20' in r['id'] and r['betaomega']==z)
    b=next(r for r in thermal if '60_O_30_30' in r['id'] and r['betaomega']==z)
    cmp.append(dict(betaomega=z,N60_minus_N40_rad2_lower=b['rad2'][0]-a['rad2'][1],strict=b['rad2'][0]>a['rad2'][1]))
assert len(thermal)==19 and len([r for r in prob if r['probabilities']])==6
assert [x['strict'] for x in cmp]==[False,True,True,True]
print(json.dumps(dict(prob=prob,thermal=thermal,joint=joint,large_cloud_comparison=cmp,independent_trace_count_controls=count_controls),default=str,indent=2))
