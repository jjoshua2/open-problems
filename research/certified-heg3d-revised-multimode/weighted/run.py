import os
os.environ["OPENBLAS_NUM_THREADS"]="2"
os.environ["OMP_NUM_THREADS"]="2"
from itertools import product
from collections import Counter
from math import isqrt
import itertools as it
"""Independent outward interval evaluation for rational witness.
All transcendental exp(-x) values enclosed by explicit Taylor series; no libm exp.
Basic IEEE arithmetic directed via nextafter, positive dot products use gamma bound.
"""
import numpy as np, gzip,json,sys, math
from fractions import Fraction as Q
np.seterr(all="ignore")
U=2.0**-52  # conservative per-operation bound, twice round-to-nearest u
DN=lambda x:np.nextafter(x,-np.inf)
UP=lambda x:np.nextafter(x,np.inf)
class V:
    def __init__(self,l,h=None):
        self.l=np.asarray(l,dtype=np.float64);self.h=np.asarray(l if h is None else h,dtype=np.float64)
    def __add__(self,b):
        b=cast(b); return V(DN(self.l+b.l),UP(self.h+b.h))
    __radd__=__add__
    def __neg__(self):return V(-self.h,-self.l)
    def __sub__(self,b):return self+(-cast(b))
    def __rsub__(self,b):return cast(b)+(-self)
    def __mul__(self,b):
        b=cast(b);a=self
        if np.all(a.l>=0) and np.all(b.l>=0):return V(DN(a.l*b.l),UP(a.h*b.h))
        v=(a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h)
        return V(DN(np.minimum(np.minimum(v[0],v[1]),np.minimum(v[2],v[3]))),UP(np.maximum(np.maximum(v[0],v[1]),np.maximum(v[2],v[3]))))
    __rmul__=__mul__
    def __truediv__(self,b):
        b=cast(b);assert np.all(b.l>0)
        return self*V(DN(1/b.h),UP(1/b.l))
    def __rtruediv__(self,b):return cast(b)/self
    def __getitem__(self,k):return V(self.l[k],self.h[k])
    @property
    def T(self):return V(self.l.T,self.h.T)
    def clip0(self):return V(np.maximum(self.l,0),np.maximum(self.h,0))
    def abs(self):return V(np.maximum(0,np.maximum(self.l,-self.h)),np.maximum(abs(self.l),abs(self.h)))
    def sum(self,axis=None):
        n=self.l.size if axis is None else self.l.shape[axis]
        g=gamma(n+4)
        # accumulation error on each endpoint bounded by gamma sum abs terms.
        lo=np.sum(self.l,axis=axis);hi=np.sum(self.h,axis=axis)
        al=UP(np.sum(abs(self.l),axis=axis)/DN(1-g));ah=UP(np.sum(abs(self.h),axis=axis)/DN(1-g))
        return V(DN(DN(lo-UP(g*al))-2.0**-900),UP(UP(hi+UP(g*ah))+2.0**-900))
    def max_upper(self):return float(np.max(self.h))
def gamma(n):return UP(n*U/(1-n*U))
def cast(x):
    if isinstance(x,V):return x
    if isinstance(x,(str,Q)):
        q=Q(x);v=float(q)
        return V(v if Q.from_float(v)<=q else DN(v),v if Q.from_float(v)>=q else UP(v))
    return V(x)
def sqrt(x):
    x=cast(x).clip0()
    # IEEE sqrt followed by outward neighbor; verify bracketing of squares.
    a=np.maximum(0,DN(np.sqrt(x.l)));b=UP(np.sqrt(x.h))
    # two extra ulps ensure outward-product verification.
    a=np.maximum(0,DN(a));b=UP(b)
    assert np.all(UP(a*a)<=x.l+np.nextafter(0.,1.))
    assert np.all((np.maximum(0,DN(b*b))>=x.h) | (x.h<=np.finfo(float).tiny))
    return V(a,b)
def sq(x):return x*x
def divq(x,n):return x/cast(Q(n))
def posdot(a,b):
    a=a.clip0();b=b.clip0();n=a.l.shape[-1]
    g=gamma(4*n+20)
    # Dot and matrix product of nonnegative terms; no overflow/underflow at these scales.
    lo=np.matmul(a.l,b.l);hi=np.matmul(a.h,b.h)
    return V(np.maximum(0,DN(DN(lo/UP(1+g))-2.0**-900)),UP(UP(hi/DN(1-g))+2.0**-900))
def concat(vals,axis=0):return V(np.concatenate([x.l for x in vals],axis),np.concatenate([x.h for x in vals],axis))
def stack(vals,axis=0):return V(np.stack([x.l for x in vals],axis),np.stack([x.h for x in vals],axis))
def cumsum_pos(x):
    x=x.clip0();n=x.l.size;g=gamma(n+4)
    return V(np.maximum(0,DN(DN(np.cumsum(x.l)/UP(1+g))-2.0**-900)),UP(UP(np.cumsum(x.h)/DN(1-g))+2.0**-900))
def expneg(x):
    # 0<=x<64; y=x/64<=1. Alternating exp series through degrees16/17 plus exact sign.
    y=(x/1024).clip0();assert np.max(y.h)<1
    term=V(1.);acc=V(1.)
    for j in range(1,17):
        term=term*y/j
        acc=acc+term if j%2==0 else acc-term
    nxt=term*y/17
    out=V((acc-nxt).l,acc.h).clip0()
    for i in range(10):out=out*out
    return out

def norm(p):return sum(x*x for x in p)
class I:
    def __init__(self,l,h=None):
        self.l,self.h=Q(l),Q(l if h is None else h); assert self.l<=self.h
    def __add__(self,b):b=rcast(b);return I(self.l+b.l,self.h+b.h)
    __radd__=__add__
    def __neg__(self):return I(-self.h,-self.l)
    def __sub__(self,b):return self+(-rcast(b))
    def __rsub__(self,b):return rcast(b)+(-self)
    def __mul__(self,b):
        b=rcast(b);v=[self.l*b.l,self.l*b.h,self.h*b.l,self.h*b.h];return I(min(v),max(v))
    __rmul__=__mul__
    def __truediv__(self,b):
        b=rcast(b);assert b.l*b.h>0;return self*I(1/b.h,1/b.l)
    def __rtruediv__(self,b):return rcast(b)/self
def rcast(b):return b if isinstance(b,I) else I(b)
def atan(n,m):
    a=sum(((-1)**i*Q(1,n**(2*i+1)*(2*i+1)) for i in range(m)),Q())
    b=a+(-1)**m*Q(1,n**(2*m+1)*(2*m+1));return I(min(a,b),max(a,b))
PI=I(Q("3.14159265358979323846264338327950288"),Q("3.14159265358979323846264338327950289"))
exactpi=16*atan(5,40)-4*atan(239,16)
assert PI.l<exactpi.l<exactpi.h<PI.h
def rsqrt(s):
    a=10**38;v=Q(isqrt(s*a*a),a);return I(v,v+Q(1,a))
def rcbrt(q):
    q=rcast(q); d=10**38
    def lower(x):
        x=x*d**3
        lo=0;hi=2**((x.numerator.bit_length()-x.denominator.bit_length()+5)//3+2)
        while hi-lo>1:
            m=(hi+lo)//2
            if m*m*m<=x:lo=m
            else:hi=m
        return Q(lo,d)
    return I(lower(q.l),lower(q.h)+Q(1,d))
def expm(x):
    # exp(-x) via reciprocal of positive Taylor series, explicit tail.
    x=rcast(x)
    def e(t):
        s=Q(1);u=Q(1)
        for j in range(1,151):
            u*=t/j;s+=u
        tail=u*t/151/(1-t/152)
        return I(s,s+tail)
    return I(1/e(x.h).h,1/e(x.l).l)
def erfpart(s):
    # erf(rsqrt(pi*s)) = 2 rsqrt(s) integral_0^1 exp(-pi*s*u^2)du.
    def part(x):
        term=Q(1);sum_=Q(1)
        for j in range(1,151):
            term*=-x/j;sum_+=term/(2*j+1)
        rem=term*(-x)/151/303
        return I(sum_+rem,sum_)
    # integral monotonically decreasing in x
    return 2*rsqrt(s)*I(part(s*PI.h).l,part(s*PI.l).h)
# Unit cubic Ewald constant at alpha=rsqrt(pi).
counts=Counter(norm(p) for p in it.product(range(-2,3),repeat=3) if any(p))
xi=I(-3)
for s,m in counts.items():
    erfc=1-erfpart(s)
    xi+=m*((erfc/rsqrt(s))+(expm(PI*s)/(PI*s)))
# Tails of the two Ewald sums, using Mills inequality.
S=1+2*expm(PI)/(1-expm(3*PI))
tail=3*(2*expm(9*PI)/(1-expm(7*PI)))*S*S
xi+=I(0,(2*tail/PI).h)

def rational_interval(x):return V(cast(x.l).l,cast(x.h).h)
pi=rational_interval(PI)
print("xi enclosure",float(xi.l),float(xi.h),flush=True)
from pathlib import Path
META=json.load(open(Path(__file__).parent/"metadata.json"))
D=json.load(gzip.open(Path(__file__).parent/'witness_rational.json.gz','rt'))
unit=Q(D['unit'])
shQ=[unit*x for x in D['shells']];qcQ=[unit*x for x in D['qcells']]

F0=V(np.array(D['F']))/cast(Q(D['scale_den']))
beta0=V(np.array(D['beta_int']))/cast(Q(10**9))
ci=D['c_int'];normci=[sum(int(ci[i][j])**2 for i in range(3)) for j in range(len(D['beta_int']))]
assert min(normci)>0
nc=concat([cast(Q(x))[None] for x in normci])
cunit=V(np.array(ci))/sqrt(nc)
PRIOR=json.load(open(Path(__file__).parent/'prior.json'))
BASE=json.load(open(Path(__file__).parent/'unweighted.json'))
from scipy.optimize import minimize
from functools import lru_cache
# All beta-positive cells; c_i^2 rational despite algebraic direction normalization.
weights_exact=[[Q(int(ci[i][j])**2,normci[j]) for i in range(3)] for j,b in enumerate(D['beta_int']) if b>0]
weights_float=np.array([[float(t) for t in row] for row in weights_exact])
def sdot(a,b):
    """Signed interval matrix product via four nonnegative products."""
    ap,am=a.clip0(),(-a).clip0();bp,bm=b.clip0(),(-b).clip0()
    return posdot(ap,bp)+posdot(am,bm)-posdot(ap,bm)-posdot(am,bp)
def ssq(x):return sq(x.abs())

assert np.diff(D['shells']).min()>0 and np.diff(D['qcells']).min()>0 and D['shells'][0]==D['qcells'][0]==0
assert np.max(np.abs(D['F']))<2**53 and np.max(np.abs(ci))<2**53
assert max(D['beta_int'])<10**9 and min(D['beta_int'])>=0
def cells(r,edges):
    # Choose candidate by midpoint but assert every nonzero interior radius unambiguously lies in selected half-open interval.
    c=np.searchsorted(edges.l,r.l,side='right')-1
    zero=(r.h<=1e-150)
    c=np.where(zero,0,c)
    idx=np.clip(c,0,len(edges.l)-2)
    inside=c<len(edges.l)-1
    assert np.all(zero | ((c>=0)&((~inside)&(r.l>edges.h[-1]) | inside&(r.l>edges.h[idx])&(r.h<edges.l[idx+1]))))
    return c,idx,inside
def run(N,rs,scaleQ,stretch,split=None,Nup=None,Ndn=0):
    assert rs==1
    Nup=N if Nup is None else Nup
    assert Nup+Ndn==N and Nup>=Ndn>=0
    sectors=[m for m in (Nup,Ndn) if m>0]; Sspin=len(sectors)
    sh=concat([cast(q*stretch)[None] for q in shQ]);qc=concat([cast(q*stretch)[None] for q in qcQ])
    rsv=cast(rs); L=rational_interval(rcbrt(Q(4,3)*PI*N)*rs)
    Vbox=L*L*L; dk=2*pi/L; split=Q(D['a'])/stretch if split is None else split; a=cast(split)*rsv
    M=int(np.ceil(float(sh.h[-1]/dk.l)))
    assert (dk*(M+1)).l>sh.h[-1]
    K=np.asarray(list(product(range(-M,M+1),repeat=3)),dtype=np.int32)
    z=np.sum(K*K,1)
    zr,inv=np.unique(z,return_inverse=True); rr=dk*sqrt(V(zr))
    # zero has exact mathematical radius
    rr.l[zr==0]=0;rr.h[zr==0]=0
    c,idx,inside=cells(rr,sh)
    keep=inside[inv]; K=K[keep]; z=z[keep]
    zr,ri,countsR=np.unique(z,return_inverse=True,return_counts=True)
    rr=dk*sqrt(V(zr));rr.l[zr==0]=0;rr.h[zr==0]=0
    c,_,inside=cells(rr,sh);assert np.all(inside)
    x=(rr-sh[c])/(sh[c+1]-sh[c])
    F=[F0[k][...,c]*(1-x)+F0[k][...,c+1]*x for k in range(3)]
    norm0=Sspin*(ssq(F[0])*V(countsR)).sum(2).sum(1)/Vbox
    # Each mode has its own exact scalar CAR normalization; choose rational scale then assert.
    scales=[Q(int(100000*.9998/np.sqrt(v)),100000) for v in norm0.h]
    scale=stack([cast(x) for x in scales])
    norm1=norm0*sq(scale);assert np.all(norm1.h<1)
    F[0]=F[0]*scale[:,None,None]
    cg_i=ssq(F[1]).sum(1);ch_i=ssq(F[2]).sum(1)
    cg=cg_i.sum(0);ch=ch_i.sum(0)
    kap1=stack([sdot(F[0][i].T,F[1][i])+sdot(F[2][i].T,F[0][i]) for i in range(3)])
    kap2=V(kap1.l.transpose(0,2,1),kap1.h.transpose(0,2,1))
    # distinct orbit reps sorted absolute triple: exact multiplicities by enumerated cube
    reps,inds,counts=np.unique(np.sort(abs(K),axis=1),axis=0,return_index=True,return_counts=True)
    assert counts.sum()==len(K)
    maxdiff=int(12*M*M)
    q=dk*sqrt(V(np.arange(maxdiff+1)));q.l[0]=0;q.h[0]=0
    _,bi,ins=cells(q,qc);ins[0]=False
    beta=(beta0[bi]*V(ins.astype(int))).clip0()
    cq=cunit[:,bi]*V(ins.astype(int))[None,:]
    # w(q) = sqrt(8*pi*beta*(1-beta))*exp(-a²q²/8)/q; q=0 excluded.
    qsafe=V(np.where(np.arange(len(q.l))==0,1,q.l),np.where(np.arange(len(q.h))==0,1,q.h))
    w=(sqrt((8*pi*beta*(1-beta)).clip0())*expneg((sq(a)*sq(q)/8).clip0())/qsafe).clip0()
    # enforce exact q=0 and beta cutoff zeros
    w.l[~ins]=0;w.h[~ins]=0;beta.l[~ins]=0;beta.h[~ins]=0
    lam=[]; kinetic=[]; lin=[]; quad=[]; quad0=[]; prices=[]
    for i,cnt in zip(inds,counts):
        diff=K-K[i];q2=np.sum(diff*diff,1);assert q2.max()<=maxdiff
        k1,k2=(cq[:,q2]*kap1[:,ri[i],ri]).sum(0),(cq[:,q2]*kap2[:,ri[i],ri]).sum(0)
        T=sq(rr[ri[i]])/2
        B=(w[q2]*(k1-k2)).sum()/Vbox
        P=-cg_i[:,ri[i]]+ch_i[:,ri[i]]
        C0=-(beta[q2]*(ssq(k1)-ssq(k2))).sum()/Vbox
        C=P.sum(0)+C0
        li=T+B+C
        lam.extend([float(li.l)]*int(cnt))
        kinetic.append(T);lin.append(B);quad.append(C);quad0.append(C0);prices.append(P)
    # Fill the N/2 lowest lower endpoints for each identical spin. All outside support have kinetic >= cutoff²/2.
    lvec=np.sort(lam)
    assert all(lvec[m-1] < (sq(sh[-1])/2).l for m in sectors)
    fill=sum((V(lvec[:m]).sum() for m in sectors),V(0.))/N
    CH=(ch*V(countsR)).sum()/Vbox
    # Gaussian reciprocal sum over cube of integer radius J. Exact integer multiplicities by discrete convolution.
    J=int(np.ceil(float((12/a/dk).h)))
    c0=sq(a)*sq(dk)/4
    one=np.zeros(J*J+1,dtype=np.int64);one[0]=1
    one[np.arange(1,J+1)**2]=2
    mult=np.convolve(np.convolve(one,one),one)
    assert int(mult.sum())==(2*J+1)**3
    zs=np.flatnonzero(mult);zs=zs[zs>0]
    q2=sq(dk)*V(zs)
    selfsum=(V(mult[zs])*4*pi*expneg(c0*V(zs))/q2).sum()/(2*Vbox)
    # Tail union bound: at least one coordinate outside [-J,J]. Full 1D Gaussian
    # bounded by 1+2*exp(-c)/(1-exp(-3c)); outside one coordinate geometric.
    S=1+2*expneg(c0)/(1-expneg(3*c0))
    tail=3*2*expneg(c0*V((J+1)**2))/(1-expneg(c0*V(2*J+3)))*sq(S)
    tail=4*pi*tail/(sq(dk)*V((J+1)**2)*2*Vbox)
    selfup=selfsum+V(0,float(tail.h))
    const=-selfup-(N-1)*pi*sq(a)/(2*Vbox)+rational_interval(xi)/(2*L)
    T=stack(kinetic);B=stack(lin);C=stack(quad)
    C0=stack(quad0);P=stack(prices,1)
    CT_i=Sspin*(ch_i*V(countsR)).sum(1)/N
    CT=Sspin*CH*Vbox/N
    print(json.dumps({"N":N,"Nup":Nup,"Ndn":Ndn,"stretch":str(stretch),"split":str(split),"diagnostics":True,"row_norm_upper":float(np.max(norm1.h)),"mode_norm_uppers":norm1.h.tolist(),"grid":len(K),"orbits":len(inds),"radius_shells":len(zr),"scales":[str(x) for x in scales],"tail_upper":float(tail.h),"self_upper":float(selfup.h),"constant_lower":float(const.l),"CH_upper":float(CH.h)}),flush=True)
    # Exact dimensionless scaling of transferred radial orbitals and split.
    # b multiplies g,h only; does not affect CAR row normalization.
    for id,baseline in BASE.items():
        if baseline['N']!=N or baseline['Nup']!=Nup or Q(baseline['stretch'])!=stretch or Q(baseline['split'])!=split:continue
        rs=Q(baseline['rs']);R=cast(rs);old=Q(baseline['lower_rational'])
        # Finite exact scalar filling for any selected rational t,b.
        @lru_cache(None)
        def feasible(t):
            assert all(x>0 for x in t)
            f=max(sum(w*x for w,x in zip(row,t)) for row in weights_exact)
            assert f<=1
            return f
        def cert(t,b):
            feas=feasible(t)
            gam=stack([cast(1/x) for x in t]);bv=cast(b)
            LL=T/sq(R)+(bv*B+sq(bv)*(C0+(P*gam[:,None]).sum(0)))/R
            order=np.argsort(LL.l);csum=np.cumsum(counts[order]);v=LL.l[order]
            endpoints=[int(np.searchsorted(csum,m,side='left')) for m in sectors]
            if any(v[e] >= (sq(sh[-1])/2/sq(R)).l for e in endpoints):return None
            fill=V(0.)
            for m,e in zip(sectors,endpoints):
                take=np.minimum(counts[order[:e+1]],m-np.concatenate([[0],csum[:e]]))
                assert np.all(take>0) and int(take.sum())==m
                fill=fill+(V(v[:e+1])*V(take)).sum()
            lower=fill/N-sq(bv)*(CT_i*gam).sum()/R+const/R
            return float(lower.l),str(feas)
        # Upper-level numerical optimization of mode price is exploratory only. Exact
        # constraints and scalar evaluation below certify the actual rational candidate.
        mid=lambda x:(x.l+x.h)/2
        Tf,Bf,Cf,Pf,CTf=map(mid,(T,B,C0,P,CT_i));rf=float(rs)
        def obj(t,b):
            gam=1/np.asarray(t);ll=Tf/rf**2+(b*Bf+b*b*(Cf+gam@Pf))/rf
            order=np.argsort(ll);csum=np.cumsum(counts[order]);v=ll[order];fill=0.
            for m in sectors:
                e=int(np.searchsorted(csum,m,side='left'))
                take=np.minimum(counts[order[:e+1]],m-np.concatenate([[0],csum[:e]]))
                fill+=np.dot(take,v[:e+1])
            return -(fill/N-b*b*(gam@CTf)/rf+float(mid(const))/rf)
        unit=(Q(1),)*3;b0=Q(baseline['b']);oldreplay=cert(unit,b0);assert oldreplay is not None
        best=(oldreplay[0],unit,b0,oldreplay[1]);tstart=np.ones(3)
        for b in sorted(set([b0])|set(Q(i,200) for i in range(401))):
            z=cert(unit,b)
            if z is not None and z[0]>best[0]:best=(z[0],unit,b,z[1])
        baseline_fine=best
        base_floor=Q((Q.from_float(baseline_fine[0])*10**6).__floor__(),10**6)
        for rep in range(2):
            opt=minimize(lambda t:obj(t,float(best[2])),tstart,method='SLSQP',bounds=[(.2,4)]*3,
                constraints={'type':'ineq','fun':lambda t:1-weights_float@t},options={'ftol':1e-13,'maxiter':200})
            tstart=opt.x
            t=tuple(max(Q(1,10**6),Q(int(x*10**6),10**6)) for x in opt.x)
            maxv=max(sum(w*x for w,x in zip(row,t)) for row in weights_exact)
            if maxv>1:t=tuple(x/maxv for x in t)
            for b in sorted(set([best[2],b0])|set(Q(i,200) for i in range(0,401))):
                x=cert(t,b)
                if x is not None and x[0]>best[0]:best=(x[0],t,b,x[1])
        floor=Q((Q.from_float(best[0])*10**6).__floor__(),10**6)
        print(json.dumps({'id':id,'N':N,'Nup':Nup,'Ndn':Ndn,'rs':str(rs),'stretch':str(stretch),'split':str(split),'prior_new_unweighted_floor':str(old),'prior_old_registry_floor':baseline['prior_lower_rational'],'unweighted_replay':oldreplay[0],'unweighted_fine_floor':str(base_floor),'unweighted_fine_b':str(baseline_fine[2]),'gain_from_weighting_alone':float(floor-base_floor),'weights_t':[str(x) for x in best[1]],'weights_gamma':[str(1/x) for x in best[1]],'exact_max_constraint':best[3],'b':str(best[2]),'lower_endpoint':best[0],'lower_rational':str(floor),'gain_over_new_unweighted':float(floor-old)}),flush=True)
if __name__=='__main__':
    cases=sorted(set((x["N"],x["Nup"],x["stretch"],x["split"]) for x in BASE.values()))
    for n,up,p,a in cases:run(n,Q(1),Q(0),Q(p),Q(a),up,n-up)
