import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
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
    s=rcast(s); d=10**38
    def lower(q):return Q(isqrt(q.numerator*d*d//q.denominator),d)
    return I(lower(s.l),lower(s.h)+Q(1,d))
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
# Unit square 2D Coulomb Ewald constant at alpha=sqrt(pi).
counts=Counter(norm(p) for p in it.product(range(-2,3),repeat=2) if any(p))
xi=I(-4)
for s,m in counts.items():
    xi+=2*m*(1-erfpart(s))/rsqrt(s)
S=1+2*expm(PI)/(1-expm(3*PI))
tail=2*(2*expm(9*PI)/(1-expm(7*PI)))*S
xi+=I(0,(2*tail/PI).h)
def rational_interval(x):return V(cast(x.l).l,cast(x.h).h)
pi=rational_interval(PI)
print("xi enclosure",float(xi.l),float(xi.h),flush=True)
from pathlib import Path
META=json.load(open(Path(__file__).parent/"metadata.json"))
PRIOR=json.load(open(Path(__file__).parent/"prior.json"))
D=json.load(gzip.open(Path(__file__).parent/'old_witness_rational.json.gz','rt'))
unit=Q(D['unit'])
shQ=[unit*x for x in D['shells']];qcQ=[unit*x for x in D['qcells']]

th=np.array(D['thresholds']); F0=(V(np.array(D['F']))/cast(Q(D['scale_den']))).clip0()
pairs=D['pairs'];beta0=V(np.array(D['beta_int']))/cast(Q(10**9))
assert np.diff(D['shells']).min()>0 and np.diff(D['qcells']).min()>0 and D['shells'][0]==D['qcells'][0]==0
assert np.max(D['F'])<2**53 and np.min(D['F'])>=0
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
def erfc(x):
    """Independent interval enclosure of erfc(x) for nonnegative finite x."""
    x=x.clip0(); outlo=np.zeros_like(x.l);outhi=np.zeros_like(x.h)
    small=x.h<=3.1
    if np.any(small):
        y=x[small];z=sq(y);term=V(1.);acc=V(1.)
        for j in range(1,81):
            term=term*z/j;u=term/(2*j+1)
            acc=acc-u if j%2 else acc+u
        rem=term*z/81/163
        erf=2*y/sqrt(pi)*V((acc-rem).l,acc.h)
        e=1-erf;outlo[small]=np.maximum(0,e.l);outhi[small]=np.minimum(1,e.h)
    if np.any(~small):
        y=x[~small];assert y.l.min()>3.
        z=2*sq(y);term=V(1.);acc=V(1.)
        for j in range(1,7):
            term=term*(2*j-1)/z
            acc=acc-term if j%2 else acc+term
        nxt=term*13/z
        e=expneg(sq(y))/(sqrt(pi)*y)*V((acc-nxt).l,acc.h)
        outlo[~small]=np.maximum(0,e.l);outhi[~small]=np.minimum(1,e.h)
    assert np.all(outlo<=outhi)
    return V(outlo,outhi)
from projected import CSELF,CBACK,v1
from functools import lru_cache
@lru_cache(None)
def planar(N,z,lam):return v1(N,z,lam,exactpi.l,exactpi.h)

def metric(K):
    K=np.asarray(K,dtype=np.int64); a,b=K[:,0],K[:,1]
    return a*a+b*b-a*b
def orbit_keys(K):
    K=np.asarray(K,dtype=np.int64); base=K.copy(); cur=K.copy(); best=K.copy()
    for j in range(6):
        for q in (cur,cur[:,::-1]):
            assert np.array_equal(metric(q),metric(base))
            k=(q[:,0]<best[:,0])|((q[:,0]==best[:,0])&(q[:,1]<best[:,1]));best[k]=q[k]
        cur=np.column_stack([cur[:,1],cur[:,1]-cur[:,0]])
    assert np.array_equal(cur,base)
    return best

def run(N,rs,scaleQ,stretch,split=None,Nup=None,Ndn=0,selected=None,tight=False,gaussian=False):
    assert rs==1 and not gaussian # only rigorous compact triangular branch
    Nup=N if Nup is None else Nup
    assert Nup+Ndn==N and Nup>=Ndn>=0
    sectors=[m for m in (Nup,Ndn) if m>0]; Sspin=len(sectors)
    sh=concat([cast(q*stretch)[None] for q in shQ]);qc=concat([cast(q*stretch)[None] for q in qcQ])
    rsv=cast(rs); L=rational_interval(rsqrt(PI*N)*rs)
    Vbox=L*L; dk=rational_interval(rsqrt(8*PI/(N*rsqrt(3)))/rs); split=Q(D['a'])/stretch if split is None else split; a=cast(split)*rsv
    M=int(np.ceil(float(sh.h[-1]/dk.l)*2/np.sqrt(3)))+1
    assert (dk*sqrt(cast(Q(3,4)))*(M+1)).l>sh.h[-1]
    K=np.asarray(list(product(range(-M,M+1),repeat=2)),dtype=np.int32)
    z=metric(K)
    zr,inv=np.unique(z,return_inverse=True); rr=dk*sqrt(V(zr))
    # zero has exact mathematical radius
    rr.l[zr==0]=0;rr.h[zr==0]=0
    c,idx,inside=cells(rr,sh)
    keep=inside[inv]; K=K[keep]; z=z[keep]
    zr,ri,countsR=np.unique(z,return_inverse=True,return_counts=True)
    rr=dk*sqrt(V(zr));rr.l[zr==0]=0;rr.h[zr==0]=0
    c,_,inside=cells(rr,sh);assert np.all(inside)
    x=(rr-sh[c])/(sh[c+1]-sh[c])
    F=[((F0[k][:,c]*(1-x)+F0[k][:,c+1]*x)*V(((c[None,:]<th[:,None]) if k in (0,2) else (c[None,:]>=th[:,None])).astype(int))).clip0() for k in range(4)]
    A=(sq(F[0])*V(countsR)).sum(1)/Vbox; B=(sq(F[3])*V(countsR)).sum(1)/Vbox
    save=V(0.)
    for i,j in pairs:
        C=(F[0][i]*F[3][j]*V(countsR)).sum()/Vbox
        if (A[i]+B[j]).l>0: save=save+sq(C.clip0())/(A[i]+B[j])
    norm0=Sspin*(A.sum()+B.sum()-save)
    if scaleQ==0:scaleQ=(Q(int(100000000*.999998/np.sqrt(norm0.h)),100000000) if tight else Q(int(10000*.9998/np.sqrt(norm0.h)),10000))
    scale=cast(scaleQ)
    norm1=norm0*sq(scale)
    assert norm1.h<1
    F[0]=F[0]*scale;F[3]=F[3]*scale
    cg=sq(F[1]).sum(0);ch=sq(F[2]).sum(0)
    kap1=posdot(F[0].T,F[1])+posdot(F[2].T,F[3])
    kap2=kap1.T
    # distinct orbit reps sorted absolute triple: exact multiplicities by enumerated cube
    reps,inds,counts=np.unique(orbit_keys(K),axis=0,return_index=True,return_counts=True)
    assert counts.sum()==len(K)
    if os.environ.get("HEG_TRI_NO_ORBIT")=="1":
        inds=np.arange(len(K));counts=np.ones(len(K),dtype=np.int64)
    maxdiff=int(12*M*M)
    q=dk*sqrt(V(np.arange(maxdiff+1)));q.l[0]=0;q.h[0]=0
    _,bi,ins=cells(q,qc);ins[0]=False
    beta=(beta0[bi]*V(ins.astype(int))).clip0()
    # w(q) = sqrt(8*pi*beta*(1-beta))*exp(-a²q²/8)/q; q=0 excluded.
    qsafe=V(np.where(np.arange(len(q.l))==0,1,q.l),np.where(np.arange(len(q.h))==0,1,q.h))
    if gaussian:w=sqrt((4*pi*erfc(a*q/2)*beta*(1-beta)/qsafe).clip0()).clip0()
    else:
        idx=ins & (np.asarray(D['beta_int'],dtype=np.int64)[bi]>0)
        support=np.zeros(len(idx),bool); ds=np.asarray(list(product(range(-2*M,2*M+1),repeat=2)),dtype=np.int64)
        support[np.unique(metric(ds))]=True
        idx=idx & support
        vi=[planar(N,int(z),split) for z in np.flatnonzero(idx)]
        v=V(np.zeros_like(q.l),np.zeros_like(q.h))
        v.l[idx]=np.array([float(cast(l).l) for l,h in vi]);v.h[idx]=np.array([float(cast(h).h) for l,h in vi])
        w=sqrt((2*v*beta*(1-beta)).clip0()).clip0()
        w.l[~idx]=0;w.h[~idx]=0
    # enforce exact q=0 and beta cutoff zeros
    w.l[~ins]=0;w.h[~ins]=0;beta.l[~ins]=0;beta.h[~ins]=0
    lam=[]; kinetic=[]; lin=[]; quad=[]
    for i,cnt in zip(inds,counts):
        diff=K-K[i];q2=metric(diff);assert q2.max()<=maxdiff
        k1,k2=kap1[ri[i],ri],kap2[ri[i],ri]
        T=sq(rr[ri[i]])/2
        B=(w[q2]*(k1-k2)).sum()/Vbox
        C=-cg[ri[i]]+ch[ri[i]]-(beta[q2]*(sq(k1)-sq(k2))).sum()/Vbox
        li=T+B+C
        lam.extend([float(li.l)]*int(cnt))
        kinetic.append(T);lin.append(B);quad.append(C)
    # Fill the N/2 lowest lower endpoints for each identical spin. All outside support have kinetic >= cutoff²/2.
    lvec=np.sort(lam)
    
    fill=sum((V(lvec[:m]).sum() for m in sectors),V(0.))/N
    CH=(ch*V(countsR)).sum()/Vbox
    if gaussian:
        # Gaussian reciprocal sum over cube of integer radius J. Exact integer multiplicities by discrete convolution.
        J=int(np.ceil(float((12/a/dk).h)))
        c0=sq(a)*sq(dk)/4
        one=np.zeros(J*J+1,dtype=np.int64);one[0]=1
        one[np.arange(1,J+1)**2]=2
        mult=np.convolve(one,one)
        assert int(mult.sum())==(2*J+1)**2
        zs=np.flatnonzero(mult);zs=zs[zs>0]
        q2=sq(dk)*V(zs);qabs=sqrt(q2)
        selfsum=(V(mult[zs])*2*pi*erfc(a*qabs/2)/qabs).sum()/(2*Vbox)
        # Tail union bound: at least one coordinate outside [-J,J]. Full 1D Gaussian
        # bounded by 1+2*exp(-c)/(1-exp(-3c)); outside one coordinate geometric.
        S=1+2*expneg(c0)/(1-expneg(3*c0))
        tail=2*2*expneg(c0*V((J+1)**2))/(1-expneg(c0*V(2*J+3)))*S
        tail=4*sqrt(pi)*tail/(a*sq(dk)*V((J+1)**2)*2*Vbox)
        selfup=selfsum+V(0,float(tail.h))
        const=-selfup-(N-1)*sqrt(pi)*a/Vbox+rational_interval(xi)/(2*L)
    else:
        const=-cast(CSELF/split+CBACK*split)
        tail=V(0.);selfup=cast(CSELF/split)
    T=stack(kinetic);B=stack(lin);C=stack(quad)
    CT=Sspin*CH*Vbox/N
    print(json.dumps({"N":N,"Nup":Nup,"Ndn":Ndn,"stretch":str(stretch),"split":str(split),"diagnostics":True,"kernel":"gaussian" if gaussian else "compact","row_norm_upper":float(norm1.h),"grid":len(K),"orbits":len(inds),"radius_shells":len(zr),"scale":str(scaleQ),"tail_upper":float(tail.h),"self_upper":float(selfup.h),"constant_lower":float(const.l),"CH_upper":float(CH.h)}),flush=True)
    # Exact dimensionless scaling of transferred radial orbitals and split.
    # b multiplies g,h only; does not affect CAR row normalization.
    for rs in sorted(Q(str(r["params"]["rs"])) for r in META["instances"] if r["n_sites"]==N and r["lattice"]=="triangular" and r["params"]["N_up"]==Nup and r["params"]["N_dn"]==Ndn and (selected is None or r["instance_id"] in selected)):
        R=cast(rs)
        best=None
        for b in ([Q(selected[f"HEG2D/triangular_{N}_P_{Nup}_{Ndn}_{float(rs):g}"])] if selected is not None else sorted(set(Q(bi,40) for bi in range(121)) | set(Q(bi,200) for bi in range(301)))):
            bv=cast(b)
            LL=T/sq(R)+(bv*B+sq(bv)*C)/R
            order=np.argsort(LL.l); csum=np.cumsum(counts[order]); v=LL.l[order]
            # Fill exact integer multiplicities, avoiding needless expansion of symmetry orbits.
            endpoints=[int(np.searchsorted(csum,m,side="left")) for m in sectors]
            if any(v[e] >= (sq(sh[-1])/2/sq(R)).l for e in endpoints):continue
            fill=V(0.)
            for m,e in zip(sectors,endpoints):
                take=np.minimum(counts[order[:e+1]], m-np.concatenate([[0],csum[:e]]))
                assert np.all(take>0) and int(take.sum())==m
                fill=fill+(V(v[:e+1])*V(take)).sum()
            fill=fill/N
            lower=fill-sq(bv)*CT/R+const/R
            if best is None or lower.l>best[0]:best=(float(lower.l),str(b))
        if best is None:continue
        floor=Q((Q.from_float(best[0])*10**6).__floor__(),10**6)
        # elementary kinetic minus electrostatic inequality granted for jellium; scale comparison only.
        kin0=sq(dk)*V(sum(int(np.sort(z)[:m].sum()) for m in sectors))/(2*N)/sq(R)
        id=f"HEG2D/triangular_{N}_P_{Nup}_{Ndn}_{float(rs):g}"; old=Q(PRIOR[id]["lower_rational"])
        classical=V(cast(old).l,cast(old).h)
        print(json.dumps({"id":id,"N":N,"Nup":Nup,"Ndn":Ndn,"stretch":str(stretch),"split":str(split),"rs":str(rs),"b":best[1],"scale":str(scaleQ),"lower_endpoint":best[0],"lower_rational":str(floor),"kinetic_electrostatic_comparison_lower":float(classical.l),"kinetic_electrostatic_comparison_upper":float(classical.h),"improvement_lower":float(floor-old),"prior_lower_rational":str(old),"gain_over_prior_floor":float(floor-old),"kernel":"gaussian" if gaussian else "compact"}),flush=True)
if __name__=='__main__':
    # Same old dimension-specific radial witness. Tight common f,e scale chosen then checked.
    # Compare compact and Gaussian on exact same p and normalization policy.
    for p in map(Q,['0.65','0.75','0.85']):
        for split in map(Q,['0.5','0.6','0.7','0.8','0.9','1','1.2']):
            run(18,Q(1),Q(0),p,split,9,9,tight=True,gaussian=True)
        for lam in map(Q,['0.8','1','1.2','1.4','1.6','1.8','2','2.2','2.4','2.6','2.8']):
            run(18,Q(1),Q(0),p,lam,9,9,tight=True)
