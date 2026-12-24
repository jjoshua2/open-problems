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
PRIOR=json.load(open(Path(__file__).parent/"prior.json"))
from scipy.optimize import linear_sum_assignment
D=json.load(gzip.open(Path(__file__).parent/'witness_rational.json.gz','rt'))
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
    F=[((F0[k][:,c]*(1-x)+F0[k][:,c+1]*x)*V(((c[None,:]<th[:,None]) if k in (0,2) else (c[None,:]>=th[:,None])).astype(int))).clip0() for k in range(4)]
    A=(sq(F[0])*V(countsR)).sum(1)/Vbox; B=(sq(F[3])*V(countsR)).sum(1)/Vbox
    save=V(0.)
    for i,j in pairs:
        C=(F[0][i]*F[3][j]*V(countsR)).sum()/Vbox
        if (A[i]+B[j]).l>0: save=save+sq(C.clip0())/(A[i]+B[j])
    oldsave=save
    oldnorm=Sspin*(A.sum()+B.sum()-oldsave)
    # Match disjoint f_i/e_j pairs using exploratory assignment; certify selected weights
    # with outward interval endpoint arithmetic. Numerical assignment optimality is not assumed.
    G=posdot(F[0]*V(countsR),F[3].T)/Vbox
    denom=A[:,None]+B[None,:]
    valid=denom.l>0
    safe=V(np.where(valid,denom.l,1),np.where(valid,denom.h,1))
    weights=(sq(G.clip0())/safe*V(valid.astype(int))).clip0()
    ii,jj=linear_sum_assignment(-weights.l)
    selected=[(int(i),int(j)) for i,j in zip(ii,jj) if valid[i,j] and weights.l[i,j]>0]
    assert len(set(i for i,j in selected))==len(set(j for i,j in selected))==len(selected)
    optsave=sum((weights[i,j] for i,j in selected),V(0.))
    if optsave.l<=oldsave.l:
        selected=[tuple(x) for x in pairs];optsave=oldsave
    save=optsave
    norm0=Sspin*(A.sum()+B.sum()-save)
    print(json.dumps({"match":True,"N":N,"Nup":Nup,"Ndn":Ndn,"stretch":str(stretch),"split":str(split),"pairs":selected,"old_row_norm_upper":float(oldnorm.h),"opt_row_norm_upper":float(norm0.h),"old_saving_lower":float((Sspin*oldsave).l),"new_saving_lower":float((Sspin*save).l)}),flush=True)
    if scaleQ==0:scaleQ=Q(int(10000*.9998/np.sqrt(norm0.h)),10000)
    scale=cast(scaleQ)
    norm1=norm0*sq(scale)
    assert norm1.h<1
    F[0]=F[0]*scale;F[3]=F[3]*scale
    cg=sq(F[1]).sum(0);ch=sq(F[2]).sum(0)
    kap1=posdot(F[0].T,F[1])+posdot(F[2].T,F[3])
    kap2=kap1.T
    # distinct orbit reps sorted absolute triple: exact multiplicities by enumerated cube
    reps,inds,counts=np.unique(np.sort(abs(K),axis=1),axis=0,return_index=True,return_counts=True)
    assert counts.sum()==len(K)
    maxdiff=int(12*M*M)
    q=dk*sqrt(V(np.arange(maxdiff+1)));q.l[0]=0;q.h[0]=0
    _,bi,ins=cells(q,qc);ins[0]=False
    beta=(beta0[bi]*V(ins.astype(int))).clip0()
    # w(q) = sqrt(8*pi*beta*(1-beta))*exp(-a²q²/8)/q; q=0 excluded.
    qsafe=V(np.where(np.arange(len(q.l))==0,1,q.l),np.where(np.arange(len(q.h))==0,1,q.h))
    w=(sqrt((8*pi*beta*(1-beta)).clip0())*expneg((sq(a)*sq(q)/8).clip0())/qsafe).clip0()
    # enforce exact q=0 and beta cutoff zeros
    w.l[~ins]=0;w.h[~ins]=0;beta.l[~ins]=0;beta.h[~ins]=0
    lam=[]; kinetic=[]; lin=[]; quad=[]
    for i,cnt in zip(inds,counts):
        diff=K-K[i];q2=np.sum(diff*diff,1);assert q2.max()<=maxdiff
        k1,k2=kap1[ri[i],ri],kap2[ri[i],ri]
        T=sq(rr[ri[i]])/2
        B=(w[q2]*(k1-k2)).sum()/Vbox
        C=-cg[ri[i]]+ch[ri[i]]-(beta[q2]*(sq(k1)-sq(k2))).sum()/Vbox
        li=T+B+C
        lam.extend([float(li.l)]*int(cnt))
        kinetic.append(T);lin.append(B);quad.append(C)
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
    CT=Sspin*CH*Vbox/N
    print(json.dumps({"N":N,"Nup":Nup,"Ndn":Ndn,"stretch":str(stretch),"split":str(split),"diagnostics":True,"row_norm_upper":float(norm1.h),"grid":len(K),"orbits":len(inds),"radius_shells":len(zr),"scale":str(scaleQ),"tail_upper":float(tail.h),"self_upper":float(selfup.h),"constant_lower":float(const.l),"CH_upper":float(CH.h)}),flush=True)
    # Exact dimensionless scaling of transferred radial orbitals and split.
    # b multiplies g,h only; does not affect CAR row normalization.
    for rs in sorted(Q(x["rs"]) for x in PRIOR.values() if x["N"]==N and x["Nup"]==Nup and Q(x["split"])==split and Q(x["stretch"])==stretch):
        R=cast(rs)
        best=None
        for b in sorted(set(Q(bi,40) for bi in range(81)) | set(Q(bi,200) for bi in range(101))):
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
        floor=Q((Q.from_float(best[0])*10**5).__floor__(),10**5)
        # elementary kinetic minus electrostatic inequality granted for jellium; scale comparison only.
        kin0=sq(dk)*V(sum(int(np.sort(z)[:m].sum()) for m in sectors))/(2*N)/sq(R)
        classical=kin0-cast(Q(9,10))/R
        id=f"HEG3D/sc_{N}_P_{Nup}_{Ndn}_{float(rs):g}"; old=Q(PRIOR[id]["lower_rational"])
        print(json.dumps({"prior_lower_rational":str(old),"gain_over_prior_floor":float(floor-old),"id":id,"N":N,"Nup":Nup,"Ndn":Ndn,"stretch":str(stretch),"split":str(split),"rs":str(rs),"b":best[1],"scale":str(scaleQ),"lower_endpoint":best[0],"lower_rational":str(floor),"kinetic_electrostatic_comparison_lower":float(classical.l),"kinetic_electrostatic_comparison_upper":float(classical.h),"improvement_lower":float(floor)-float(classical.h)}),flush=True)
if __name__=='__main__':
    if len(sys.argv)>1:
        for arg in sys.argv[1:]:
            n,up,p,a=arg.split(':');n=int(n);up=int(up);run(n,Q(1),Q(0),Q(p),Q(a),up,n-up)
    else:
        cases=sorted(set((x["N"],x["Nup"],x["stretch"],x["split"]) for x in PRIOR.values()))
        for n,up,p,a in cases:run(n,Q(1),Q(0),Q(p),Q(a),up,n-up)
