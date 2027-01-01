#!/usr/bin/env python3
"""Fixed weak-trap mean-square Jensen author, exact circular Hermite/Wick directed 50 digits."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import factorial,isqrt,comb,prod
from functools import reduce
import json,sys,time,os,resource,hashlib
from pathlib import Path
S=10**50; ZERO=(0,0); D=6144
START=time.monotonic(); DUE=1798771320; ROOT=Path(__file__).resolve().parent
def guard():
    if time.time()>=DUE-5 or resource.getrusage(resource.RUSAGE_SELF).ru_maxrss>=1024*1024: raise RuntimeError("resource guard")
    if sum(f.stat().st_size for f in ROOT.rglob('*') if f.is_file())>=128*2**20:raise RuntimeError("scratch guard")
def write_record(name,data):
    guard()
    assert not Path(name).exists()
    raw=json.dumps(data,default=str,separators=(',',':'))+"\n"
    guard()
    size=len(raw.encode())
    if size+sum(f.stat().st_size for f in ROOT.rglob('*') if f.is_file())>=128*2**20:raise RuntimeError("scratch forecast")
    Path(name).write_text(raw)
    guard()
def ceil(a,b): return -((-a)//b)
def pt(x):
    x=Q(x);return x.numerator*S//x.denominator,ceil(x.numerator*S,x.denominator)
def add(x,y):return x[0]+y[0],x[1]+y[1]
def neg(x):return -x[1],-x[0]
def sub(x,y):return add(x,neg(y))
def sc(x,k):
    assert type(k)==int
    return (x[0]*k,x[1]*k) if k>=0 else (x[1]*k,x[0]*k)
def mul(x,y):
    z=[a*b for a in x for b in y];return min(z)//S,ceil(max(z),S)
def div(x,y):
    assert y[0]>0
    return min(a*S//b for a in x for b in y),max(ceil(a*S,b) for a in x for b in y)
def sq(x):
    lo=min(a*a for a in x) if x[0]*x[1]>0 else 0;hi=max(a*a for a in x)
    return lo//S,ceil(hi,S)
def ipsum(xs):return reduce(add,xs,ZERO)
def contains(x,y):return Q(x[0],S)<=Q(y)<=Q(x[1],S)
def atan(d,N):
    z=ipsum(pt(Q((-1)**j,(2*j+1)*d**(2*j+1))) for j in range(N))
    rem=ceil(S,(2*N+1)*d**(2*N+1))
    return (z[0]-rem,z[1]) if N%2 else (z[0],z[1]+rem)
def constants(omega):
    pi=sub(sc(atan(5,100),16),sc(atan(239,45),4))
    rr=div(pt(omega),pi)
    root=(isqrt(rr[0]*S),isqrt(rr[1]*S)+1)
    return pi,sc(root,2)
def expneg(n,d):
    assert n>=0 and d>0
    k=0
    while n>d:d*=2;k+=1
    term=total=pt(1)
    for j in range(1,101):
        term=mul(term,pt(Q(n,d*j)));total=add(total,term)
    tail=mul(term,pt(Q(n,d*101)));total=(total[0],total[1]+2*tail[1])
    out=div(pt(1),total)
    for j in range(k):out=sq(out)
    return out
# Polynomials sparse exponent -> Gaussian integer pair real/imag (exact).
def clean(p):return {k:v for k,v in p.items() if v!=(0,0)}
E=(0,0,0,0)
def padd(p,q):
    out=p.copy()
    for k,(a,b) in q.items():
        c,d=out.get(k,(0,0));out[k]=(a+c,b+d)
    return clean(out)
def pscale(p,a,b=0):return clean({k:(a*x-b*y,b*x+a*y) for k,(x,y) in p.items()})
def delta(k,j,n):
    kk=list(k);kk[j]+=n;return tuple(kk)
def shift(p,j):return {delta(k,j,1):v for k,v in p.items()}
def derivative(p,j):return {delta(k,j,-1):(v[0]*k[j],v[1]*k[j]) for k,v in p.items() if k[j]}
def times(p,q):
    z={}
    for a,(ar,ai) in p.items():
        for b,(br,bi) in q.items():
            k=tuple(x+y for x,y in zip(a,b));c,d=z.get(k,(0,0));z[k]=(c+ar*br-ai*bi,d+ar*bi+ai*br)
    return clean(z)
def real(p):return clean({k:(a,0) for k,(a,b) in p.items()})
def conjugate(p):return {k:(a,-b) for k,(a,b) in p.items()}
def refl(p):return {k:(((-1)**(k[1]+k[3]))*a,((-1)**(k[1]+k[3]))*b) for k,(a,b) in p.items()}
def xswap(p):return {k:(((-1)**(k[0]+k[1]))*a,((-1)**(k[0]+k[1]))*b) for k,(a,b) in p.items()}
def raise1(p,j):return padd(pscale(shift(p,j),2),pscale(derivative(p,j),-1))
def circular(occ):
    p={E:(1,0)}
    for j,n in enumerate(occ):
        x=2*(j//2);sgn=1 if j%2==0 else -1
        for _ in range(n):p=padd(raise1(p,x),pscale(raise1(p,x+1),0,sgn))
    return p
def J(p):
    z={}
    for i in (0,2):z=padd(z,padd(shift(derivative(p,i+1),i),pscale(shift(derivative(p,i),i+1),-1)))
    return z
def shell_op2(p):
    z={}
    for i in range(4):z=padd(z,padd(pscale(shift(derivative(p,i),i),2),pscale(derivative(derivative(p,i),i),-1)))
    return z
def tuples(n):
    for a in range(n+1):
        for b in range(n-a+1):
            for c in range(n-a-b+1):yield a,b,c,n-a-b-c
def rank(cols):
    if not cols:return 0
    keys=sorted(set().union(*(p.keys() for p in cols)))
    rows=[[Q(p.get(k,(0,0))[0]) for p in cols] for k in keys]
    r=0
    for col in range(len(cols)):
        chosen=next((j for j in range(r,len(rows)) if rows[j][col]),None)
        if chosen is None:continue
        rows[r],rows[chosen]=rows[chosen],rows[r];p=rows[r][col]
        for j in range(r+1,len(rows)):
            if not rows[j][col]:continue
            a=rows[j][col]/p
            rows[j]=[x-a*y for x,y in zip(rows[j],rows[r])]
        r+=1
    return r
def cartesian(occ):
    p={E:(1,0)}
    for i,n in enumerate(occ):
        for _ in range(n):p=raise1(p,i)
    return p
def validate_basis(p,n,L):
    assert p and all(b==0 for a,b in p.values())
    assert refl(p)==p and xswap(p)==pscale(p,-1)
    assert shell_op2(p)==pscale(p,2*n)
    assert J(J(p))==pscale(p,-L*L)
def basis(shells,L):
    result=[];census=[]
    for n in shells:
        # Independent complete Cartesian real reflection-even free shell.
        cart=[cartesian(t) for t in tuples(n) if (t[0]+t[1])%2 and (t[1]+t[3])%2==0]
        assert rank(cart)==len(cart)
        image=[J(p) if L==0 else padd(J(J(p)),pscale(p,L*L)) for p in cart]
        dim=len(cart)-rank(image)
        block=[]
        for occ in tuples(n):
            if not (occ[0]+occ[1])%2 or occ[0]+occ[2]-occ[1]-occ[3]!=L:continue
            conjug=(occ[1],occ[0],occ[3],occ[2])
            if L==0 and occ>conjug:continue
            p=circular(occ);assert J(p)==pscale(p,0,L)
            p=real(p)
            if p:
                validate_basis(p,n,L);block.append((n,occ,p))
        assert len(block)==dim==rank([x[2] for x in block])
        census.append((n,len(cart),dim))
        result.extend(block)
    assert len(result)<=54 and rank([x[2] for x in result])==len(result)
    return result,census
def nodes():
    return [(j,1) for j in range(1,65)]+[(64+8*j,8) for j in range(1,25)]
def primitives(ns):
    out=[]
    for j,w in ns:
        a=j-w; k=a*a+a*j+j*j
        assert 0<k<3*j*j
        out.extend(((4*k,0,0,w),(k,3*k,k,w),(k,3*k,-k,w)))
    return out
def maps(raw,fold=True):
    one=Counter();two=Counter()
    def put(m,a,b,c,w):m[a,b,abs(c) if fold else c]+=w
    for a,b,c,w in raw:put(one,a,b,c,w)
    for a,b,c,w in raw:
        for d,e,f,v in raw:put(two,a+d,b+e,c+f,w*v)
    return one,two
def validate_maps(raw,one,two,actual=False):
    # independent grouped convolution of signed primitive dictionary before folding
    signed=Counter()
    for a,b,c,w in raw:signed[a,b,c]+=w
    expected=Counter()
    for (a,b,c),w in signed.items():
        for (d,e,f),v in signed.items():expected[a+d,b+e,abs(c+f)]+=w*v
    onecheck=Counter()
    for (a,b,c),w in signed.items():onecheck[a,b,abs(c)]+=w
    assert one==onecheck and two==expected
    weight=sum(w for a,b,c,w in raw)
    assert sum(one.values())==weight and sum(two.values())==weight*weight
    if actual:
        assert len(raw)==264 and weight==768 and len(one)<=264 and len(two)<=34980
    for a,b,c in (*one,*two):assert (D+a)*(D+b)-3*c*c>0
    return signed,expected
def wk_cache(nx,ny,nxy):
    cache={(0,0):1}
    def wk(a,b):
        if a<0 or b<0 or (a+b)%2:return 0
        if (a,b) in cache:return cache[a,b]
        if not a:z=(b-1)*ny*wk(0,b-2)
        else:z=(a-1)*nx*wk(a-2,b)+(b*nxy*wk(a-1,b-1)*(3 if a%2==0 else 1) if b else 0)
        cache[a,b]=z;return z
    return wk
def moment_bank(keys,mp,denweight):
    out=[list(ZERO) for _ in keys]
    assert all((a+b)%2==0 and (a+c)%2==0 and (b+d)%2==0 and a+b+c+d<=16 for a,b,c,d in keys)
    lk=[(a,c,b,d,(a+b+c+d)//2+1,3 if a%2 and b%2 else 1) for a,b,c,d in keys]
    for i,((a,b,c),w) in enumerate(sorted(mp.items())):
        xx,yy=D+a,D+b;det=xx*yy-3*c*c
        assert det>0 and w>0
        wk=wk_cache((D//2)*yy,(D//2)*xx,-(D//2)*c)
        powers=[det**q*denweight for q in range(1,10)]
        factor=S*D*D*w
        for k,(a,c,b,d,q,z) in enumerate(lk):
            v=wk(a,c)*wk(b,d)*z*factor;den=powers[q-1]
            out[k][0]+=v//den;out[k][1]+=ceil(v,den)
        if i%256==0:guard()
    return [tuple(x) for x in out]
def products(bs):
    pp=[]
    for i,(_,_,p) in enumerate(bs):
        for j,(_,_,q) in enumerate(bs[:i+1]):
            r=times(p,q);assert all(b==0 for a,b in r.values())
            terms={}
            for (a,b,c,d),(w,_) in r.items():
                assert (a+b)%2==0
                if (a+c)%2 or (b+d)%2:continue
                terms[a,b,c,d]=w
            pp.append((i,j,terms))
    keys=sorted(set().union(*(x[2].keys() for x in pp)))
    assert len(keys)<=705
    return keys,pp
def mat(n,keys,pp,bank):
    lookup=dict(zip(keys,bank));out=[[ZERO]*n for _ in range(n)]
    for i,j,t in pp:out[i][j]=out[j][i]=ipsum(sc(lookup[k],v) for k,v in t.items())
    return out
def norm_exact(p,q):
    # Independent Cartesian 1D Gaussian moments (normalized pi^2 cancels).
    total=Q(0)
    for k,(w,b) in times(p,q).items():
        assert b==0
        if any(x%2 for x in k):continue
        z=Q(w)
        for x in k:z*=Q(factorial(x),4**(x//2)*factorial(x//2))
        total+=z
    return total
def metric(bs,keys,pp):
    n=len(bs);N=[[norm_exact(p,q) for _,_,q in bs] for _,_,p in bs]
    # This circular real basis is orthogonal: validate rather than assume.
    validate_metric(N,n)
    ident=mat(n,keys,pp,moment_bank(keys,{(0,0,0):1},1))
    assert all(contains(ident[i][j],N[i][j]) for i in range(n) for j in range(n))
    assert all(N[i][j]==0 for i in range(n) for j in range(n) if bs[i][0]!=bs[j][0])
    return N
def validate_metric(N,n):
    assert len(N)==n and all(len(r)==n for r in N)
    assert all(isinstance(N[i][i],Q) and N[i][i]>0 for i in range(n))
    assert all(N[i][j]==0 for i in range(n) for j in range(n) if i!=j)
def exterior(M,M2,N,gamma):
    n=len(M);validate_metric(N,n);B=[[ZERO]*n for _ in range(n)]
    assert all(M[i][j]==M[j][i] and M2[i][j]==M2[j][i] for i in range(n) for j in range(n))
    for i in range(n):
        for j in range(i+1):
            z=sub(M2[i][j],ipsum(mul(mul(M[i][k],M[k][j]),pt(1/N[k][k])) for k in range(n)))
            B[i][j]=B[j][i]=mul(sq(gamma),z)
    assert all(B[i][i][1]>=0 for i in range(n)) # exact PSD by PGQGP identity
    return B
def ld(A):
    n=len(A);L=[[ZERO]*n for _ in range(n)];pivs=[]
    for i in range(n):
        d=sub(A[i][i],ipsum(mul(sq(L[i][k]),pivs[k]) for k in range(i)));pivs.append(d)
        if d[0]<=0:return dict(pass_=False,index=i,pivots=pivs,kind="strict negative" if d[1]<0 else "unresolved")
        for j in range(i+1,n):
            z=sub(A[j][i],ipsum(mul(mul(L[j][k],L[i][k]),pivs[k]) for k in range(i)))
            L[j][i]=div(z,d)
    return dict(pass_=True,pivots=pivs)
def exterior_shell_check(shells,first_exterior):
    # Completeness of contiguous same-parity free shells, with exchange excluding n=0.
    assert shells and shells[0] in (1,2) and list(shells)==list(range(shells[0],first_exterior,2))
    assert first_exterior==shells[-1]+2
def gate(bs,N,M,B,gamma,pole,l,omega):
    gap=sub(pole,pt(l));assert gap[0]>0
    dg=(gap[0],gap[0]);n=len(bs);A=[[ZERO]*n for _ in range(n)]
    for i in range(n):
        for j in range(i+1):
            z=sub(mul(gamma,M[i][j]),div(B[i][j],dg))
            z=add(z,pt((omega*(bs[i][0]+3)-l)*N[i][j]))
            A[i][j]=A[j][i]=z
    return dict(A=A,ld=ld(A),gap=dg)
def reject(fn):
    try:fn()
    except (AssertionError,RuntimeError):return
    raise AssertionError("negative accepted")
def generic():
    # No target shell enumeration, no target moment bank, beta, gate or numerical scout.
    p=raise1({E:(1,0)},0)
    assert p=={(1,0,0,0):(2,0)}
    assert raise1(p,0)=={(2,0,0,0):(4,0),E:(-2,0)}
    assert J(circular((1,0,0,0)))==pscale(circular((1,0,0,0)),0,1)
    assert refl(circular((1,0,0,0)))==conjugate(circular((1,0,0,0)))
    # Generic oscillator n1 L1 toy, not the target even shells.
    bs,c=basis([1],1);keys,pp=products(bs);N=metric(bs,keys,pp)
    assert N[0][0]==2
    reject(lambda:validate_metric([[Q(0)]],1))
    reject(lambda:validate_metric([[Q(1),Q(1)],[Q(1),Q(1)]],2))
    exterior_shell_check([1],3)
    reject(lambda:exterior_shell_check([1],1))
    reject(lambda:exterior_shell_check([1],5))
    reject(lambda:validate_basis(pscale(real(circular((1,0,0,0))),0,1),1,1))
    reject(lambda:validate_basis(bs[0][2],1,0))
    reject(lambda:validate_basis({},1,1))
    assert rank([bs[0][2],bs[0][2]])!=2
    # Toy 4D normalized mass and exact even moments at diagonal anisotropy.
    keys=[E,(2,0,0,0),(0,0,2,0),(1,1,1,1)]
    z=moment_bank(keys,{(D,0,0):1},1)
    assert all(contains(v,q) for v,q in zip(z,[Q(1,2),Q(1,8),Q(1,4),0]))
    v=moment_bank([E,(1,1,1,1)],{(D,D,D//2):1},1)
    d=(2*D)**2-3*(D//2)**2
    assert contains(v[0],Q(D*D,d)) and contains(v[1],Q(D*D,d)*3*Q(-(D//2)*(D//2),d)**2)
    # Constant, zero and nonconstant G on P=constant vector. All Q exterior retained.
    N0=[[Q(1)]]
    B=exterior([[pt(2)]],[[pt(4)]],N0,pt(1));assert B==[[ZERO]]
    assert exterior([[ZERO]],[[ZERO]],N0,pt(1))==[[ZERO]]
    f=moment_bank([E],{(D,0,0):1},1)[0];f2=moment_bank([E],{(2*D,0,0):1},1)[0]
    B=exterior([[f]],[[f2]],N0,pt(1));assert contains(B[0][0],Q(1,3)-Q(1,4)) and B[0][0][0]>0
    assert not contains(exterior([[f]],[[mul(f,f)]],N0,pt(1))[0][0],Q(1,12))
    # Finite P alone falsely erases cross coupling, so it cannot satisfy true toy B.
    assert exterior([[f]],[[mul(f,f)]],N0,pt(1))[0][0][1]<B[0][0][0]
    reject(lambda:moment_bank([E],{(-D,0,0):1},1))
    reject(lambda:exterior([[ZERO,pt(1)],[ZERO,ZERO]],[[ZERO,ZERO],[ZERO,ZERO]],[[Q(1),0],[0,Q(1)]],pt(1)))
    pi,gamma=constants(Q(4));assert Q(314159265358979323846,10**20)<Q(pi[0],S)<Q(pi[1],S)<Q(314159265358979323847,10**20)
    assert Q(2256758334191025,10**15)<Q(gamma[0],S)<Q(gamma[1],S)<Q(2256758334191026,10**15)
    _,g1=constants(Q(1));assert g1[1]<gamma[0] and Q(1128379167095512,10**15)<Q(g1[0],S)<Q(g1[1],S)<Q(1128379167095513,10**15)
    assert D==6144 and D//2==3072
    # High degree sixteen and denominator power nine: independent factorial moments.
    zz=moment_bank([(16,0,0,0),(8,0,8,0),(7,7,1,1)],{(0,0,0):1},1)
    assert contains(zz[0],Q(2027025,256)) and contains(zz[1],Q(11025,256)) and contains(zz[2],0)
    # Cross covariance has odd X count in each axis but even total, exact sqrt3 parity.
    zz=moment_bank([(7,7,1,1)],{(D,D,D//2):1},1)
    det=(2*D)**2-3*(D//2)**2
    xx=Q((D//2)*2*D,det);xy=Q(-(D//2)*(D//2),det)
    # E[X^7 Y] = 105 E[X²]^3 E[XY], each axis. Two sqrt3 factors => 3.
    assert contains(zz[0],Q(D*D,det)*11025*xx**6*xy**2*3)
    e=expneg(1,1);assert Q(3678794411714423,10**16)<Q(e[0],S)<Q(e[1],S)<Q(3678794411714424,10**16)
    assert expneg(0,1)==pt(1)
    assert ld([[pt(2),pt(1)],[pt(1),pt(2)]])['pass_']
    assert not ld([[pt(1),pt(2)],[pt(2),pt(1)]])['pass_']
    # Reauthenticate inherited primitive multiplicity only, no target moments nor beta.
    # Unrelated tiny intervals only; actual grouped target nodes are not enumerated prelock.
    ns=[(1,1),(3,2)];raw=primitives(ns);one,two=maps(raw);validate_maps(raw,one,two)
    assert raw[0]==(4,0,0,1) and raw[3]==(4*13,0,0,2)
    for j,w in ns:
        a=j-w;h=a*a+a*j+j*j
        assert Q(a*a,1024)<Q(h,3072)<Q(j*j,1024)
        assert Q(h,3072)==(Q(j,32)**3-Q(a,32)**3)/(3*Q(w,32))
    bad=two.copy();bad[next(iter(bad))]-=1;reject(lambda:validate_maps(raw,one,bad))
    bad=two.copy();bad.pop(next(iter(bad)));reject(lambda:validate_maps(raw,one,bad))
    # Incorrect unordered multiplicity/one orientation must fail.
    bad=Counter()
    for i,(a,b,c,w) in enumerate(raw):
        for d,e,f,v in raw[i:]:bad[a+d,b+e,abs(c+f)]+=w*v
    reject(lambda:validate_maps(raw,one,bad))
    print("PASS generic raising, angular/reflection/closure, exact independent metric, degree16/power9 toy and signed sqrt3 covariance, constant/zero/nonconstant exterior, omitted moment, determinants, malformed Gram/basis controls, pi/exp, LDL, unrelated generic mean-square Jensen intervals and ordered grouping; no target census, moments, beta or gate")
def source_claim():
    p=Path(__file__).resolve().parent
    assert hashlib.sha256((p/'DESIGN.md').read_bytes()).hexdigest()=="beb26d9e441a6c64b34d0b18c1f8df153477e4e9cff83153eed80e1fd8e325ae"
    assert hashlib.sha256((p/'CLAIM-AUDIT.json').read_bytes()).hexdigest()=="8eb0c59ccea0ec7fae575580f09cf84d5ba54e0a192b9feeb0716350747f7b91"
    a=json.loads((p/'CLAIM-AUDIT.json').read_text());assert a['head']=="aba4f6350657edbe4da91bcce4379159dd538aaa" and not a['issues'] and a['counts']['new claim OK']==1
    assert hashlib.sha256((p/'PROSPECTIVE-FINAL.sha256').read_bytes()).hexdigest()=="97c93b728dd7149c5d3adf742c04fa07fd2e93e3bc5062c79c94b2be2c538932"
    def gitblob(f):
        v=f.read_bytes();return hashlib.sha1(b'blob '+str(len(v)).encode()+bytes([0])+v).hexdigest()
    for f in (p/'sources').iterdir():assert gitblob(f)==f.name
    assert gitblob(p/'official-main.json')==gitblob(p/'official-pin.json')=="26458c49d65b292ee3d36161c95946705406d585"
    official=json.loads((p/'official-main.json').read_text(),parse_float=Q)
    assert official['model']=='QDot2D' and official['lattice']=='harmonic' and official['boundary']=='O' and official['n_sites']==3
    assert official['params']=={'omega':Q(88889,200000),'N_up':2,'N_dn':1} and official['instance_id']=='QDot2D/harmonic_3_O_2_1_w0.444445'
    assert gitblob(p/'CLAIM.md')=="897e4db893e002c20362186e03355a5b84cb597d"
def target():
    source_claim()
    assert os.sched_getaffinity(0)=={0} and 0<resource.getrlimit(resource.RLIMIT_AS)[0]<=1073741824
    assert 0<resource.getrlimit(resource.RLIMIT_CPU)[0]<=900 and 0<resource.getrlimit(resource.RLIMIT_FSIZE)[0]<=134217728
    generic()
    # Actual archived physical pseudo ray upper redivision, no new trial.
    omega=Q(88889,200000)
    old=json.loads(Path('sources/e551ced6a32f3734d7d1dfe3efdcbb2bdbdabb5f').read_text())['ray']
    N=list(map(int,old['N']));H=list(map(int,old['H']));assert N[0]>0 and H[0]>0
    raylo=omega*(1+Q(H[0],N[1]));rayhi=omega*(1+Q(H[1],N[0]))
    rayticks=(raylo*10**15).__floor__(),(rayhi*10**15).__ceil__()
    assert list(rayticks)==list(map(int,old['ticks'])) and rayticks[1]==3359895401041386
    assert Q('3.582807502320342')>Q(rayticks[1],10**15)
    write_record("PSEUDO-UPPER.json",dict(interval=(raylo,rayhi),ticks=rayticks,spin_doublet_floor="3.582807502320342"))
    raw=primitives(nodes());one,two=maps(raw);signed,folded=validate_maps(raw,one,two,actual=True)
    signed_products=Counter()
    for (a,b,c),v in signed.items():
        for (d,e,f),w in signed.items():signed_products[a+d,b+e,c+f]+=v*w
    assert sum(signed_products.values())==589824
    
    pi,gamma=constants(omega)
    mu=slope=ZERO
    for j,w in nodes():
        a=j-w;h=a*a+a*j+j*j
        t=mul(expneg(16*h,3072),pt(Q(3*w,32)))
        mu=add(mu,t);slope=add(slope,mul(t,pt(Q(h,3072))))
    mu=mul(mu,gamma);slope=mul(slope,gamma)
    delta=Q(3,16)
    condition=sub(pt(delta*omega/2),slope);assert condition[0]>0
    shells=[2,4,6,8];first_exterior=10
    exterior_shell_check(shells,first_exterior)
    reserve_relative=omega*(first_exterior+2)
    beta=add(pt(omega+(1-delta)*reserve_relative),add(mu,sc(slope,16)));free=pt(omega+reserve_relative)
    l=Q('3.360895401041386');assert beta[0]>pt(l)[1]
    out=dict(scale=S,pseudo_rayticks=rayticks,pseudo_ray=(raylo,rayhi),omega=omega,delta=delta,pi=pi,gamma=gamma,mu=mu,slope=slope,condition=condition,beta=beta,free=free,threshold=str(l),raw=raw,
             maps=[[(k,v) for k,v in sorted(mp.items())] for mp in (one,two)],signed=sorted(signed.items()),signed_products=sorted(signed_products.items()),blocks=[])
    write_record("BETA.json",dict(omega=omega,delta=delta,pi=pi,gamma=gamma,mu=mu,slope=slope,condition=condition,beta=beta,free=free,threshold=l,relative_shell=first_exterior))
    write_record("PRIMITIVES.json",dict(raw=raw,maps=out['maps'],signed=out['signed'],signed_products=out['signed_products']))
    for L in (0,2):
        bs,census=basis(shells,L);keys,pp=products(bs);N=metric(bs,keys,pp)
        mb1=moment_bank(keys,one,32);mb2=moment_bank(keys,two,1024)
        M=mat(len(bs),keys,pp,mb1);M2=mat(len(bs),keys,pp,mb2);B=exterior(M,M2,N,gamma)
        primary=gate(bs,N,M,B,gamma,beta,l,omega);diagnostic=gate(bs,N,M,B,gamma,free,l,omega)
        out['blocks'].append(dict(L=L,census=census,basis=[(n,occ,sorted(p.items())) for n,occ,p in bs],keys=keys,
            products=[(i,j,sorted(t.items())) for i,j,t in pp],N=N,bank1=mb1,bank2=mb2,M=M,M2=M2,B=B,primary=primary,free_diagnostic=diagnostic))
        write_record(f'BLOCK-L{L}.json',out['blocks'][-1])
    out['primary_status']='PASS' if all(b['primary']['ld']['pass_'] for b in out['blocks']) else 'NONWIN'
    write_record("RESULT.json",out)
if __name__=='__main__':
    if sys.argv[1:]==['--generic']: source_claim();generic()
    elif sys.argv[1:]==['--target-reviewed']:
        # No silent target invocation: separate prospective reviewer authorization required.
        authorization=Path('REVIEW-AUTHORIZATION.txt')
        assert authorization.is_file()
        assert hashlib.sha256(Path('PRELOCK.sha256').read_bytes()).hexdigest() in authorization.read_text()
        assert 'APPROVED-FIXED-AUTHOR' in authorization.read_text()
        target()
    else:raise SystemExit('exact --generic or separately authorized --target-reviewed')
