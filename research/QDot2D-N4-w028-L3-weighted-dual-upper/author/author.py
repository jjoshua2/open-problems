"""Exact full weighted inverse angular norm: Rodrigues and Cartesian Gaussian phase contraction."""
from fractions import Fraction as F
from math import factorial,comb,lcm,gcd,isqrt
from collections import defaultdict
from pathlib import Path
from functools import lru_cache
import time,resource,os,sys,json,hashlib,subprocess,traceback
START=float(os.environ['QDOT_START']);CPU=6
def need(c,m):
    if not c:raise ValueError(m)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def dump(p,v):
    p=Path(p);tmp=p.with_suffix(p.suffix+'.new');tmp.write_text(json.dumps(v,sort_keys=True,separators=(',',':'))+'\n');tmp.replace(p)
def rsrc():
    return dict(wall=time.monotonic()-START,RSS_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,scratch=sum(p.stat().st_size for p in Path('.').rglob('*') if p.is_file()),affinity=sorted(os.sched_getaffinity(0)))
def guard():
    r=rsrc();need(r['affinity']==[CPU] and r['wall']<885 and r['RSS_KiB']<=1048576 and r['scratch']<=128*1024**2,'resource cap')
def log(s):print(s,flush=True)
def plus(*ps):
    d=defaultdict(int)
    for P in ps:
        for k,v in P.items():d[k]+=v
    return {k:v for k,v in d.items() if v}
def sc(P,c):return {k:v*c for k,v in P.items() if v*c}
def mul(P,Q):
    d=defaultdict(int)
    for k,v in P.items():
        for l,w in Q.items():d[tuple(a+b for a,b in zip(k,l))]+=v*w
    return {k:v for k,v in d.items() if v}
def powp(P,n):
    R={(0,0,0):1}
    for _ in range(n):R=mul(R,P)
    return R
def var(i):return {tuple(int(i==j) for j in range(3)):1}
X,Y,Z=map(var,range(3));V={(3,0,0):1,(1,2,0):-1}
VAR=(1,3,6)
def lin(vals):return {tuple(int(i==j) for j in range(3)):v for i,v in enumerate(vals) if v}
def cov(p,q):return sum(a*b*c for a,b,c in zip(p,q,VAR))
def exact_int(P):
    D=lcm(*(F(v).denominator for v in P.values())) if P else 1
    return {k:int(v*D) for k,v in P.items()},D
def combine(A,DA,B,DB):
    D=lcm(DA,DB)
    if D!=DA:A={k:v*(D//DA) for k,v in A.items()}
    factor=D//DB
    for k,v in B.items():A[k]=A.get(k,0)+v*factor
    return A,D
def reduce(A,D):
    A={k:v for k,v in A.items() if v};g=gcd(D,*map(abs,A.values()))
    return ({k:v//g for k,v in A.items()},D//g) if g>1 else (A,D)
def decomposition(p):
    need(cov(p,p)==1,'pair variance')
    u=[p[i]*VAR[i] for i in range(3)];P=lin(p)
    xp=plus(X,sc(P,-u[0]));yp=plus(Y,sc(P,-u[1]))
    W=[]
    for m in range(4):
        q=sc(powp(xp,3-m),comb(3,m)*u[0]**m)
        for i in (0,1):
            j=m-i
            if 0<=j<=2:
                q=plus(q,sc(mul(powp(xp,1-i),powp(yp,2-j)),-comb(2,j)*u[0]**i*u[1]**j))
        W.append(mul(powp(P,m),q))
    need(plus(*W)==V,'decomposition identity')
    # harmonic perpendicular dependence: directional covariance derivative of
    # each Q_m vanishes; W_m phase m relative to pair p.
    for m in range(4):
        q=sc(powp(xp,3-m),comb(3,m)*u[0]**m)
        for i in (0,1):
            j=m-i
            if 0<=j<=2:q=plus(q,sc(mul(powp(xp,1-i),powp(yp,2-j)),-comb(2,j)*u[0]**i*u[1]**j))
        der=defaultdict(F)
        for k,v in q.items():
            for i in range(3):
                if k[i]:
                    a=list(k);a[i]-=1;der[tuple(a)]+=v*k[i]*u[i]
        need(not any(der.values()),'perpendicular derivative')
    return W
@lru_cache(None)
def jac(n,a,b):
    return tuple((-1)**j*comb(n+a,n-j)*comb(n+a+b+j,j) for j in range(n+1))
@lru_cache(None)
def h(n,a,b):
    return F(factorial(n+a)*factorial(n+b),(2*n+a+b+1)*factorial(n)*factorial(n+a+b))
@lru_cache(None)
def I(n,a,b):
    x=F(2*a+1,2);q=b+n+1
    beta=F(factorial(q-1))
    for j in range(q):beta/=x+j
    rising=F(1)
    for j in range(n):rising*=F(2*j+1,2*(j+1))
    return rising*beta
@lru_cache(None)
def gauss(k):
    return factorial(k[0])*factorial(k[1])*factorial(k[2])*3**k[1]*6**k[2]
def holnorm(P):
    return sum(v*v*gauss(k) for k,v in P.items())
def radpoly(k):
    return {(i,j,k-i-j):factorial(k)//(factorial(i)*factorial(j)*factorial(k-i-j))*6**i*2**j for i in range(k+1) for j in range(k-i+1)}
RAD=[radpoly(k) for k in range(12)]
def pair_projection(n,p,W):
    P,DP=exact_int(lin(p));powers=[powp(P,j) for j in range(n+1)];A={};D=1
    for j in range(n+1):
        T=plus(*(sc(W[m],I(n,m,4-m)/h(n,m,4-m)*jac(n,m,4-m)[j]) for m in range(4)))
        Ti,DT=exact_int(T)
        if not Ti:continue
        H=mul(Ti,powers[j]);anti=powers[j];R=RAD[n-j];C=defaultdict(int)
        for (a,b,c),v in H.items():
            for (i,k,l),w in anti.items():
                z=v*w
                for (r,s,t),x in R.items():
                    C[a+r,b+s,c+t,i+r,k+s,l+t]+=z*x
        A,D=combine(A,D,C,DT*DP**(2*j)*6**(n-j))
    return reduce(A,D)
def harmonic(P):
    out=defaultdict(int)
    for k,v in P.items():
        for i in range(3):
            if k[i] and k[i+3]:
                a=list(k);a[i]-=1;a[i+3]-=1;out[tuple(a)]+=v*k[i]*k[i+3]*VAR[i]
    return not any(out.values())
@lru_cache(None)
def transxy(a,b):
    q=defaultdict(int)
    for i in range(a+1):
        for j in range(b+1):
            q[i+j]+=comb(a,i)*comb(b,j)*3**j*(-1)**(b-j)
    return tuple((k,v) for k,v in q.items() if v)
def alternating(P):
    need(all((k[0]+k[3])%2 for k in P),'swap12 sign')
    # swap23: (x,y)->((x+y)/2,(3x-y)/2), z unchanged.
    group=defaultdict(int)
    for k,v in P.items():
        a,b,c,d,e,f=k
        for i,x in transxy(a,b):
            for j,y in transxy(d,e):
                group[i,a+b-i,c,j,d+e-j,f]+=v*x*y
    for k in set(P)|set(group):
        den=2**(k[0]+k[1]+k[3]+k[4])
        need(group.get(k,0)==-P.get(k,0)*den,'swap23 sign')
def norm6(P,D):
    groups=defaultdict(list)
    for k,v in P.items():
        groups[tuple(k[i]-k[i+3] for i in range(3))].append((k,v))
    total=0
    for Q in groups.values():
        for i,(a,x) in enumerate(Q):
            for j,(b,y) in enumerate(Q[:i+1]):
                k=tuple(a[l]+b[l+3] for l in range(3))
                total+=x*y*gauss(k)*(1 if i==j else 2)
    need(total>=0,'nonnegative phase norm');return F(total,D*D)
def encode(P):return [[*k,str(v)] for k,v in sorted(P.items())]
def poly1_mul(A,B):
    d=[0]*(len(A)+len(B)-1)
    for i,a in enumerate(A):
        for j,b in enumerate(B):d[i+j]+=a*b
    return d
def tail_ratio_proof():
    rec=[]
    for a in range(4):
        b=4-a
        right=[1]
        for term in ([8,1],[27,2],[27,2],[21,2],[9+a,1],[14,1]):right=poly1_mul(right,term)
        left=[1]
        for term in ([17,2],[17,2],[9+b,1],[23,2],[13,1],[13,1]):left=poly1_mul(left,term)
        d=[x-y for x,y in zip(right,left)]
        need(all(v>=0 for v in d),'ratio polynomial coefficients')
        rec.append(d)
    return rec
def floor_root(c2):
    S=10**30;k=isqrt(3*S*S);cglo=6*F(k,S)+F(3,16);cghi=6*F(k+1,S)+F(3,16)
    mulo=F(316,21)-cghi;muhi=F(316,21)-cglo;need(mulo>0,'mu positive')
    e5=F('11.465695766485468');omega=F(7,25)
    def fun(r):return 2*r*(r-e5)**2-mulo*mulo/omega
    lo=e5;hi=e5+20;need(fun(lo)<0<fun(hi),'root bracket')
    for _ in range(140):
        m=(lo+hi)/2
        if fun(m)<=0:lo=m
        else:hi=m
    need(fun(lo)<=0<=fun(hi),'root directed')
    ideal=omega*(1+lo)-muhi**2/96;physical=ideal-c2
    full=min(physical,F('3.81625649'));S=10**15
    return dict(mu_lower=str(mulo),mu_upper=str(muhi),root_lower=str(lo),root_upper=str(hi),ideal_floor=str(F((ideal*S).__floor__(),S)),
       physical_lower_exact=str(full),physical_lower_tick=str(F((full*S).__floor__(),S)),margin_exact=str(full-F('3.714488556990680')),
       material_pass=full>=F('3.715488556990680'))
def reject(fn):
    try:fn()
    except ValueError:return
    raise ValueError('negative control unexpectedly accepted')
def check_bank(bank,labels,weight):
    need(list(bank)==list(range(1,12)),'fixed low bank')
    need(len(labels)==len(set(labels))==6,'six pair source aggregate')
    need(len(weight)==4 and all(x>=0 for x in weight) and sum(weight)==1,'tail nonnegative complete weights')
def generic_controls():
    need(jac(0,2,3)==(1,) and jac(1,2,3)==(3,-7),'Jacobi orientation')
    need(I(0,0,1)==F(4,3) and h(0,0,1)==F(1,2),'beta generic')
    # Rodrigues integral cross-check by literal polynomial expansion.
    for a,b in [(0,2),(2,1),(1,3)]:
        for n in range(5):
            def beta(x,q):
                z=F(factorial(q-1))
                for j in range(q):z/=x+j
                return z
            need(sum(c*beta(F(2*(a+j)+1,2),b+1) for j,c in enumerate(jac(n,a,b)))==I(n,a,b),'Rodrigues literal')
    need(harmonic({(3,0,0,0,0,0):1}),'generic hol harmonic')
    p={(1,0,0,0,1,0):1,(0,1,0,1,0,0):-1}
    need(harmonic(p) and norm6(p,1)==6,'generic phase cancellation/norm')
    need(cov((F(1,2),F(1,6),F(1,3)),(F(3,2),F(-1,2),0))==F(1,2),'negative old correlated chart')
    ratio=tail_ratio_proof();need(ratio[0]==[828013,425595,85896,8522,416,8,0],'tail frozen coefficients')
    check_bank(range(1,12),range(6),[F(1,4)]*4)
    reject(lambda:check_bank(range(1,11),range(6),[F(1,4)]*4))
    reject(lambda:check_bank(range(1,12),range(5),[F(1,4)]*4))
    reject(lambda:check_bank(range(1,12),range(6),[F(-1,4),F(3,4),F(1,4),F(1,4)]))
    reject(lambda:need(norm6(p,1)==3,'omitted phase group'))
    r=floor_root(F(0));need(F(r['ideal_floor'])>=F('3.744085251178476'),'old root control')
    dump('CONTROLS.json',dict(status='PASS',ratio=ratio,old_root=r,negative_chart='nonorthogonal rejected'))
def main():
    guard();subprocess.run(['sha256sum','-c','PRELOCK.sha256'],check=True)
    need(sha('DESIGN.md')=='88bc9b90a62458c3f8328f602d693456873caf052fd4ad2deb6b64394d8b81e4','design pin')
    need(sha('POST-AUDIT.json')=='43d5df273d1cfa11893b5caaa3662c0dcdacc9adff5b01f2272679df7763cdc6','audit pin')
    need(sha('prospective-peer/FINAL.sha256')=='e17d81c6dad3d6323cd6e42a0bdca608efb4406a04e5ad42daea928e1a6d5860','review pin')
    src=json.load(open('inputs/official.json'));need(src['instance_id']=='QDot2D/harmonic_4_O_3_1_w0.28','source')
    generic_controls();Path('CONTROL-PRELOCK.sha256').write_text(sha('CONTROLS.json')+'  CONTROLS.json\n'+sha('PRELOCK.sha256')+'  PRELOCK.sha256\n')
    guard();log('generic controls frozen')
    # Exact literal six physical pair forms; all Gaussian unit variance.
    pairs=[(F(1),F(0),F(0)),(F(1,2),F(1,2),F(0)),(F(-1,2),F(1,2),F(0)),(F(1,2),F(1,6),F(1,3)),(F(-1,2),F(1,6),F(1,3)),(F(0),F(-1,3),F(1,3))]
    need(len(pairs)==len(set(pairs))==6 and all(cov(p,p)==1 for p in pairs),'six actual pairs')
    need(holnorm(V)==24,'Gaussian V norm')
    W=[decomposition(p) for p in pairs];weights=[[F(holnorm(v),24) for v in ws] for ws in W]
    need(all(sum(w)==1 for w in weights),'weights normalization')
    for w in weights:check_bank(range(1,12),range(len(pairs)),w)
    dump('PAIR-DECOMP.json',[dict(pair=list(map(str,p)),W=[encode(v) for v in ws],weights=list(map(str,w))) for p,ws,w in zip(pairs,W,weights)])
    dump('JACOBI.json',[dict(n=n,m=m,I=str(I(n,m,4-m)),h=str(h(n,m,4-m)),coeff=list(jac(n,m,4-m))) for n in range(13) for m in range(4)])
    low=F(0);per=[]
    for n in range(12):
        A={};D=1
        for i,(p,ws) in enumerate(zip(pairs,W)):
            q,d=pair_projection(n,p,ws)
            A,D=combine(A,D,q,d);guard()
        A,D=reduce(A,D)
        need(all(sum(k[:3])==n+3 and sum(k[3:])==n for k in A),'degree')
        need(harmonic(A),'complex harmonic')
        alternating(A)
        if n==0:
            expected={k+(0,0,0):F(v)*F(316,21) for k,v in V.items()}
            need({k:F(v,D) for k,v in A.items()}==expected,'inherited mean')
        gn=norm6(A,D);sphere=gn*F(factorial(5),24*factorial(5+2*n))
        cn=F(0) if n==0 else sphere/F(4*n*(n+5));low+=cn
        name=f'w{n:02d}.json';dump(name,dict(n=n,denominator=str(D),polynomial=encode(A),gaussian_norm=str(gn),sphere_ratio=str(sphere),dual_component=str(cn)))
        per.append(dict(n=n,terms=len(A),hash=sha(name),gaussian=str(gn),sphere=str(sphere),dual=str(cn)))
        if n==1:need(cn>=F(250,22869),'corrected old one direction lower')
        guard();log(f'complete n={n}, terms={len(A)} wall={rsrc()["wall"]:.2f}s')
    tailpairs=[]
    for p,w in zip(pairs,weights):
        a12=[I(12,m,4-m)**2/(h(12,m,4-m)*h(0,m,4-m)*4*12*17) for m in range(4)]
        val=sum(x*y for x,y in zip(w,a12))*F(144,11)
        tailpairs.append(dict(pair=list(map(str,p)),a12=list(map(str,a12)),weights=list(map(str,w)),upper=str(val)))
    tail=6*sum(F(x['upper']) for x in tailpairs);upper=low+tail;need(upper>=low>=0,'dual bound')
    r=floor_root(upper)
    out=dict(low=str(low),tail=str(tail),upper=str(upper),c_gate=upper<=F(57,2000),tail_pairs=tailpairs,components=per,radial=r,resource=rsrc())
    dump('RESULT.json',out);guard();log('AUTHOR FINAL RESULT FROZEN')
if __name__=='__main__':
    try:main()
    except BaseException as e:
        traceback.print_exc();dump('FAILURE.json',dict(error=str(e),resource=rsrc()));sys.exit(1)
