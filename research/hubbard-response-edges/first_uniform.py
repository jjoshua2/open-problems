"""Enclose the first crossing for every p in [-.35,-.30] by polynomial certificates."""
from fractions import Fraction as F
from math import factorial,comb
from sat_uniform import mul,add,scale,positive,val
from functools import lru_cache
import csv,sys
N=64
Q=10**21
DEG=12
DIGITS=15
def sub(a,b):return add(a,scale(-1,b))

def data():
    import numpy as np
    from first_nodes import reduced,N as count,Q as quantum
    assert count==N and quantum==10**15
    for tag,(_,_,X,Y,W,d) in zip(('s','q'),reduced()):
        a=np.concatenate([np.load(f'first_{tag}{i}.npz')['v'] for i in range(4)])
        assert a.shape==(N+1,len(W)) and a.dtype==np.int64 and a.max()<2**46 and a.min()>-2**46
        assert W.min()>0 and W.max()<=16 and d.min()>=0 and d.max()<=3
        def act(T):
            assert abs(T).sum(axis=1).max()<2**16
            b=(T@a.T).T
            assert not np.any(b%W)
            return b//W
        v=[x.astype(object) for x in (a,act(X),act(Y),a*(20*d))]
        w=[x*W.astype(object) for x in v]
        yield v,w

def gram(v,w):
    @lru_cache(None)
    def dot(l,r,i,j):
        return int(v[l][i]@w[r][j])
    def matrix(start,b):
        def entry(l,r):
            c=[0]
            for i in range(len(b)):
                for j in range(i if r==l else 0,len(b)):
                    t=dot(l,r,start+i,start+j)
                    if l==r and i!=j:t*=2
                    c=add(c,scale(t,mul(b[i],b[j])))
            return c
        return {(l,r):entry(l,r) for l in range(4) for r in range(l,4)}
    return matrix

def lagrange(j,start,m):
    for i in range(m+1):
        p=[(-1)**(m-i)*comb(m,i)]
        for h in range(m+1):
            if h!=i:p=mul(p,[j-start-h,1])
        yield p

def stats(g,T,U,den):
    # Scaled H v = C1 Xv + C2 Yv + C3 Zv where X=20T0, Y=20(T1-T0), Z=20D.
    top=80*N*N*den
    a={1:[top],2:scale(top//N,T),3:scale(top//den,U)}
    mean=add(*(mul(a[i],g[0,i]) for i in a))
    sq=add(*(scale(1 if i==j else 2,mul(a[i],a[j],g[i,j])) for i in a for j in a if j>=i))
    return g[0,0],mean,sq

def interval(i,forms,guide,m,digits):
    start=max(0,min(i-m//2,N-m))
    basis=list(lagrange(i,start,m))
    den=factorial(m)*Q
    assert den%10**digits==0
    eps=den//10**digits
    U=add(*(scale(guide[start+j],b) for j,b in enumerate(basis)))
    T=[i,1]
    L=add([2*den],scale(2*den//N,T))
    H=add([4*den],scale(3*den//N,T))
    A=add(U,[-eps]);B=add(U,[eps])
    bot=add([2*den],scale(den//N,T))
    top=add([7*den//2],scale(3*den//(2*N),T))
    M=20*80*N*N*den
    margins={}
    def prove(test,p):
        x=positive(p)
        assert x>0,(i,test,x)
        margins[test]=x
    prove('left',sub(A,L))
    prove('right',sub(top,B))
    # Scale C = -12 + (23-3t)(U-2-t)/80 to the same units as H.
    def sep(u):return add([-12*M],scale(20*N,mul(sub([23*N],scale(3,T)),sub(u,bot))))
    g=[f(start,basis) for f in forms]
    def trials(u,side):
        c=sep(u)
        r=[stats(v,T,u,den) for v in g]
        for j,(w,x,y) in enumerate(r):
            prove(f'gap{side}{j}',sub(mul(sub(c,[M//100]),w),x))
            prove(f'variance{side}{j}',sub(scale(M*M//10**10,mul(w,w)),sub(mul(w,y),mul(x,x))))
        # State a wins by Rayleigh against the Temple lower bound on b.
        (wa,xa,_),(wb,xb,yb)=r[::1 if side=='a' else -1]
        prove(f'order{side}',sub(mul(wa,sub(mul(c,xb),yb)),mul(xa,sub(mul(c,wb),xb))))
    trials(A,'a');trials(B,'b')
    w,z=[a[0,0] for a in g]
    prove('norm0',w);prove('norm6',z)
    # Trial slopes by Feynman-Hellmann. Only the expectations are used.
    prove('D0',sub(scale(5,g[0][0,3]),scale(21,w)))
    prove('D6',sub(scale(18,z),scale(5,g[1][0,3])))
    prove('Tgap',sub(sub(mul(w,g[1][0,2]),mul(z,g[0][0,2])),scale(2,mul(w,z))))
    # The trial through the left bracket also wins at L, and similarly at H.
    cl=add([-12*M],scale(M//(4*N),T))
    ch=add([-1152*(M//100)],scale(22*(M//(100*N)),T))
    prove('low',sub(mul(cl,w),stats(g[0],T,L,den)[1]))
    prove('high',sub(mul(ch,z),stats(g[1],T,H,den)[1]))
    r=dict(interval=i,numer=' '.join(map(str,U)),denom=den,digits=digits)
    return r,margins

def refine(v):
    # Intersect exact affine Rayleigh quotients at each grid node.
    clean=[]
    for i in range(N+1):
        def step(vw):
            v,w=vw
            a,b,c,d=[x[i] for x in v]
            x=w[0][i]
            return F(int(x@(N*b+i*c)),int(x@a)*N*20),F(int(x@d),int(x@a)*20)
        (a,b),(c,d)=map(step,v)
        clean.append(round((c-a)*Q/(b-d)))
    return clean

def run(m,digits):
    if not __debug__:raise RuntimeError('Assertions required')
    from analyze import save
    import time
    start=time.perf_counter()
    vw=list(data())
    fs=[gram(v,w) for v,w in vw]
    assert len(fs)==2
    with open('first_guide.txt') as f:guide=list(map(int,f))
    clean=refine(vw)
    assert len(guide)==N+1
    print('largest guide correction in 1e-15 units',float(max(abs(a-F(b,10**6)) for a,b in zip(guide,clean))),flush=True)
    guide=clean
    curves=[];proofs=[]
    for i in range(N):
        row,signs=interval(i,fs,guide,m,digits)
        p=list(map(int,row['numer'].split()))
        assert F(sum(p),row['denom'])==F(guide[i+1],Q)
        assert F(p[0],row['denom'])==F(guide[i],Q)
        curves.append(row)
        proofs.append(dict(interval=i,**{t:x.bit_length() for t,x in signs.items()}))
        if i%8==0:print('interval',i,'tests',len(signs),'seconds',round(time.perf_counter()-start,2),flush=True)
    print('all positive, degree',m,'absolute radius 1e-'+str(digits),'total signs',N*len(signs))
    save('first_cert.csv',proofs)
    save('first_functions.csv',curves)
def bracket(p):
    g=N*(20*F(p)+7)
    if not 0<=g<=N:raise ValueError('outside certified interval')
    i=min(int(g),N-1)
    with open('first_functions.csv') as f:row=list(csv.DictReader(f))[i]
    assert int(row['interval'])==i
    z=val(list(map(int,row['numer'].split())),g-i)/int(row['denom'])
    eps=F(1,10**int(row['digits']))
    return z-eps,z+eps

if __name__=='__main__':
    if len(sys.argv)==1:run(DEG,DIGITS)
    else:
        from decimal import Decimal,localcontext,ROUND_FLOOR,ROUND_CEILING
        with localcontext() as ctx:
            ctx.prec=24
            def dec(x,mode):
                ctx.rounding=mode
                return Decimal(x.numerator)/Decimal(x.denominator)
            for p in sys.argv[1:]:
                a,b=bracket(p)
                print(p,dec(a,ROUND_FLOOR),dec(b,ROUND_CEILING))
