"""Integer polynomial certificate for the full saturation curve. No eigensolver."""
from fractions import Fraction as F
from math import comb,gcd
N=64
import sys,csv

# Lists in increasing power order, local parameter s in [0,1].
def add(*ps):
    a=[0]*max(map(len,ps))
    for p in ps:
        for j,b in enumerate(p):a[j]+=b
    return a
def mul(a,*ps):
    for p in ps:
        r=[0]*(len(a)+len(p)-1)
        for j,x in enumerate(a):
            for k,y in enumerate(p):r[j+k]+=x*y
        a=r
    return a
def scale(c,p):return [c*x for x in p]
def val(p,s):
    z=0
    for x in reversed(p):z=z*s+x
    return z
def positive(p):
    # Minimum Bernstein coefficient, multiplied by a positive common factor.
    n=len(p)-1
    c=[comb(n,k) for k in range(n+1)]
    d=1
    for x in c:d=d*x//gcd(d,x)
    b=[sum(comb(i,k)*(d//c[k])*p[k] for k in range(i+1)) for i in range(n+1)]
    assert all(type(x) is int for x in b)
    return min(b)

def forms():
    import numpy as np
    from sat_curve import block,N as count
    assert N==count
    A,C,W,k,q=block()
    v=np.concatenate([np.load(f'sat_vec{i}.npz')['v'] for i in range(3)]).T.copy()
    assert v.shape==(len(k),N+1) and v.dtype==np.int64
    assert v.min()>-2**46 and v.max()<2**46 and max(W)<=16 and max(k)<=3
    for j in range(1,N+1):
        if sum(int(x)*int(y)*int(w) for x,y,w in zip(v[:,j-1],v[:,j],W))<0:v[:,j]*=-1
    def act(M):
        assert abs(M).sum(axis=1).max()<2**16
        a=M@v
        assert not np.any(a%W[:,None])
        a=a//W[:,None]
        assert a.min()>-2**57 and a.max()<2**57
        return a
    x=act(A)+228*v
    y=2*act(C)-act(A)-4*v
    z=20*k[:,None]*v
    # Check the derivative sign at the left endpoint with a large margin.
    assert sum(int(a)*int(w)*(int(b)+4*int(a)) for a,w,b in zip(v[:,0],W,y[:,0]))<0
    vs=[a.T.astype(object) for a in [v,x,y,z]]
    return vs,[a*W.astype(object) for a in vs]

def polynomials(start,vs,wvs,degree):
    # Global index g=0..N, local index j=0..degree. Multiply all
    # Lagrange basis polynomials by degree! to keep integer coefficients.
    nodes=range(start,start+degree+1)
    basis=[]
    for j in range(degree+1):
        f=[(-1)**(degree-j)*comb(degree,j)]
        for k in range(degree+1):
            if j!=k:f=mul(f,[-k,1])
        basis.append(f)
    def form(l,r):
        a=[0]
        for i,g in enumerate(nodes):
            for j,h in enumerate(nodes):
                if i>j and l==r:continue
                t=int(vs[l][g]@wvs[r][h])
                a=add(a,scale(t*(2 if l==r and i!=j else 1),mul(basis[i],basis[j])))
        return a
    # R'=N R. v.R'v=n+u*d, ||R'v||^2=a+u*b+u^2*c.
    t=[start,1]
    n=add(scale(N,form(0,1)),mul(t,form(0,2)))
    d=scale(N,form(0,3))
    a=add(scale(N*N,form(1,1)),scale(2*N,mul(t,form(1,2))),mul(t,t,form(2,2)))
    b=scale(2*N,add(scale(N,form(1,3)),mul(t,form(2,3))))
    c=scale(N*N,form(3,3))
    return n,d,a,b,c

def prove(degree=6,digits=14):
    from analyze import save
    if not __debug__:raise RuntimeError('Assertions required')
    vs,wvs=forms()
    rows=[];functions=[]
    last=None
    K=10**digits
    for i in range(N):
        start=max(0,min(i-degree//2+1,N-degree))
        if last!=start:
            polys=polynomials(start,vs,wvs,degree)
            last=start
        # Shift the polynomials from g-start to s=g-i.
        def shift(p):
            return [sum(comb(j,k)*p[j]*(i-start)**(j-k) for j in range(k,len(p))) for k in range(len(p))]
        n,d,a,b,c=map(shift,polys)
        L=scale(-1,n);H=add(scale(K,L),d);D=scale(K,d)
        above=add(scale(N,L),mul([-6*N-3*i,-3],d))
        # u=H/D= -n/d+1/K.  Multiply N <R'> - <R'^2> by D^2.
        margin=add(scale(N*K,mul(d,d,d)),scale(-1,mul(a,D,D)),
                   scale(-1,mul(b,H,D)),scale(-1,mul(c,H,H)))
        signs=[positive(x) for x in (d,above,margin)]
        assert min(signs)>0,(i,signs)
        if i:assert left==F(L[0],d[0])
        left=F(sum(L),sum(d))
        rows.append(dict(interval=i,min_den=signs[0],min_above=signs[1],min_residual=signs[2]))
        functions.append(dict(interval=i,numer=' '.join(map(str,L)),denom=' '.join(map(str,d)),digits=digits))
    print('Degree',degree,'intervals',N,'positive margins',3*N,'absolute enclosure width 1e-'+str(digits))
    save('sat_uniform.csv',rows);save('sat_functions.csv',functions)

def bracket(p):
    p=F(p);g=N*(20*p+7)
    if not 0<=g<=N:raise ValueError('p outside [-7/20,-3/10]')
    i=min(int(g),N-1)
    with open('sat_functions.csv') as f:r=list(csv.DictReader(f))[i]
    assert int(r['interval'])==i
    a,b=[val(list(map(int,r[k].split())),g-i) for k in ('numer','denom')]
    lo=a/b
    return lo,lo+F(1,10**int(r['digits']))
if __name__=='__main__':
    if len(sys.argv)==1:prove()
    else:
        from decimal import Decimal,localcontext,ROUND_FLOOR,ROUND_CEILING
        with localcontext() as ctx:
            ctx.prec=24
            for p in sys.argv[1:]:
                a,b=bracket(p)
                def dec(x,mode):
                    ctx.rounding=mode
                    return Decimal(x.numerator)/Decimal(x.denominator)
                print(p,dec(a,ROUND_FLOOR),dec(b,ROUND_CEILING))
