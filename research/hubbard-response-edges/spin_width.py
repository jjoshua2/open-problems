"""Transfer value enclosures to derivatives using a spectral disk and rational interpolation."""
from fractions import Fraction as F
from math import factorial
from first_uniform import N,Q,DEG,lagrange,gram,data,scale,sub,add,mul,positive,stats
import csv

def coefficients():
    with open('first_functions.csv') as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==N==64 and DEG==12
    return rows

def spectral_tests():
    import numpy as np
    from first_nodes import reduced
    from sat_uniform import bracket
    from analyze import save
    fs=[gram(v,w) for v,w in data()]
    signs=[]
    for i,row in enumerate(coefficients()):
        assert int(row['interval'])==i and int(row['digits'])==15
        p=list(map(int,row['numer'].split()))
        den=int(row['denom'])
        assert den==Q*factorial(DEG) and den%10**15==0
        eps=den//10**15
        T=[i,1];M=20*80*N*N*den
        l=add([2*den],scale(den//N,T))
        start=max(0,min(i-DEG//2,N-DEG))
        b=list(lagrange(i,start,DEG))
        gs=[f(start,b) for f in fs]
        w,z=[g[0,0] for g in gs]
        def verify(a):
            v=positive(a)
            assert v>0,i
            return v.bit_length()
        res=dict(interval=i)
        for side,u in [('left',add(p,[-eps])),('right',add(p,[eps]))]:
            c=add([-12*M],scale(20*N,mul(sub([23*N],scale(3,T)),sub(u,l))))
            assert M%1000==0
            for j,g in enumerate(gs):
                norm,mean,_=stats(g,T,u,den)
                res[side+str(j)]=verify(sub(mul(sub(c,[48*M//1000]),norm),mean))
        D=sub(mul(z,gs[0][0,3]),mul(w,gs[1][0,3]))
        res['D_difference']=verify(sub(scale(1000,D),scale(20*91,mul(w,z))))
        signs.append(res)
    save('spin_width.csv',signs)
    print('all',len(signs)*5,'gap and double occupancy signs positive',flush=True)
    import gc
    del fs,gs
    gc.collect()
    # In block 6 at saturation R = 20 (H - F). R_x = Y - 4, R_U = 20 D.
    _,_,X,Y,W,k=next(t for t in reduced() if t[0]==6)
    for j,v,s in [(0,np.load('sat_vec0.npz')['v'][0],F(377,100)),
                  (1,np.load('sat_vec2.npz')['v'][-1],F(791,100))]:
        assert len(v)==len(k) and v.dtype==np.int64 and int(v.max())<2**46 and int(v.min())>-2**46
        def dot(x,y):return sum(int(t)*int(u) for t,u in zip(x,y))
        a=dot(v,W*v)
        y=F(dot(v,Y@v),a)-4
        d=F(dot(v,20*k*W*v),a)
        x=F(dot(v,X@v),a)+228
        assert -((x+j*y)/d)==bracket(F(j-7,20))[0]
        err=2*(28+60*s)
        assert err**2*F(60,10**14)<(y+s*d)**2
        assert (-1 if j==0 else 1)*(y+s*d)>0
        print('saturation endpoint',j,'trial slope',float(-y/d),'threshold numerator',float(y+s*d),flush=True)

def derivative_proof():
    # Independent of a numerical eigensolver. All quantities in x=20p+7 units.
    R=F(3,1000);h=R/8
    assert 2*h<1/F(N)
    for row in coefficients():
        p=[F(u)/int(row['denom']) for u in row['numer'].split()]
        assert len(p)==13
        def diff(p):return [N*j*c for j,c in enumerate(p) if j]
        a=diff(p);b=diff(a)
        assert sum(abs(c)*(1+N*R)**i for i,c in enumerate(a))<F('2.1')
        assert a[0]+sum(min(u,0) for u in a[1:])>F('1.485')
        assert sum(abs(u) for u in a)<F('2.028')
        assert b[0]-sum(abs(u) for u in b[1:])>F('.427')
        assert sum(abs(u) for u in b)<F('.675')
    gap=F('.048');diffD=F('.091')-12*F(1,10**5)/gap
    assert diffD>F('.088')
    # Riesz circle, Taylor truncation and one-sided derivative recovery.
    B=F(24,20)+3*F('2.1')
    assert B*R<gap/2
    tail=2*B*R*(h/R)**17/(1-h/R)
    r=[0,961,3806,8427,14645,22221,30866,40245,50000,59755,69134,77779,85355,91573,96194,99039,100000]
    nodes=[h*i/100000 for i in r]
    assert len(set(nodes))==17 and min(nodes)==0 and max(nodes)==h
    weights=[]
    for a in nodes:
        q=[F(1)]
        for b in nodes:
            if b!=a:q=mul(q,[-b/(a-b),1/(a-b)])
        weights.append([q[1],2*q[2]])
    for j in range(17):
        for k in [1,2]:
            assert sum(w[k-1]*t**j for w,t in zip(weights,nodes))==(factorial(j) if j==k else 0)
    e=6*F(1,10**15)+tail
    d1,d2=[sum(abs(w[k]) for w in weights)*e for k in (0,1)]
    err=d1/diffD
    # Sum of two differences in inverse-gap quadratic forms, one per block.
    shift=4*(2*B*3*err+9*err**2)/gap
    curvature=(d2+shift)/diffD
    print('gap lower',float(gap),'D-gap lower',float(diffD),'Taylor tail bound',float(tail))
    print('f derivative errors',float(d1),float(d2),'U slope and curvature errors',float(err),float(curvature))
    assert err<F('.000001') and curvature<F('.057')
    assert F('1.485')-err>F('1.48') and F('2.028')+err<F('2.03')
    assert F('.427')-curvature>F('.37') and F('.675')+curvature<F('.74')
    print('U1 slope in (1.48,2.03), curvature in (.37,.74) for x=20p+7')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    derivative_proof()
    spectral_tests()
