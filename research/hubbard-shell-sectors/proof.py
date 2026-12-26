"""Exact sign certificate for all U>0. Run Python with assertions enabled."""
from fractions import Fraction as F
from math import comb
from sectors import reduced
from functools import lru_cache
import json

def det(B):
    """Integer Bareiss determinant with row pivoting."""
    R=[[int(x) for x in row] for row in B]
    n=len(R)
    old=sign=1
    for i in range(n-1):
        if not R[i][i]:
            j=next((j for j in range(i+1,n) if R[j][i]),None)
            if j is None: return 0
            R[i],R[j]=R[j],R[i]
            sign=-sign
        a=R[i]
        pivot=a[i]
        for j in range(i+1,n):
            b=R[j]
            z=b[i]
            for k in range(i+1,n):
                q,r=divmod(b[k]*pivot-z*a[k],old)
                assert r==0
                b[k]=q
        old=pivot
    return sign*R[-1][-1]

def sign(x):return int(x>0)-int(x<0)
def expect(c,s):
    assert any(c) and all(sign(x) in [0,s] for x in c),(s,[(i,sign(x)) for i,x in enumerate(c) if sign(x)==-s][:8])

def reflect(c):
    """p(1-t), ascending powers."""
    return [(-1)**i*sum(comb(j,i)*c[j] for j in range(i,len(c))) for i in range(len(c))]

def test_interval(c,hi,s):
    """Sign on (0, hi], by mapping t = hi*z/(1+z)."""
    a,b=hi.numerator,hi.denominator
    N=len(c)-1
    d=[x*a**i*b**(N-i) for i,x in enumerate(c)]
    out=[sum(d[i]*comb(N-i,j-i) for i in range(j+1)) for j in range(N+1)]
    expect(out,s)
    assert sign(out[-1])==s
    return [next(i for i,x in enumerate(out) if x),sum(bool(x) for x in out)]

def interpolate(f,n):
    """Integer coefficients from n+1 samples, centered finite differences."""
    start=-n//2
    z=[f(x) for x in range(start,start+n+1)]
    c=[0]*(n+1)
    term=[1]
    fac=1
    for i in range(n+1):
        a,r=divmod(z[0],fac)
        assert not r
        for j,y in enumerate(term):c[j]+=a*y
        term=[x-(start+i)*y for x,y in zip([0]+term,term+[0])]
        z=[b-a for a,b in zip(z,z[1:])]
        fac*=i+1
    check=start-1
    assert sum(v*check**j for j,v in enumerate(c))==f(check)
    return c

# Separating curve E = -10 + N(t)/D(t), t = U/(7+U).
# Numbers were chosen in a numerical search. Every following sign test is exact.
D=[3000000,-1802463,1778151,5117]
N=[0,7000000,-2549743,2452597]
def poly(c,x):return sum(v*x**j for j,v in enumerate(c))
def separator(z,x):
    A,C,G=z
    d=poly(D,x)
    n=poly(N,x)
    return det(9*(1-x)*(d*(A+10*G)-n*G)+7*x*d*C)
def side(z,u,e):
    """Sign of det projected H-E. Only valid as a lowest-root test if E<-7."""
    assert u>=0 and e< -7
    A,C,G=z
    a,b=u.numerator,u.denominator
    h,k=e.numerator,e.denominator
    return sign(det(9*b*(k*A-h*G)+k*a*C))

def bracket(z,u,precision=13):
    """Try floating search only as a speed hint. Recheck endpoints as integers."""
    import numpy as np
    A,C,G=z
    a,c,g=(x.astype(float) for x in (A,C,G))
    val=np.linalg.eigvals(np.linalg.solve(g,a+c*(float(u)/9))).real.min()
    n=10**precision
    i=int(val*n)
    if not (-10*n<i<-7*n): i=-9*n
    l=i-1;h=i+1
    jump=max(2,n//10**10)
    while side(z,u,F(l,n))<=0:
        l-=jump;jump*=2
    while side(z,u,F(h,n))>=0:
        h+=jump;jump*=2
    while h-l>1:
        j=(h+l)//2
        if side(z,u,F(j,n))>0:l=j
        else:h=j
    assert side(z,u,F(l,n))==1 and side(z,u,F(h,n))==-1
    return F(l,n),F(h,n)

def main():
    if not __debug__: raise RuntimeError('Assertions required')
    blocks=reduced()
    # 0 < D and 0 < 3D-N certify E < -7 including t=0 and t=1.
    for c in [D,[3*d-n for d,n in zip(D,N)]]:
        test_interval(c,F(1),1)
        assert c[0]>0
    start,end=F('3.73'),F('3.76')
    out={'interval_signs':{},'at_U8_total':{}}
    for name,z in blocks.items():
        n=len(z[0])
        c=interpolate(lambda x:separator(z,x),4*n)
        left=test_interval(c,start/(start+7),-1 if name=='A' else 1)
        right=test_interval(reflect(c),7/(end+7),-1 if name=='Z' else 1)
        print(name,n,left,right,flush=True)
        out['interval_signs'][name]={'dim':n,'low':left,'high':right}
        if name in ('A','Z'):
            assert side(z,end,F('-9.12'))==-1
        else: assert side(z,start,F('-9.12'))==1
        out['at_U8_total'][name]=bracket(z,8) if side(z,8,F('-7.000001'))<0 else 'at least -7.000001'
    A=blocks['A'];Z=blocks['Z']
    h=F('.012')
    lb=(bracket(A,end+h)[0]-bracket(A,end)[1])/h
    ub=(bracket(Z,start)[1]-bracket(Z,start-h)[0])/h
    assert lb-ub>F('.004')
    out['secant_A_lower']=lb
    out['secant_Z_upper']=ub
    out['min_slope_difference']=lb-ub
    bounds=[F('3.74269746901'),F('3.74269746902')]
    for u,expected in zip(bounds,[-1,1]):
        a=bracket(A,u,17);z=bracket(Z,u,17)
        assert (a[1]<z[0] if expected==-1 else z[1]<a[0])
        out[str(u)]={'A':a,'Z':z}
    # Bounds on the Hellmann-Feynman slopes on the two sides of the crossing.
    u0,u1=bounds
    h=F('0.0000001')
    deriv=[]
    for name in ('A','Z'):
        z=blocks[name]
        lo=(bracket(z,u1+h,18)[0]-bracket(z,u1,18)[1])/h
        hi=(bracket(z,u0,18)[1]-bracket(z,u0-h,18)[0])/h
        assert lo<hi
        deriv.append((lo,hi))
        out[name+'_D']=[lo,hi]
    jump=deriv[0][0]-deriv[1][1],deriv[0][1]-deriv[1][0]
    assert jump[0]>F('0.005')
    out['drop_in_total_double_occupancy']=jump
    out['unique_transition']=bounds
    print(json.dumps(out,default=str,indent=2))
    with open('sector_certificate.json','w') as f:
        json.dump(out,f,default=str,indent=2);f.write('\n')
if __name__=='__main__': main()
