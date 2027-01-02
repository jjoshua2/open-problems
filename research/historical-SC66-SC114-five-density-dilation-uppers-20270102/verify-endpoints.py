from fractions import Fraction as F
from pathlib import Path
import json
S=10**12

def atan_inv(q,n):
    x=sum((F((-1)**k,(2*k+1)*q**(2*k+1)) for k in range(n)), F(0))
    y=x+F((-1)**n,(2*n+1)*q**(2*n+1))
    return min(x,y),max(x,y)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def mul(a,b):
    z=[x*y for x in a for y in b]; return min(z),max(z)
def scale(a,x):return mul(a,(F(x),F(x)))
def div(a,b):
    assert b[0]>0
    z=[x/y for x in a for y in b];return min(z),max(z)
def floorcube(x):
    Q=1<<160; a=0;b=1
    while F(b,Q)**3<=x:b*=2
    while b-a>1:
        m=(a+b)//2
        if F(m,Q)**3<=x:a=m
        else:b=m
    return F(a,Q)
def floor(x):return x.numerator//x.denominator
def ceil(x):return -floor(-x)
def outward(z):return F(floor(z[0]*S),S),F(ceil(z[1]*S),S)
pi=add(scale(atan_inv(5,60),16),scale(atan_inv(239,24),-4));assert F(3)<pi[0]<=pi[1]<F(4)
xi=F('-2.837297480'),F('-2.837297479')
d=json.loads(Path(__file__).with_name('ROWS.json').read_text())
for r in d['rows']:
    N=r['N']; rs=F(r['rs']); v=d['donors'][str(N)]; z=F(v['norm']);T=F(v['integer_kinetic']);W=sum((F(w,m) for m,w in v['shells']),F(0));assert len(v['shells'])==34
    L0=scale(pi,F(4*N,3));L=(floorcube(L0[0])*rs,(floorcube(L0[1])+F(1,1<<160))*rs)
    K=div(scale(mul(pi,pi),2*T/(z*N)),mul(L,L)); V=add(div((W,W),scale(mul(pi,L),z*N)),div(xi,scale(L,2)))
    E=outward(add(K,V));assert E==tuple(map(F,r['physical_trial_interval']));assert E[1]==F(r['physical_upper']) and E[1]*N==F(r['storage_upper']) and F(r['lower'])<=E[1]
    print(r['id'],E[1], 'negative' if E[1]<0 else 'positive coverage only')
