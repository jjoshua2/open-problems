"""Rayleigh and Temple enclosures for both 4x3 crossings at t'=-7/20.

Run the Gram tests separately. The floor used for Temple depends on them.
"""
from fractions import Fraction as F
from saturation import sectors,low
from analyze import save
import numpy as np
import sys,csv

FM=F(-57,5)
A=F(3)
B=F(25,8)
EA=-F(7525,32*20)
EB=-F(3753,16*20)

def moments(T,W,d,v):
    assert v.dtype==np.int64 and T.dtype==np.int64
    assert max(abs(v))<2**46 and np.asarray(abs(T).sum(axis=1)).max()<2**16
    t=T@v
    assert not np.any(t%W)
    t=list(map(int,t//W));v=list(map(int,v))
    u=[x*int(j) for x,j in zip(v,d)]
    def dot(a,b):return sum(int(k)*x*y for k,x,y in zip(W,a,b))
    n=dot(v,v)
    mean0=F(dot(t,v),20*n)
    slope=F(dot(u,v),n)
    square=F(dot(t,t),400*n)
    cross=F(dot(t,u),10*n)
    dd=F(dot(u,u),n)
    def bound(x,ceiling=None):
        mean=mean0+slope*x
        if ceiling is None:return mean
        var=square+cross*x+dd*x*x-mean*mean
        assert var>=0 and mean<ceiling
        return mean-var/(ceiling-mean),mean
    return bound

def trial(data,u):
    ids,M,W,k=data
    w,v=low(M,W,k,2*u)
    return w[0]/2,(v[:,0]**2*W)@k,v[:,0]

def generate(data):
    a,b=3.07,6.0643
    for _ in range(4):
        m,n=trial(data[0],a),trial(data[6],a)
        a-=(m[0]-n[0])/(m[1]-n[1])
        t=trial(data[6],b)
        b-=(t[0]-float(FM))/t[1]
    print('numerical guides',a,b,flush=True)
    for i,x,tag in [(0,1.,'early'),(0,a,'singlet'),(6,a,'middle'),(6,b,'last'),(6,6.,'six')]:
        v=np.rint(trial(data[i],x)[2]*2**45).astype(np.int64)
        if v[np.argmax(abs(v))]<0:v=-v
        save('sat_'+tag+'.csv',[dict(leader=j,integer=t) for j,t in zip(data[i][0],v)])

def refine(make=False):
    if not __debug__:raise RuntimeError('Assertions required')
    data={i:(ids,M,W,k) for i,_,_,ids,M,W,k,_ in sectors() if i in (0,6)}
    if make:generate(data)
    def read(tag,s):
        ids,M,W,k=data[s]
        with open('sat_'+tag+'.csv') as f:rows=list(csv.DictReader(f))
        assert np.array_equal(ids,[int(r['leader']) for r in rows])
        return moments(M,W,k,np.array([int(r['integer']) for r in rows],np.int64))
    early=read('early',0);s=read('singlet',0);t=read('middle',6)
    last=read('last',6);six=read('six',6)
    # On every interval the trial and floor are affine. Endpoint signs suffice.
    margins=[]
    def line(tag,w,a,ea,b,eb):
        for x,y in [(a,ea),(b,eb)]:
            margin=y-w(x)
            assert margin>0,(tag,x,float(margin))
            margins.append(dict(test=tag,U=x,floor=y,strength=margin))
    line('early',early,0,F(-129,10),2,-12)
    line('before',s,2,-12,A,EA)
    line('bracket',s,A,F(-117,10),B,F(-933,80))
    line('after',t,B,EB,4,F(-23,2))
    line('other-left',t,B,F(-933,80),F(7,2),F(-231,20))
    line('other-right',t,F(7,2),F(-231,20),4,F(-288,25))
    line('late',six,4,F(-288,25),6,FM)
    lower=(F(-23,2)-s(B))/(4-B)
    upper=(t(A)+12)/(A-2)
    assert lower>upper
    print('slopes, singlet lower / spin-2 upper',float(lower),float(upper),flush=True)
    save('sat_lines.csv',margins)
    out=[]
    for label,l,r in [('S0-S2',A,B),('S2-S3',F(6),F(61,10))]:
        def difference(x):
            if label=='S0-S2':
                # The complement bound from U=2 and U=7/2 in both blocks.
                ceiling=-12+F(3,10)*(x-2)
                a,b=s(x,ceiling);c,d=t(x,ceiling)
            else:
                a,b=last(x,F(-227,20))
                c=d=FM
            return a-d,b-c
        Q=10**14
        left,right=int(l*Q),int(r*Q)
        while right-left>1:
            mid=(left+right)//2
            if sum(difference(F(mid,Q)))<0:left=mid
            else:right=mid
        assert l<F(left,Q)<F(right,Q)<r
        for k,sign in [(left,-1),(right,1)]:
            a,b=difference(F(k,Q))
            assert a<=b and min(sign*a,sign*b)>0
            x=f'{k//Q}.{k%Q:014d}'
            print(label,x,'difference interval',float(a),float(b),flush=True)
            out.append(dict(crossing=label,U=x,lower=a,upper=b))
    save('sat_crossings.csv',out)
if __name__=='__main__':refine('--generate' in sys.argv)
