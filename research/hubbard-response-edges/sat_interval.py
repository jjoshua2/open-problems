"""Check affine exclusion thresholds also below U=6. No approximate eigenvalue is used."""
from saturation import sectors,gram,setup,pins
from fractions import Fraction as F
import time,csv,ctypes as ct
import numpy as np

def thresholds(i):
    # U, c (energy floor = -c/20), spin of the optional excluded direction.
    yield 2,240,0 if i==0 else None
    yield F(7,2),231,{0:0,6:2}.get(i)
    if i==6:yield 3,F(7525,32),None
    if i==0:
        yield F(25,8),F(3753,16),None
        yield 4,230,None

def run():
    if not __debug__:raise RuntimeError('Assertions required')
    start=time.perf_counter()
    lib=ct.CDLL('./integer_gram.so')
    p=pins(setup()[0])
    with open('sat_interval.csv','w') as f:
        wr=csv.writer(f,lineterminator='\n')
        wr.writerow(['id','signs','size','U','c','pin_spin','integer_margin'])
        count=0
        for i,sig,B,ids,M,W,k,z in sectors():
            for u,c,s in thresholds(i):
                q=np.zeros_like(z)
                if s is not None:
                    vec=p[0 if s==0 else 6]
                    assert np.array_equal(B@vec[ids],vec)
                    q=B.T@vec
                    q//=np.gcd.reduce(q)
                val=gram(lib,M,W,k,q,c,u)
                row=[i,sig,len(k),u,c,s,val]
                wr.writerow(row);f.flush()
                print(*row,'elapsed',round(time.perf_counter()-start,1),flush=True)
                count+=1
        assert count==35
if __name__=='__main__':run()
