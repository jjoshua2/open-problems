"""Self-contained right endpoint exclusions at p=-3/10 for the uniform argument."""
from saturation import setup,parts,pins
from independent import independent_hopping,verify
import ctypes as ct
from fractions import Fraction as F
import numpy as np
import csv

def right():
    if not __debug__:raise RuntimeError('Assertions required')
    lib=ct.CDLL('./integer_gram.so')
    m,_,d,f,p=setup()
    T,D=independent_hopping(m)
    assert np.array_equal(D,d) and np.array_equal(T@f,-112*f)
    with open('sat_right.csv','w') as out:
        w=csv.writer(out,lineterminator='\n')
        w.writerow(['id','signs','size','U','floor','pin','integer_margin'])
        for i,s,B,ids,M,W,k,z in parts(m,T,D,f):
            q=np.zeros_like(z)
            if i in (6,7):
                v=p if i==6 else f
                assert np.array_equal(B@v[ids],v)
                q=B.T@v
                q//=np.gcd.reduce(q)
            for u,e in ([(7,F(-113,10)),(9,F(-56,5))] if i==0 else [(7,F(-56,5))]):
                ok=verify(lib,M,W,k,q,u*2,1,-10*e,39)
                row=[i,s,len(k),u,e,int(q.any()),ok]
                w.writerow(row);out.flush()
                print(*row,flush=True)
if __name__=='__main__':right()
