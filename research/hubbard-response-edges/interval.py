"""Certify the spin sequence at all U>=0 on the 4 x 3 periodic t'=-3/10 cell."""
from fractions import Fraction as F
from time import perf_counter
import csv,ctypes
import numpy as np
from ferro import matrices,parts,low
from ferro_spins import pins
from independent import verify,independent_hopping
from ferro_cert import DEN,LO,HI

A=F(2519615,DEN)
B=F(2519618,DEN)
EA=F(-61002062,10*DEN)
EB=F(-61002057,10*DEN)

def positivity():
    if not __debug__:raise RuntimeError('Assertions are required')
    start=perf_counter()
    lib=ctypes.CDLL('./integer_gram.so')
    m,T,D,f=matrices()
    t,d=independent_hopping(m)
    assert (T!=t).nnz==0 and np.array_equal(D,d)
    p=pins(m)
    with open('interval_positive.csv','w') as out:
        w=csv.writer(out,lineterminator='\n')
        w.writerow(['block','U','threshold','pin','int128_margin'])
        count=0
        for i,sig,R,ids,M,W,k,z in parts(m,t,d,f):
            zero=np.zeros_like(z)
            pin=zero
            if i in p:
                assert np.array_equal(R@p[i][ids],p[i])
                pin=R.T@p[i];pin//=np.gcd.reduce(pin)
            tests=[(5,F(-23,2),pin)]
            if i==0:
                tests.extend([(B,EB,zero),(9,F(-56,5),zero)])
            else:
                tests.append((7,F(-56,5),z if i==7 else pin))
                if i==6:tests.extend([(A,EA,zero),(4,F(-47,4),zero)])
            for u,e,v in tests:
                # With rational energy e, denominator divides 10*2^19.
                bits=19 if u in (A,B) else 1
                num=u*(2**bits)
                assert num==int(num) and e*10*(2**bits)==int(e*10*(2**bits))
                ok=verify(lib,M,W,k,v,int(num),bits,-10*e,39)
                count+=1
                w.writerow([i,u,e,int(np.any(v)),ok]);out.flush()
                print(count,i,u,e,ok,round(perf_counter()-start,1),flush=True)
        assert count==35
    print('All 35 strict margins positive.',flush=True)
if __name__=='__main__':positivity()
