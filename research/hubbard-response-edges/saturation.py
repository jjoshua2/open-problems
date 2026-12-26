"""Full balanced-space test at nearest t=1, diagonal p=-7/20 on periodic 4x3 with 3+3 electrons."""
import csv,ctypes as ct
import time,sys
from fractions import Fraction as F
import numpy as np
from scipy.linalg import cholesky
from ferro import matrices,parts,low
from independent import independent_hopping
from ferro_spins import pins
from models import Model,Graph

def setup():
    # Reuse the same real basis, permutation group and six occupied free modes as at -3/10.
    m,_,_,f=matrices()
    t,d=independent_hopping(m)
    assert set(map(int,np.unique(t.data)))=={-10,-3,3,10}
    t.data=np.sign(t.data)*np.where(abs(t.data)==10,20,7)
    m2=Model(Graph(4,3,'PP',3,-.35))
    assert np.array_equal(m2.occ,m.occ)
    assert (t!=m2.T*20).nnz==0 and np.array_equal(d,m2.d)
    assert np.array_equal(t@f,-228*f) and not np.any(d*f)
    return m,t,d,f,pins(m)[6]

def sectors():
    m,t,d,f,p=setup()
    # parts() checks a -3/10 identity when passed a nonzero vector, so check f independently here.
    ranks=[]
    for i,sig,B,ids,M,W,k,_ in parts(m,t,d,0*f):
        assert np.array_equal(B.T@B@np.ones(len(W),int),W)
        q=B.T@(p if i==6 else f)
        if i in (6,7):
            assert np.any(q) and np.array_equal(B@(q//W),p if i==6 else f)
            q//=np.gcd.reduce(q)
        else:assert not q.any()
        assert (B.T@p).any()==(i==6) and (B.T@f).any()==(i==7)
        ranks.append(len(ids))
        yield i,sig,B,ids,M,W,k,q
    assert len(ranks)==16 and sum(ranks)==48400

def gram(lib,M,W,k,q,c,u=6):
    n=len(k);power=39
    assert np.max(abs(q))<64 and abs(M.data).max()<2**18
    den=max(F(c).denominator,F(u).denominator)
    bits=den.bit_length()-1
    assert den==1<<bits and bits<=6 and 0<=u<=6 and 0<c<=250
    A=den*np.ascontiguousarray(M.toarray(),np.int64)
    A.flat[::n+1]+=W*(int(c*den)+int(20*u*den)*k)
    if q.any():A+=den*np.outer(q,q)
    h=A.astype(float,order='F')/den
    h.flat[::n+1]-=2.**-20
    L=cholesky(h,lower=True,check_finite=False,overwrite_a=True)
    Q=np.ascontiguousarray(np.rint(L*(2**power)),np.int64)
    result=ct.c_longlong(0)
    status=lib.verify_gram(n,ct.c_void_p(A.ctypes.data),ct.c_void_p(Q.ctypes.data),power,bits,ct.byref(result))
    if status:raise ValueError('integer Gram verification failed',status)
    return result.value

def run(screen):
    if not __debug__:raise RuntimeError('Assertions required')
    start=time.perf_counter()
    if not screen:lib=ct.CDLL('./integer_gram.so')
    with open('sat_screen.csv' if screen else 'sat_gram.csv','w') as f:
        wr=csv.writer(f,lineterminator='\n')
        wr.writerow(['id','signs','size','max_pin','c','kind','value'])
        for i,sig,B,ids,M,W,k,q in sectors():
            c=227 if i==6 else 228
            if screen:
                w,_=low(M,W,k,12,2)
                out='numerical',str(w[0]/2)+' '+str(w[1]/2)
            else:out='integer_margin',gram(lib,M,W,k,q,c)
            line=[i,sig,len(k),max(abs(q)),c,*out]
            wr.writerow(line);f.flush()
            print(*line,'elapsed_s',round(time.perf_counter()-start,1),flush=True)
if __name__=='__main__':run('--screen' in sys.argv)
