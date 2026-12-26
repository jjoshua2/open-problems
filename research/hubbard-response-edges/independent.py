"""Second check with integer hopping, exact int128 Gram products and archived witnesses."""
import ctypes as ct
import numpy as np
import csv,time
from pathlib import Path
from scipy.linalg import cholesky
from scipy import sparse
from itertools import combinations
from ferro import matrices,parts
from ferro_spins import pins
from ferro_cert import HI,LO,DEN

def independent_hopping(m):
    occ=list(combinations(range(12),3)); idx={p:i for i,p in enumerate(occ)}
    assert np.array_equal(np.array(occ),m.occ)
    # Remove one occupied orbital, append the destination, count swaps to sort.
    L=np.zeros((len(occ),len(occ)),np.int64)
    for i,v in enumerate(occ):
        for k,site in enumerate(v):
            x=site%4; y=site//4
            for dx in [-1,0,1]:
                for dy in [-1,0,1]:
                    dst=(x+dx)%4+4*((y+dy)%3)
                    if dst in v:continue
                    new=v[:k]+v[k+1:]+(dst,)
                    j=idx[tuple(sorted(new))]
                    sign=(-1)**(2-k+sum(t>dst for t in new[:-1]))
                    assert L[i,j]==0
                    L[i,j]=sign*(3 if dx and dy else -10)
    I=sparse.eye(len(occ),dtype=np.int64,format='csr')
    T=sparse.kron(I,L,format='csr')+sparse.kron(L,I,format='csr')
    d=np.array([len(set(a)&set(b)) for a in occ for b in occ],dtype=np.int64)
    return T,d

def verify(lib,M,W,d,z,num,bits,c,power):
    n=len(d);den=2**bits
    assert abs(z).max()<=32 and M.data.max()<2**25 and M.data.min()>-2**25
    A=den*M.toarray()
    cden=int(c*den)
    assert cden==c*den and abs(cden)<=130*den and abs(num)<=14*den
    A.flat[::n+1]+=W*(cden+10*num*d)
    if z.any():A+=den*np.outer(z,z)
    h=A.astype(float)/den
    h.flat[::n+1]-=2.**-20 if power==39 else .375
    q=cholesky(h,lower=True,overwrite_a=True,check_finite=False)
    Q=np.ascontiguousarray(np.rint(q*2**power),np.int64)
    A=np.ascontiguousarray(A)
    result=ct.c_longlong(0)
    status=lib.verify_gram(n,ct.c_void_p(A.ctypes.data),ct.c_void_p(Q.ctypes.data),power,bits,ct.byref(result))
    if status:raise ValueError('integer gram verification failed',status)
    return result.value

def witness(path,col,ids,M,W,d,num,den,c):
    with open(path) as f:rows=list(csv.DictReader(f))
    assert np.array_equal(ids,[int(r['leader']) for r in rows])
    v=np.array([int(r[col]) for r in rows],dtype=np.int64)
    assert max(abs(v))<2**35 and np.asarray(abs(M).sum(axis=1)).max()<2**20
    w=M@v
    e=sum(int(a)*(den*int(b)+int(a)*int(k)*(10*num*int(j)+c*den)) for a,b,k,j in zip(v,w,W,d))
    assert e<0
    print('witness',path,col,e,flush=True)

def main():
    if not __debug__:raise RuntimeError('Assertions are required')
    lib=ct.CDLL('./integer_gram.so')
    m,T,D,f=matrices()
    t,d=independent_hopping(m)
    assert (T!=t).nnz==0 and np.array_equal(D,d)
    print('All',t.nnz,'integer hoppings and',len(d),'double occupancies match',flush=True)
    p=pins(m)
    start=time.time()
    with open('integer_margins.csv','w') as o:
        w=csv.writer(o,lineterminator='\n')
        w.writerow(['block','saturation','U3','U7'])
        count=0
        for i,sig,B,ids,M,W,k,z in parts(m,t,d,f):
            if i==6:witness('ferro_negative.csv','below_transition',ids,M,W,k,LO,DEN,112)
            result=[verify(lib,M,W,k,z,HI,19,112,39)]
            for U,c,target in [(3,120,0),(7,113,6)]:
                q=np.zeros_like(z)
                if i==target:
                    q=B.T@p[i]
                    q//=np.gcd.reduce(q)
                    witness('spin_negative_'+str(U)+'.csv','coordinate',ids,M,W,k,U,1,c)
                result.append(verify(lib,M,W,k,q,U,0,c,19))
            w.writerow([i,*result]);o.flush();count+=1
            print(i,sig,result,round(time.time()-start,1),flush=True)
    assert count==16
    print('All 48 strict margins positive',flush=True)
if __name__=='__main__':main()
