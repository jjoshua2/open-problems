import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
import time,csv
from shell_amplitudes import table, signed_logpsi, particle_ratios
from models import Graph, Model,normalized
from reproduce import seeds

def direct(C,X,Y,mode):
    def calc(i,j):
        if mode=='particle':B=np.column_stack([C,X[:,i],Y[:,j]])
        else:B=np.column_stack([C,np.delete(X,i,axis=1),np.delete(Y,j,axis=1)])
        return np.linalg.slogdet(B)
    result=np.array([[calc(i,j) for j in range(Y.shape[1])] for i in range(X.shape[1])])
    l=np.max(result[:,:,1])
    return l,result[:,:,0]*np.exp(result[:,:,1]-l)

def elapsed(f,reps):
    times=[]
    for _ in range(7):
        a=time.process_time_ns()
        for j in range(reps):f()
        times.append((time.process_time_ns()-a)/reps/1000)
    return np.median(times)
def check():
    if not __debug__:raise RuntimeError('assertions required')
    rng=np.random.default_rng(358)
    records=[]
    for mode in ('particle','hole'):
        for n,a,b in [(6,3,5),(9,4,3),(12,6,6),(28,2,2),(84,4,4),(120,4,4),(224,4,4)]:
            core=n-2 if mode=='particle' else n+2-a-b
            errors=[]
            for j in range(6):
                C,X,Y=[rng.normal(size=(n,k))/np.sqrt(n) for k in (core,a,b)]
                if j==1 and core>0:
                    # One singular parent product, but other terms can be nonzero.
                    X[:,0]=C[:,0]
                mat=(C,X,Y,mode)
                l,D=table(*mat)
                q,E=direct(*mat)
                err=np.max(abs(np.exp(l-q)*D-E))
                assert err<2e-10,(mode,n,err)
                errors.append(err)
                w=rng.normal(size=(a,b))
                s,log=signed_logpsi(C,X,Y,w,mode)
                assert abs(s*np.exp(log-q)-(w*E).sum())<2.e-9
                if mode=='particle' and j!=1:
                    W=np.column_stack([C,X[:,0],Y[:,0]])
                    inv=np.linalg.inv(W)
                    assert np.allclose(E,particle_ratios(inv,X,Y)*E[0,0],atol=3e-10,rtol=1e-9)
            reps=6 if n>=120 else 15
            t=elapsed(lambda:table(*mat),reps)
            base=elapsed(lambda:direct(*mat),max(1,reps//3))
            records.append(dict(mode=mode,N=n,left=a,right=b,draws=6,max_error=max(errors),
                                qr_cpu_us=t,direct_cpu_us=base,speedup=base/t))
    with open('amplitudes.csv','w') as f:
        w=csv.DictWriter(f,fieldnames=records[0].keys());w.writeheader();w.writerows(records)
    # All 1,296 position-basis configurations of the actual odd seed.
    m=Model(Graph(3,3,'PP',2));one=np.ones(9)
    z=np.array([2.,-1.,-1.])
    X=np.column_stack([z[np.arange(9)%3],z[np.arange(9)//3]])
    C=np.array([[1.,0.],[1.,0.],[0.,1.],[0.,1.]])
    coeff=np.array([[0.,-1.],[1.,0.]])  # one swap moves the second core into position
    v=[]
    for up in m.occ:
        for down in m.occ:
            A=np.vstack([X[up],np.zeros((2,2))])
            B=np.vstack([np.zeros((2,2)),X[down]])
            s,l=signed_logpsi(C,A,B,coeff)
            v.append(s*np.exp(l))
    err=np.linalg.norm(normalized(np.asarray(v))-seeds(m)[1])
    assert err<1e-12
    print('All amplitude tests passed. Site seed L2 error',err)
if __name__=='__main__':check()
