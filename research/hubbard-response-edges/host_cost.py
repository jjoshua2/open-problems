"""Time realistic batches of hops, exchanges and connected lists. No energy estimates."""
import sys,os,resource,time
import numpy as np
from check_two import build,parse,connected
from sampler import load

def benchmark(ly,path,n,steps):
    d=load(ly);L=ly*6
    parent=np.load(f'direct{ly}_part0.npz')['X'].reshape(-1,L)[::11][:n]
    rng=np.random.default_rng(6872)
    nn=d['nn']
    occ=np.arange(n)
    # Precompute legal hops plus unrestricted exchanges on the starting states.
    def propose(X):
        y=X.copy()
        i=rng.integers(L,size=n)
        j=(i+rng.integers(1,L,size=n))%L
        exc=rng.random(n)<.25
        y[occ[exc],i[exc]],y[occ[exc],j[exc]]=X[occ[exc],j[exc]],X[occ[exc],i[exc]]
        todo=~exc
        while todo.any():
            i=rng.integers(L,size=n)
            j=nn[i,rng.integers(4,size=n)]
            b=1<<rng.integers(2,size=n,dtype=np.int8)
            take=todo&(((X[occ,i]^X[occ,j])&b)!=0)
            y[occ[take],i[take]]^=b[take]
            y[occ[take],j[take]]^=b[take]
            todo[take]=False
        return y
    h=build(path)
    x=parent.copy()
    z=h(parse(x))
    print('warm',ly,n,'MiB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,flush=True)
    t=0.;tc=0.;cnt=0
    for k in range(steps):
        Y=propose(x);q=parse(Y)
        start=time.perf_counter();cpu=time.process_time()
        a=h(q)
        t+=time.perf_counter()-start;tc+=time.process_time()-cpu
        take=np.log(rng.random(n))<2*(a.real-z.real)
        x[take]=Y[take];z[take]=a[take]
        cnt+=take.sum()
    b=np.concatenate([connected(X,d)[0] for X in parent[:8]])
    q=parse(b)
    start=time.perf_counter();u=h(q);t2=time.perf_counter()-start
    assert np.isfinite(z).all() and np.isfinite(u).all()
    print(path,os.environ.get('OMP_NUM_THREADS'),'steps',steps,'rows',n*steps,'accepted',cnt/(n*steps),
          'host_s',t,'host_cpu_s',tc,'us/row',t*1e6/n/steps,'connected',len(b),'group_s',t2,
          'projected hours at 64 / 128',*[round(((256*nc+131072)*L*t/n/steps+131072*t2/8)/3600,2) for nc in (64,128)],flush=True)
if __name__=='__main__':benchmark(int(sys.argv[1]),sys.argv[2],int(sys.argv[3]),int(sys.argv[4]))
