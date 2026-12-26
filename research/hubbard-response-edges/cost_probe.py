"""Host-only Metropolis workload. Timing diagnostic, not a verifier run or energy estimate."""
import numpy as np
import time,os,sys
from check_grouped import build, counter, parse, load
def probe(label, reps=384):
    f=build(label)
    stats=counter(f)
    rng=np.random.default_rng(40071)
    X=np.load('runs.npz')['32_735_x_X'].reshape(-1,192)[:64].copy()
    n,L=X.shape
    adj=load(32)['nn']
    a,b=np.where(adj>np.arange(L)[:,None])
    b=adj[a,b]
    i,j,t=np.tile(a,2),np.tile(b,2),np.repeat([1,2],len(a))
    def support(x):return ((x[:,i]^x[:,j])&t)!=0
    sup=support(X)
    rows=np.arange(n)
    lp=f(parse(X)).real
    for it in (24,reps):
        moves=0; count=stats(); cpu=time.process_time(); wall=time.perf_counter()
        for k in range(it):
            Y=X.copy()
            d=sup.sum(1)
            edge=(sup.cumsum(1)>rng.integers(d)[:,None]).argmax(1)
            Y[rows,i[edge]]^=t[edge].astype(np.int8)
            Y[rows,j[edge]]^=t[edge].astype(np.int8)
            s=np.where(rng.random(n)<.25)[0]
            p=rng.integers(L,size=len(s));q=(p+rng.integers(1,L,size=len(s)))%L
            Y[s]=X[s]
            Y[s,p],Y[s,q]=X[s,q],X[s,p]
            new=support(Y)
            prop=f(parse(Y)).real
            logratio=np.log(d/new.sum(1))
            logratio[s]=0.
            active=(2*(prop-lp)+logratio)>np.log(rng.random(n))
            moves+=np.sum(active&np.any(X!=Y,axis=1))
            X[active]=Y[active]; lp[active]=prop[active]; sup[active]=new[active]
        elapsed=time.perf_counter()-wall; t_cpu=time.process_time()-cpu
        print(label,os.getenv('OMP_NUM_THREADS'),'batches',it,'rows',n*it,'moved',moves,
              'counts',(stats()-count).tolist(),'wall',round(elapsed,4),'CPU',round(t_cpu,4),
              'one burn equivalent min',round(elapsed*(256*192/it)/60,2),flush=True)
if __name__=='__main__':probe(*sys.argv[1:2])
