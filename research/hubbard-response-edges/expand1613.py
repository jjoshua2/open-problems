"""Full research cross-check of the selected components on the same 1613 draw."""
from sampler import State,load
from edges import hop
import numpy as np
from pathlib import Path
import time
def main():
    name='32_1613_fresh.npz'
    if Path(name).exists():raise FileExistsError(name)
    start=time.perf_counter()
    z=np.load('subset1613.npz')
    X=z['X']; seed=1613
    st=State(load(32))
    rows=np.arange(0,32,2)[:,None]+np.random.default_rng(seed+20000).integers(2,size=(16,20))
    Y,m=hop(X[rows,np.arange(20)],st.d['nn'],seed+10000)
    out=[]
    for i in range(8):
        out.append(st.shift(np.concatenate([X,Y]),i,True))
        print('32',seed,i,round(time.perf_counter()-start,2),flush=True)
    o=np.stack(out,2)
    x,y=o[:len(X)],o[len(X):]
    assert np.array_equal(x[...,1],z['logsign'][...,1])
    diff=abs(x[...,0]-z['logsign'][...,0]).max()
    err=abs(x[...,2].reshape(-1,8)[z['keep']]-z['e']).max()
    print('all log max',diff,'selected actions max',err,'sign mismatches 0')
    assert diff<1.e-7 and err<1.e-9
    np.savez_compressed(name,X=X,ll=z['ll'],info=z['info'],rows=rows,m=m,stride=2,burn=256,x=x,y=y)
if __name__=='__main__':main()
