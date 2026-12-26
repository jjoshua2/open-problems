"""One application of the hopping operator to the bare determinant, all translations."""
import numpy as np
from neighbor import Neighbors,load,ptr,child,sample
import sys,time
from pathlib import Path

def values(st,X,o):
    x,idx,r=np.unique(X,axis=0,return_index=True,return_inverse=True)
    w=8*(x==3).mean(-1)
    out=[]
    for j in range(o.shape[-2]):
        p=np.zeros((len(x),8*st.L+1,2))
        st.core(*st.args,len(x),ptr(x),j,0,ptr(p))
        assert np.isfinite(p).all()
        err=abs(p[:,0,1]-o[idx,j,0]).max()
        re=abs(p[:,0,0]-o[idx,j,3])/(1+abs(o[idx,j,3]))
        assert err<1e-7 and re.max()<1e-7
        out.append((w*p[:,0,0]-p[:,1:,0].sum(1)/st.L)[r.ravel()])
    return np.stack(out,-1)

def run(ly,tag):
    if not __debug__:raise RuntimeError('Assertions required')
    st=Neighbors(load(ly))
    start=time.perf_counter()
    d=sample(ly,tag)
    X=d['X'];Y=child(X,d['rows'],d['m'])
    results=[]
    for i in range(4):
        P=np.vstack([X[i*20:i*20+20],Y[i*5:i*5+5]])
        t=np.vstack([d['x'][i*20:i*20+20],d['y'][i*5:i*5+5]])
        X0=P.reshape(-1,st.L);t=t.reshape(-1,8,4)
        p=Path(f'bare_{tag}{ly}_{i}.npz')
        if p.exists():
            with np.load(p) as f:assert np.array_equal(f['X'],X0)
            continue
        ans=[]
        for j in range(0,len(X0),128):
            ans.append(values(st,X0[j:j+128],t[j:j+128]))
            print(i,j,'elapsed',round(time.perf_counter()-start,2),flush=True)
        a=np.concatenate(ans).reshape(25,40,8)
        tmp=p.with_suffix('.tmp.npz')
        np.savez_compressed(tmp,X=X0,x=a[:20],y=a[20:])
        tmp.replace(p)
        print('saved',p,flush=True)
if __name__=='__main__':run(int(sys.argv[1]),sys.argv[2])
