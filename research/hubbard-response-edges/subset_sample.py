"""Independent 1613 sample of the unchanged 6x32 checkpoint. No verifier modifications."""
from pathlib import Path
import time
import numpy as np
from sampler import State,load
from subset import design,draw,vectors

def select(o):
    v=vectors(o)[0].reshape(-1,8)
    a,b,p,ix=design(v,'single','three',3,.5,True)
    keep=draw(p,np.random.default_rng(2613).random(len(p)))
    assert (keep.sum(1)==3).all() and keep[ix].all()
    return p,keep

def actions(st,X,o,keep):
    flat=X.reshape(-1,192)
    row,b=np.where(keep)
    # Rotate each selected row and score in the unshifted component.
    Y=np.empty_like(flat[row])
    for k in range(8):
        s=b==k
        Y[s]=np.roll(flat[row[s]].reshape(-1,6,32),k,-1).reshape(-1,192)
    check=st.val(Y,True)
    logs=o.reshape(-1,8,3)[row,b,0]
    err=abs(check[:,0]-logs).max()
    assert err<1.e-7
    print('actions',len(Y),'max log difference',err,flush=True)
    return check[:,2]

def run():
    if not __debug__:raise RuntimeError('Assertions are required')
    start=time.perf_counter()
    name='subset1613'
    if Path(name+'.npz').exists():raise FileExistsError(name)
    st=State(load(32))
    if Path(name+'_starts.npz').exists():
        z=np.load(name+'_starts.npz')
        X,ll,info=z['X'],z['ll'],z['info']
    else:
        X,ll,info=st.sample(20,1613,32,256,3)
        np.savez(name+'_starts',X=X,ll=ll,info=info)
    print('sample',X.shape,info,time.perf_counter()-start,flush=True)
    o=st.orbit(X,False)
    err=abs(o[...,0,0]-ll).max()
    print('amplitudes',err,time.perf_counter()-start,flush=True)
    assert err<1.e-7
    p,keep=select(o)
    e=actions(st,X,o,keep)
    np.savez_compressed(name,X=X,ll=ll,info=info,logsign=o[...,:2],p=p,keep=keep,e=e)
    print('done',time.perf_counter()-start,flush=True)
if __name__=='__main__':run()
