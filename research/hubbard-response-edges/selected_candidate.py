"""Research amplitudes with deterministic selection. Requires nonsingular components."""
from pathlib import Path
from hashlib import sha256
import numpy as np
from sampler import State
from select_step import choose,factor,coefficients,step
from fetch import ENTRIES

def build(params_path,state='eight',rule='r0.1'):
    digest=sha256(Path(params_path).read_bytes()).hexdigest()
    ly=next((n for n,(_,_,files) in ENTRIES.items() if digest==files['state.npz']),None)
    if ly is None:raise ValueError('Expected a frozen checkpoint')
    with np.load(params_path) as f:st=State(dict(f))
    w={'three':np.array([1.,2**.5,1.]),'eight':np.ones(8)}[state]
    c=coefficients()
    def logpsi(configs):
        x=np.asarray(configs)
        if x.ndim!=2 or x.shape[1]!=2*st.L or not np.isin(x,(0,1)).all():raise ValueError('occupations')
        v=(2*x[:,:st.L]+x[:,st.L:]).astype(np.int8)
        # Time the untruncated baseline without an extra amplitude pass.
        if rule=='k8':
            o=np.stack([st.shift(v,j,True) for j in range(len(w))],1)
            pivot=o[...,0].max(-1)
            t=w*o[...,1]*np.exp(o[...,0]-pivot[:,None])
            a=t.sum(-1)
            if np.any(a==0):raise ArithmeticError('exact cancellation')
            f=factor(t,o[...,2],np.ones_like(t,dtype=bool),ly,c)
            logpsi.actions=t.size
            return pivot+np.log(abs(a))+np.log(f)+1j*np.where(a<0,np.pi,0.)
        # Same amplitude and same mask for every batch partition.
        o=np.stack([st.shift(v,j,False)[...,:2] for j in range(len(w))],1)
        pivot=o[...,0].max(-1)
        t=w*o[...,1]*np.exp(o[...,0]-pivot[:,None])
        active=choose(t,rule)
        e=np.zeros_like(t)
        for j,mask in enumerate(active.T):
            if mask.any():
                z=st.shift(v[mask],j,True)
                if np.max(abs(z[...,:2]-o[mask,j]))>1e-7:raise ArithmeticError('component mismatch')
                e[mask,j]=z[:,2]
        a=t.sum(-1)
        if np.any(a==0):raise ArithmeticError('exact cancellation')
        f=factor(t,e,active,ly,c)
        logpsi.actions=int(active.sum())
        return pivot+np.log(abs(a))+np.log(f)+1j*np.where(a<0,np.pi,0.)
    return logpsi

def test(baseline=False):
    import time
    from validate import parse
    from direct_stats import combine
    for ly,state in [(16,'eight'),(32,'three'),(32,'eight')]:
        w=np.ones(8) if state=='eight' else np.array([1.,2**.5,1.])
        # Fixed 80 parent rows, untouched by timing or choice of rule.
        with np.load(f'bridge{ly}_part0.npz') as f:
            X=f['X'][:,::10].reshape(-1,ly*6)
            o=f['x'][:,::10].reshape(-1,8,4)[:,:len(w),:]
        l,s,e=combine(o,w)
        for rule in (['k8'] if baseline else ['k8','r0.1','k2']):
            host=build(f'{ly}/state.npz',state,rule)
            mult,calls=step(o,w,rule,ly,coefficients())
            truth=l+np.log(mult)+1j*np.where(s<0,np.pi,0.)
            x=parse(X)
            single=host(x[:1])
            start=time.perf_counter();cpu=time.process_time()
            z=host(x)
            dt=time.perf_counter()-start;dc=time.process_time()-cpu
            err=max(abs(z-truth).max(),abs(single-z[:1]).max())
            assert err<1.e-7 and host.actions==calls.sum()
            print(ly,state,rule,'rows',len(x),'actions',host.actions,'max_error',err,
                  'wall_seconds',round(dt,3),'cpu_seconds',round(dc,3),flush=True)
if __name__=='__main__':
    import sys
    test('--baseline' in sys.argv)
