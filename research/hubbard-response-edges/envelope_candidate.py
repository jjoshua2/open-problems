"""Direct prototype for the signed half-envelope, for nonsingular components only."""
from pathlib import Path
from hashlib import sha256
import numpy as np
from fetch import ENTRIES
from sampler import State
from direct_draw import weights
from joint import REF
from step_curve import basis
from select_step import coefficients

def build(params_path):
    digest=sha256(Path(params_path).read_bytes()).hexdigest()
    ly=next((n for n,(_,_,f) in ENTRIES.items() if digest==f['state.npz']),None)
    if ly is None:raise ValueError('frozen checkpoint required')
    with np.load(params_path) as p:st=State({k:p[k] for k in p})
    w=weights(ly)
    c=coefficients()
    def logpsi(configs):
        x=np.asarray(configs)
        if x.ndim!=2 or x.shape[1]!=2*st.L or not np.isin(x,(0,1)).all():raise ValueError('occupations')
        v=(2*x[:,:st.L]+x[:,st.L:]).astype(np.int8)
        o=np.stack([st.shift(v,b,True) for b in range(len(w))],axis=1)
        pivot=o[...,0].max(-1)
        a=w*o[...,1]*np.exp(o[...,0]-pivot[:,None])
        A=a.sum(-1)
        S=.5*(abs(A)+abs(a).sum(-1))
        h=(a*(o[...,2]-REF[ly])).sum(-1)
        value=A+S*(basis(REF[ly]+h/S,ly)@c)
        if not np.isfinite(value).all():raise ArithmeticError('failed component')
        with np.errstate(divide='ignore'):
            return pivot+np.log(abs(value))+1j*np.where(value<0,np.pi,0.)
    return logpsi

if __name__=='__main__':
    from validate import parse
    from envelope import Point
    from bridge_stats import read
    for n in (16,32):
        a=read(n)[0]
        p=Point(a,weights(n))
        D=p.response('half',n,coefficients())
        # Use the first orientation only. Include parents with strong cancellation.
        ratio=abs(p.A[...,0])/p.ab[...,0]
        rows=np.unravel_index(np.r_[np.argsort(ratio.ravel())[:10],0:6],ratio.shape)
        X=np.concatenate([np.load(f'bridge{n}_part{i}.npz')['X'] for i in range(4)])[rows]
        v=(p.A+D)[...,0][rows]
        target=p.pivot[rows]+np.log(abs(v))+1j*np.where(v<0,np.pi,0)
        fn=build(f'{n}/state.npz')
        z=fn(parse(X))
        single=np.concatenate([fn(parse(r[None])) for r in X[:2]])
        err=max(abs(z-target).max(),abs(z[:2]-single).max())
        print(n,'rows',len(z),'minimum ratio',ratio[rows].min(),'flips',((p.A[...,0][rows]*v)<0).sum(),
              'max log/phase error',err,flush=True)
        assert err<1.e-8
