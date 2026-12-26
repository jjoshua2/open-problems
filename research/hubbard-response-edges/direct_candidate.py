"""Slow research-only amplitude for the fitted step on nonsingular configurations."""
from hashlib import sha256
from pathlib import Path
import csv
import numpy as np
from fetch import ENTRIES
from sampler import State
from direct_stats import combine,REF
from direct_draw import weights
from step_curve import basis,KNOTS

def build(params_path):
    digest=sha256(Path(params_path).read_bytes()).hexdigest()
    ly=next((n for n,(_,_,f) in ENTRIES.items() if digest==f['state.npz']),None)
    if ly is None:raise ValueError('Use a frozen 6x16 or 6x32 checkpoint')
    with np.load(params_path) as p:st=State({k:p[k] for k in p})
    with open(Path(__file__).with_name('step_coeff.csv')) as f:
        knots=[r for r in csv.DictReader(f) if r['fit']=='mixed']
    assert [float(t['hi']) for t in knots]==list(KNOTS[1:])
    c=np.array([float(t['increment']) for t in knots])
    assert min(c)>=0 and c.sum()<=.24
    w=weights(ly)
    def logpsi(configs):
        x=np.asarray(configs)
        if x.ndim!=2 or x.shape[1]!=2*st.L or not np.isin(x,(0,1)).all():raise ValueError('occupations')
        v=(2*x[:,:st.L]+x[:,st.L:]).astype(np.int8)
        o=np.stack([st.shift(v,b,True) for b in range(len(w))],axis=1)
        l,s,e=combine(o,w)
        return l+np.log1p(basis(e,ly)@c)+1j*np.where(s<0,np.pi,0.)
    return logpsi

if __name__=='__main__':
    from validate import parse
    for ly in (16,32):
        fn=build(f'{ly}/state.npz')
        z=np.load(f'direct{ly}_part0.npz')
        X=z['X'][0,:12]
        l,s,e=combine(z['x'][0,:12],z['w'])
        with open('step_coeff.csv') as f:
            y=np.cumsum([0.]+[float(t['increment']) for t in csv.DictReader(f) if t['fit']=='mixed'])
        v=(e-REF[ly])*np.sqrt(96*6*ly)
        delta=-np.sign(v)*np.interp(abs(v),KNOTS,y)
        ref=l+np.log1p(delta)+1j*np.where(s<0,np.pi,0.)
        a=fn(parse(X));b=np.concatenate([fn(parse(x[None])) for x in X])
        diff=max(abs(a-ref).max(),abs(b-ref).max())
        print(ly,'step log error',diff)
        assert diff<1.e-8
