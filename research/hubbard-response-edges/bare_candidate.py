"""Prototype for the six-feature fit. Test on nonsingular draws only, never score with this module."""
from hashlib import sha256
from pathlib import Path
import time,csv
import numpy as np
from neighbor import Neighbors,ptr
from bare_fit import features,names
from direct_draw import weights
from direct_stats import REF,combine
from fetch import ENTRIES

def coefficients():
    with open(Path(__file__).with_name('bare_coeff.csv')) as f:
        r=list(csv.DictReader(f))
    if [x['name'] for x in r]!=names:raise ValueError('feature order')
    c=np.array([float(x['weight']) for x in r])
    if not abs(c).sum()<.15:raise ValueError('coefficient norm')
    return c

def build(params_path):
    digest=sha256(Path(params_path).read_bytes()).hexdigest()
    ly=next((n for n,(_,_,f) in ENTRIES.items() if digest==f['state.npz']),None)
    if ly is None:raise ValueError('frozen checkpoint required')
    with np.load(params_path) as p:st=Neighbors({k:p[k] for k in p})
    c=coefficients()
    w=weights(ly)
    def logpsi(configs):
        x=np.asarray(configs)
        if x.ndim!=2 or x.shape[1]!=2*st.L or not np.isin(x,(0,1)).all():raise ValueError('occupations')
        X=np.ascontiguousarray(2*x[:,:st.L]+x[:,st.L:],np.int8)
        o=np.stack([st.shift(X,j,False) for j in range(len(w))],axis=1)
        a=w*o[...,1]*np.exp(o[...,0]-o[...,0].max(-1,keepdims=True))
        total=a.sum(-1)
        if (abs(total)<1.e-10*abs(a).sum(-1)).any():raise ArithmeticError('near cancellation')
        V=8*(X==3).sum(-1)-st.L*REF[ly]
        b=np.zeros(len(X));k=np.zeros_like(b)
        for j in range(len(w)):
            p=np.zeros((len(X),8*st.L+1,2))
            st.core(*st.args,len(X),ptr(X),j,0,ptr(p))
            if not np.isfinite(p).all() or abs(p[:,0,1]-o[:,j,0]).max()>1.e-7:
                raise ArithmeticError('failed component')
            b+=a[:,j]*p[:,0,0]
            k+=a[:,j]*(V*p[:,0,0]-p[:,1:,0].sum(-1))
        h=features(1-b/total,k/total,ly)@c
        return o[...,0].max(-1)+np.log(abs(total))+np.log1p(h)+1j*np.where(total<0,np.pi,0.)
    return logpsi

def benchmark(ly,n=40):
    from validate import parse
    import direct_candidate
    from bare_fit import inputs
    from step_curve import basis
    f=build(f'{ly}/state.npz')
    g=direct_candidate.build(f'{ly}/state.npz')
    b=inputs(ly,'bridge')[2]
    with np.load(f'bridge{ly}_part0.npz') as z:
        X=parse(z['X'][0,:n]);w=weights(ly)
        l,s,e=combine(z['x'][0,:n,:len(w)],w)
    raw=l+1j*np.where(s<0,np.pi,0.)
    with open('step_coeff.csv') as fin:
        m=np.array([float(x['increment']) for x in csv.DictReader(fin) if x['fit']=='mixed'])
    for name,fn,expected in [('bare',f,raw+np.log1p(b[0,:n,0]@coefficients())),
                             ('mixed',g,raw+np.log1p(basis(e,ly)@m))]:
        first=fn(X[:2])
        cpu=time.process_time();wall=time.perf_counter()
        v=fn(X)
        cpu=time.process_time()-cpu;wall=time.perf_counter()-wall
        err=max(abs(v-expected).max(),abs(first-v[:2]).max())
        print(ly,name,len(v),'error',err,'CPU ms/row',cpu*1000/n,'wall ms/row',wall*1000/n,flush=True)
        assert err<1.e-8
if __name__=='__main__':
    for ly in (16,32):benchmark(ly)
