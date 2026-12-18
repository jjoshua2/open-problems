from newwalk import *
from rs90 import state as standalone
from cells import target,donors
import state_wave,hashlib
path=Path('wave/rs90/params.npz')
assert hashlib.sha256(path.read_bytes()).hexdigest()==json.load(open(out/'export.json'))['sha256']
for item in ['14_90']+list(donors):
    n,r=map(int,item.split('_'))
    if n==14:
        g,c,o,s=init(item)
        p=dict(np.load(path))
        a=Fast(g,np.r_[Fast(g,c,o,s).c,p['residual']],7,s)
    else:
        g=target(item)
    instance=dict(model=f'HEG{g.d}D',lattice='sc' if n==14 else 'square',params=dict(rs=r,N_up=g.u,N_dn=n-g.u))
    if n!=14:
        p=state_wave.params_for(instance)
        a=Fast(g,p['coeff'],2,None)
    reference=state_wave.make(instance)
    parameters=state_wave.params_for(instance)
    x=g.draw(seed=520100,chains=4,count=1,burn=48)[:,0,7:].copy()
    z=np.array([reference(parameters,r*q) for q in x])
    np.testing.assert_allclose(z[:,1],a(x),atol=1e-8,rtol=0.)
    if n==14:
        fun=standalone.make(instance)
        np.testing.assert_allclose(z,[fun(p,r*q) for q in x],atol=1e-8,rtol=0.)
    print('verified',item)
