"""No Monte Carlo cache required. Compare archived states with native log amplitudes."""
from spin import *
from bands import fields2
import square_state
for r in [30,40,60,70,80,90]:
    g=Gas(14,r)
    path=dest.parent/f'params-rs{r}.npz'
    assert sha256(path.read_bytes()).hexdigest()==json.load(open(dest/f'export{r}.json'))['sha256']
    p=dict(np.load(path))
    np.testing.assert_array_equal(p['base'],g.p)
    np.testing.assert_array_equal(p['field'],spinvec(r))
    x=np.random.default_rng(109+r).uniform(-g.L/2,g.L/2,(16,42))
    f=portable.make(dict(model='HEG3D',lattice='sc',params=dict(rs=r,N_up=7,N_dn=7)))
    np.testing.assert_allclose([f(p,t*r)[1] for t in x],spinfn(g,p['field'])(x),atol=1e-8,rtol=0)
    print('verified cubic',r)
for r in [10,20]:
    g,c,o,s=init(f'74_{r}')
    path=dest.parent/f'square74-rs{r}.npz'
    assert sha256(path.read_bytes()).hexdigest()==json.load(open(dest/f'export74_{r}.json'))['sha256']
    p=dict(np.load(path))
    x=np.random.default_rng(701+r).uniform(-g.L/2,g.L/2,(8,148))
    f=square_state.make(74,r)
    v=np.array(json.load(open(dest/f'bands74_{r}.json'))['models']['high'])
    np.testing.assert_allclose([f(p,t*r)[1] for t in x],Fast(g,c,o,s)(x)+contract(fields2(g,x),v,1.5)[:,0],atol=1e-7,rtol=0)
    print('verified square',r)
