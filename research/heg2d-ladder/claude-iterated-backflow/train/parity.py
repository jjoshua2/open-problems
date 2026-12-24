"""parity.py CKPT INST : exported state.py against the trainer's log psi and the compiled one, on the checkpoint's walkers and random points"""
from vmc import *;import state;from cpsi import Psi
s=dict(np.load(sys.argv[1],allow_pickle=True));c=make_cfg(**json.loads(str(s['cfg'])));p={k[2:]:np.asarray(v) for k,v in s.items() if k.startswith('p_')};f=state.build(json.load(open(sys.argv[2])));m=Model(c)
x=np.r_[s['x'][:4],np.random.default_rng(1).uniform(size=(4,2*c.n))*c.L*c.rs];a=f(p,jnp.asarray(x));b=np.array([m.logpsi(p,jnp.asarray(y))[1] for y in x]);g,l=Psi(c,p,1)(x);print('state.py - trainer',abs(np.asarray(a[1])-b).max(),'compiled - state.py',abs(l-np.asarray(a[1])).max(),'signs',bool((g==np.asarray(a[0])).all()))
