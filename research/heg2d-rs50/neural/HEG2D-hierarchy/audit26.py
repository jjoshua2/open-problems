# SPDX-License-Identifier: Apache-2.0
"""Check the separate 26-electron research adapters directly in output coordinates."""
import importlib.util
from transfer import np,Path,save
import jax
jax.config.update("jax_enable_x64",True)
instance=dict(model='HEG2D',lattice='square',params=dict(N_up=13,N_dn=13,rs=50))
L=50*np.sqrt(26*np.pi)
scales=np.array([1.,.85,.7,.55,.4,.3,.25,.22,.19,.16,.14,.12,.10,.08,.06,.04])
x=np.load('../verification/backflow/configs.npz')['x'][:4]
y=L/2+(x[None]-L/2)*scales[:,None,None]
def verify(state,files):
    spec=importlib.util.spec_from_file_location('research_adapter',state)
    m=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    model=jax.jit(m.build(instance))
    out={}
    for fname in files:
        log=np.array(model(dict(np.load(fname)),y.reshape(-1,52))[1]).reshape(len(scales),4)
        assert np.isfinite(log).all()
        change=log-log[:1]
        print(fname,change[1:].max(),flush=True)
        out[str(fname)]=change.tolist()
    jax.clear_caches()
    return out
if __name__=='__main__':
    d=dict(scales=scales.tolist())
    d.update(verify('../state_backflow.py',['../bf2_frozen.npz']))
    for name in ('HEG2D-coupled/coupled/motion','HEG2D-laws/laws/coulomb4_8'):
        root=Path('..')/name
        d.update(verify(root/'state.py',sorted(root.glob('scaled_*.npz'))))
    save('audit26.json',d)
