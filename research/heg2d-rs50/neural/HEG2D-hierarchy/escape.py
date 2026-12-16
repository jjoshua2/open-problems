# SPDX-License-Identifier: Apache-2.0
"""Small two-start mixing diagnostic for the 26-electron neural-backflow checkpoint."""
from witness import jax,j,np,save,Path,importlib,state_capped26
instance=dict(model='HEG2D',lattice='square',params=dict(N_up=13,N_dn=13,rs=50))
L=50*np.sqrt(26*np.pi)
spec=importlib.util.spec_from_file_location("old26","../state_backflow.py")
m=importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)
model=m.build(instance)
bounded=state_capped26.wrap(instance,model)
params=dict(np.load('../bf2_frozen.npz'))
def run():
    rng=np.random.default_rng(849921)
    x=rng.random((8,52))*L
    starts=np.vstack([x,L/2+.14*(x-L/2)])
    # One mixed batch with identical initial positions and proposals for the two states.
    x=np.vstack([starts,starts])
    def measure(p,x):
        v=model(p,x[:16])[1]
        b=bounded(p,x[16:])[1]
        return j.concatenate([v,b])
    @jax.jit
    def segment(p,x,h,noise,logu):
        def step(state,z):
            x,l,n=state
            y=(x+z[0]*h[:,None])%L
            val=measure(p,y)
            ok=z[1]<2*(val-l)
            return (j.where(ok[:,None],y,x),j.where(ok,val,l),n+ok),None
        return jax.lax.scan(step,(x,measure(p,x),j.zeros(len(x))),(noise,logu))[0]
    h=np.full(32,.009*L)
    out=[]
    for i in range(24):
        noise=rng.normal(size=(100,16,52))
        logu=np.log(rng.random((100,16)))
        x,l,n=segment(params,x,h,np.tile(noise,(1,2,1)),np.tile(logu,(1,2)))
        rate=np.asarray(n)/100
        # mean squared magnitude of the two lowest density modes, normalized by N^2
        m2=(abs(np.exp(2j*np.pi*np.asarray(x).reshape(-1,26,2)/L).mean(1))**2).mean(1)
        out.append(dict(mode=m2.tolist(),log=np.asarray(l).tolist(),acceptance=rate.tolist(),step=(h/L).tolist()))
        if i<16:h*=np.exp(.6*(rate-.40))
        if i in (0,7,15,23):print(i+1,*[np.asarray(v).reshape(4,8).mean(1).round(4) for v in (m2,l,rate)],flush=True)
    return out
if __name__=='__main__':save('escape.json',run())
