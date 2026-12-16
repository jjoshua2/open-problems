# SPDX-License-Identifier: Apache-2.0
"""Direct x64 checks on the adapters and weights named by the submission metadata."""
import hashlib,importlib.util,json
from transfer import save,Path,np
import jax
jax.config.update('jax_enable_x64',True)
import jax.numpy as j
import state_capped26,state_capped
scales=np.array([1.,.85,.7,.55,.4,.3,.25,.22,.19,.16,.14,.12,.10,.08,.06,.04])
def local(model,p,L):
    rng=np.random.default_rng(563120)
    x=rng.random((8,52))*L
    @jax.jit
    def run(p,x,noise,threshold):
        def step(state,z):
            x,l,accepted=state
            proposal=(x+z[0])%L
            ll=model(p,proposal)[1]
            ok=z[1]<2*(ll-l)
            return (j.where(ok[:,None],proposal,x),j.where(ok,ll,l),accepted+ok),None
        return jax.lax.scan(step,(x,model(p,x)[1],j.zeros(len(x))),(noise,threshold))[0]
    count=1200
    x,l,accepted=run(p,x,rng.normal(0.,.009*L,(count,*x.shape)),np.log(rng.random((count,len(x)))))
    return np.array(x),np.array(accepted)/count

def check_pin(name,s):
    for path,digest in [('adapter','adapter_sha256'),('model','sha256')]:
        assert hashlib.sha256(Path(s[path]).read_bytes()).hexdigest()==s[digest]
    spec=importlib.util.spec_from_file_location('pinned',s['adapter'])
    m=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    label=s['label']
    n,_,u,d,r=label.split('_')
    n=int(n)
    L=int(r)*np.sqrt(n*np.pi)
    instance=dict(model='HEG2D',lattice='square',params=dict(rs=int(r),N_up=int(u),N_dn=int(d),twist='Gamma'))
    model=m.build(instance)
    p=dict(np.load(s['model']))
    result={}
    if n==26:
        x,rates=local(model,p,L)
        result['acceptance']=rates.tolist()
        bounded=state_capped26.wrap(instance,model)
    else:
        x=L*np.load('probes/'+label+'.npz')['x']
        bounded=(state_capped.build_neural if 'nn_w' in p else state_capped.build)(instance)
    assert x.min()>=0 and x.max()<L
    y=L/2+(x[None]-L/2)*scales[:,None,None]
    for key,fn in [('original',model),('capped',bounded)]:
        s,log=jax.jit(fn)(p,y.reshape(-1,2*n))
        val=np.array(log).reshape(len(scales),-1)
        assert np.isfinite(val).all()
        if key=='original':sg,initial=np.array(s),val[0]
        else:
            np.testing.assert_array_equal(s,sg)
            np.testing.assert_allclose(val[0],initial,atol=1.e-8,rtol=0.)
        z=2*(val-val[:1])+2*n*np.log(scales[:,None])
        result[key]=z.tolist()
    a=np.array(result['original'])[1:]
    b=np.array(result['capped'])[1:]
    i=a.min(1).argmax()
    print(name,scales[1+i],round(a[i].min(),2),round(a[i].max(),2),round(b.max(),2),flush=True)
    jax.clear_caches()
    return result
if __name__=='__main__':
    pins=json.loads(Path('pins.json').read_text())
    out={name:check_pin(name,row) for name,row in pins.items()}
    save('witness.json',dict(scales=scales.tolist(),cases=out))
