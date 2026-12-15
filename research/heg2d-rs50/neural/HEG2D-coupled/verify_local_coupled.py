# SPDX-License-Identifier: Apache-2.0
"""Check the complete angular state via pointwise transformed Hessians on stratified draws."""
from forward_coupled import *
from eval_coupled import fields,amplitudes,M,config,stepkernel,get
from replay_triads import stats
def test(tag,samples):
    folder=root/tag
    spec=importlib.util.spec_from_file_location('complete',folder/'state.py')
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    info=config('compressed')
    p=np.array(info['p'])/3
    a=np.array(info['pars'][tag]['a'])
    def entirely(w,x):
        y,e=calc(w,x)
        return mod.advance(y),e+mod.angular(y)
    @jax.jit
    def energy(w,x,r):
        J,g=jax.jacfwd(lambda y:entirely(w,y))(x)
        B=j.linalg.inv(J)
        def scalar(y):
            z,h=entirely(w,y)
            return h-r@z
        H=jax.hessian(scalar)(x)
        T=-(j.sum((B@B.T)*H)+r@r)*1e6/(52*L**2)
        return T,j.max(j.abs(B.T@g-r)),entirely(w,x)[0]
    for s in samples:
        start=time.time()
        idx=np.arange(10,9600,200)
        checkpoint=310052 if s%2 else 685120
        w=dict(np.load(folder/f'scaled_{checkpoint}.npz'))
        x,u,v,*_=[z[idx] for z in get(s)]
        U,g,h,_=fields(x,v)
        F,G=amplitudes(U,g,h)
        r=u+np.einsum('npi,p->ni',G,a)
        for t in range(3):
            m,H,D=stepkernel(x,v,p)
            r=np.linalg.solve(np.eye(52)+H,r[...,None])[...,0]
            x+=m.reshape(x.shape)
        raw=np.load(root/f'{s}.npz')['a'].reshape(-1,106)[idx,2:54]
        row=np.load(root/f'compressed_{s}.npz')[tag].reshape(9600,-1)[idx]
        output=[]
        for i,(y,q,t) in enumerate(zip(x,raw,r)):
            K,err,z=energy(w,q,t)
            val=float(K)+1e6*potential(y)/(26*L)
            assert float(err)<1.e-6 and np.max(abs(np.asarray(z)-y.ravel()))<1e-11
            output.append([idx[i],val,row[i,0],row[i,1],float(err)])
        np.save(root/f'physical{s}.npy',np.array(output))
        print(s,np.mean(output,0),time.time()-start,flush=True)
if __name__=='__main__':test('motion',[644371,644372,644491,644492])
