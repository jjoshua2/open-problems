# SPDX-License-Identifier: Apache-2.0
"""Local energy via the forward pullback Hessian. No integration by parts."""
from local_coupled import *
folder=Path('evolve/split')
spec=importlib.util.spec_from_file_location('state',folder/'state.py')
state=importlib.util.module_from_spec(spec)
spec.loader.exec_module(state)
f=state.build_reference(dict(model='HEG2D',lattice='square',params=dict(N_up=13,N_dn=13,rs=50.)))
shells=(1,2,4,5,8,9,10,13)
q=np.asarray([(a,b) for a in range(-4,5) for b in range(-4,5)
              if a*a+b*b in shells and (a>0 or (a==0 and b>0))])
k=j.asarray(2*np.pi*q)
mask=(np.sum(q*q,axis=1)[:,None]==shells).astype(float)
scale=j.asarray(mask/mask.sum(0))
spin=j.where(j.arange(26)<13,1.,-1.)[:,None]
def calc(w,x):
    y=x.reshape(26,2)
    a=y@k.T
    c,s=spin*j.cos(a),spin*j.sin(a)
    p=(k/j.linalg.norm(k,axis=1)[:,None])*(scale@w['flow'])[:,None]
    z=(y+(s*c.mean(0)-c*s.mean(0))@p).reshape(52)
    e=f(w,(x*L)[None])[1][0]+state.log_extra(w,y)
    e+=state.log_extra({'triad':w['charge_delta']},z.reshape(26,2))
    t,b=state.trajectory(state.push(z,w['triad_flow']))
    return t,e+b
@jax.jit
def point(w,x,r):
    J,g=jax.jacfwd(lambda y:calc(w,y))(x)
    B=j.linalg.inv(J)
    def scalar(y):
        z,h=calc(w,y)
        return h-r@z
    H=jax.hessian(scalar)(x)
    T=-(j.sum((B@B.T)*H)+r@r)*1e6/(52*L**2)
    return T,j.max(j.abs(B.T@g-r)),calc(w,x)[0]
def measure(s,stride):
    start=time.time()
    d=np.load(root/f'state{s}.npz')
    y,u,e=d['x'],d['u'],d['e']
    raw=np.load(root/f'{s}.npz')['a'].reshape(-1,106)[:,2:54]
    w=dict(np.load(folder/f'scaled_{310052 if s%2 else 685120}.npz'))
    res=[]
    for t,i in enumerate(range(10,9600,stride)):
        a=y[i]
        K,err,z=point(w,raw[i],u[i])
        val=float(K)+1e6*potential(a)/(26*L)
        assert float(err)<1.e-6 and np.max(abs(np.asarray(z)-a.ravel()))<1e-11
        res.append([i,val,e[i],float(err)])
        if t in [0,3,11,23,47,95,239]:
            print(s,t,val,float(err),time.time()-start,flush=True)
            np.save(root/f'local{s}.npy',np.array(res))
    np.save(root/f'local{s}.npy',np.array(res))
    print(s,len(res),np.mean(res,0),np.std(res,0),time.time()-start,flush=True)
if __name__=='__main__':
    for s in map(int,sys.argv[2:]):measure(s,int(sys.argv[1]))
