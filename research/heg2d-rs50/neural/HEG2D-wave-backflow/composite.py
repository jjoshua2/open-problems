# SPDX-License-Identifier: Apache-2.0
from flow_fit import *
from replay_triads import pair,combine,stats
def maps(x,u,v,p,steps=12):
    assert abs(p).sum()/steps<.48
    log=np.zeros(len(x))
    delta=np.zeros_like(log)
    for _ in range(steps):
        g,h,d=orbits(x,v,p/steps)
        A=h[:,0]+np.eye(52)
        sign,l=np.linalg.slogdet(A)
        assert (sign==1).all()
        inv=np.linalg.inv(A)
        u=(inv@u[...,None])[...,0]
        v=(A@v[...,None])[...,0]
        log+=l
        delta+=(inv*d[:,0]).sum((1,2))
        x=x+g.reshape(x.shape)
    return x,u,v,log,delta
def energy(x,u,v,w,p):
    y,r,_,log,dl=maps(x,u,v,p)
    corr=(((r-u)*(r+u)).sum(1)-dl)/DEN+potential(y)-w
    return np.column_stack([log,1e6*corr])
def piece(args):
    seed,i=args
    z=np.load(folder/f'prep{seed}.npz')
    a=[z[k][i:i+1200] for k in ['x','u','v','w']]
    models=dict(np.load(folder/'frozen.npz'))
    out=[]
    for p in models.values():
        out.append(np.vstack([energy(*(k[j:j+80] for k in a),p) for j in range(0,1200,80)]))
    return np.stack(out,1)
def run(seeds):
    with ProcessPoolExecutor(6) as pool:
        jobs=[(seed,i) for seed in seeds for i in range(0,9600,1200)]
        results=pool.map(piece,jobs)
        for seed in seeds:
            e=np.load(folder/f'prep{seed}.npz')['e']
            data={'base':np.stack([np.zeros_like(e),e],1).reshape(24,400,2)}
            out=np.concatenate([next(results) for _ in range(8)])
            out[:,:,1]+=e[:,None]
            for j,name in enumerate(dict(np.load(folder/'frozen.npz'))):
                data[name]=out[:,j].reshape(24,400,2)
            np.savez_compressed(folder/f'corr{seed}.npz',**data)
            print(seed,{k:pair(a,data['base']) for k,a in data.items()},flush=True)
if __name__=='__main__':run(valseeds+newseeds)
