# SPDX-License-Identifier: Apache-2.0
"""Repeat with independent random starts including both available neural baselines."""
from fit import *
import transport
from angular import allfeatures
fresh=['37_P_37_0_75','74_P_37_37_50','37_P_37_0_40','42_P_21_21_50']
def evaluate(arg):
    s,x,u,e=arg
    n,rs,L=dims(s)
    F,B=allfeatures(x,rs)
    z=packed(np.zeros(len(e)),e,F,B,np.zeros_like(F),2*n*L**2)
    params=np.array(saved['shared']['angular'][1])
    da=B@params
    d=dict(angular=series_chunk(z,params))
    # Only the spacing-scaled field is tested here.
    DEN=2*n*L**2
    y=x.copy()
    v=u.copy()
    delta=-np.sum(u*u,axis=1)
    log=np.zeros(len(x))
    lin=(u[:,None,:]@B[:,:,:7])[:,0,:]
    R=np.concatenate([u[...,None],B[:,:,:7]],axis=2)
    for j in range(8):
        _,_,g,H,D=fields(y,v,n/26)
        A=np.eye(2*n)+.125*H
        sign,ld=np.linalg.slogdet(A)
        assert (sign==1).all()
        inv=np.linalg.inv(A)
        R=inv@R
        v=(A@v[...,None])[...,0]
        delta-=.125*np.einsum('nij,nij->n',inv,D)
        log+=ld
        y+=.125*g.reshape(x.shape)
    r,B=R[:,:,0],R[:,:,1:]
    E=e+1.e6*((delta+np.sum(r*r,1))/DEN+transport.energy(y,L)-transport.energy(x,L))
    z=packed(log,E,F[:,:7],B,(r[:,None]@B)[:,0]-lin,DEN)
    d['fixed']=series_chunk(z,seedpar)
    for p in [0.,.25,.75,1.]:
        d[f'power{p}']=series_chunk(z,seedpar*(rs/50)**(p-.5))
    for name,key in [('shared','shared'),('two',groups[int('_0_' in s)][2])]:
        d[name]=series_chunk(z,np.array(saved[key]['local1_two'][1]))
    return d
def series_chunk(z,a):
    l,e,F,M,K=unpack(z)
    return np.column_stack([l+2*F@a,e+M@a+K.reshape(len(e),-1)@np.outer(a,a).ravel()])
saved=json.loads((root/'models.json').read_text())
if __name__=='__main__':
    start=time.time()
    with ProcessPoolExecutor(5) as pool:
        for s in fresh:
            n,rs,L=dims(s)
            while not (root/f'fresh{s}.npz').exists():time.sleep(1)
            r=np.load(root/f'fresh{s}.npz')
            row=r['rows'].reshape(-1,4*n+2)
            args=[(s,a[:,2:2+2*n].reshape(-1,n,2).copy(),a[:,2+2*n:].copy(),a[:,0].copy()) for a in np.array_split(row,320)]
            batches=list(pool.map(evaluate,args))
            d={k:np.concatenate([a[k] for a in batches]).reshape(32,-1,2) for k in batches[0]}
            d['base']=np.column_stack([np.zeros(len(row)),row[:,0]]).reshape(32,-1,2)
            np.savez_compressed(root/f'repeat_{s}.npz',**d,rates=r['rates'],seed=r['seed'],sha=r['sha'])
            print(s,time.time()-start,flush=True)
