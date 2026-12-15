# SPDX-License-Identifier: Apache-2.0
"""Evaluate each frozen candidate. Controls have expectation zero under its final density."""
from finite_coupled import *
import time
ctrl=CDLL(str((here/'control.so').resolve())).control
ctrl.argtypes=[c_int,c_int]+[c_void_p]*4
ctrl.restype=None
def controls(x,u):
    x=np.ascontiguousarray(x)
    u=np.ascontiguousarray(u)
    c=np.zeros((len(x),M))
    ctrl(len(x),M//2,*(a.ctypes.data for a in (widths,x,u,c)))
    return c
def config(name):
    return json.loads((here/f'{name}.json').read_text())
def measure(row,info):
    x,u,v,e,w,log=row
    if not info:return np.c_[log,e,controls(x,u)][:,None,:]
    p,n=np.array(info['p']),info['n']
    a=np.stack([r['a'] for r in info['pars'].values()],1)
    U,g,h,d=fields(x,v)
    F,G=amplitudes(U,g,h)
    F[:,:M]-=2*np.pi-13.
    b=G.transpose(0,2,1)@a
    r=u[:,:,None]+b
    delta=-(u*u).sum(1)[:,None]-2*(v[:,None]@b)[:,0]
    log=log[:,None]+2*(F@a)
    for j in range(n):
        if j==0:move,A,D=[np.tensordot(p/n,z,axes=(0,1)) for z in (g,h,d)]
        else:move,A,D=stepkernel(x,v,p/n)
        x=x+move.reshape(x.shape)
        A+=np.eye(52)
        sign,l=np.linalg.slogdet(A)
        assert (sign==1).all()
        inv=np.linalg.inv(A)
        r=inv@r
        v=(A@v[...,None])[...,0]
        log+=l[:,None]
        delta-=(inv*D).sum((1,2))[:,None]
    E=e[:,None]+1e6*((delta+(r*r).sum(1))/DEN+(energy(x)-w)[:,None])
    c=controls(x,r[:,:,0])
    y=np.zeros((len(x),len(a.T),2+M))
    y[:,:,0]=log;y[:,:,1]=E;y[:,0,2:]=c
    return y
def part(params):
    s,i,name=params
    row=block(get(s),slice(i,i+1200))
    info=config(name) if name!='base' else None
    return np.concatenate([measure(block(row,slice(j,j+40)),info) for j in range(0,1200,40)])
def run(pool,seeds,name):
    columns=list(config(name)['pars']) if name!='base' else ['base']
    jobs=pool.map(part,[(s,i,name) for s in seeds for i in range(0,9600,1200)])
    for s in seeds:
        z=np.concatenate([next(jobs) for _ in range(8)]).reshape(24,400,len(columns),-1)
        assert np.isfinite(z).all()
        d={key:z[:,:,j,:(M+2 if j==0 else 2)] for j,key in enumerate(columns)}
        np.savez_compressed(here/f'{name}_{s}.npz',**d)
        if name!='base':
            y=np.load(here/f'base_{s}.npz')['base']
            print(s,name,[(k,np.round(pair(t,y),3).tolist(),round(float(stats(t)[3]),3)) for k,t in d.items()],flush=True)
if __name__=='__main__':
    with ProcessPoolExecutor(5) as pool:
        for name in sys.argv[2:]:
            seeds=dict(fresh=fresh,train=train,check=check,all=train+fresh,confirm=confirm)[sys.argv[1]]
            for s in seeds:
                while not (here/f'state{s}.npz').exists():time.sleep(2)
                if not (here/f'base_{s}.npz').exists():run(pool,[s],'base')
                if name!='base':run(pool,[s],name)
