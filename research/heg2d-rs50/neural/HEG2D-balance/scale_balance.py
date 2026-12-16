# SPDX-License-Identifier: Apache-2.0
"""Transfer the six charge fields from the mean-square gradient projection."""
from laws import *
from finite_coupled import bound
report=json.loads((out/'projection.json').read_text())
out=Path("balance")
test=[648011,648012,648113,648114]
p0=par[:6].copy()
q0=np.array(report['stein'][0])
def predict():
    norm=[np.mean(np.sum(np.load(f"path/phys{s}.npz")["u"]**2,axis=1)) for s in dev]
    scale=tau/L**2*np.sqrt(np.mean(norm)/(q0@report['G']@q0))
    (out/"scale.json").write_text(json.dumps(dict(gradient_norm2=norm,scale=float(scale),relative=float(scale*report["stein"][1])),indent=2))
    return scale
def trials(scale):
    return dict(low=.7*p0,mid=.85*p0,learned=p0,high=1.15*p0,
                score=q0,kinetic=scale*q0,boost=1.25*q0,large=1.5*q0)
def trial(row,p):
    x,u,v,e,w,log=row
    result={}
    h=.125
    par[:6]=p
    assert h*bound(np.r_[p,np.zeros(6)]) < .80
    B=potential(x)
    r=np.zeros((len(x),52,2))
    r[:,:,0]=u
    delta=-dot(u,u)
    for j in range(8):
        g,H,D,f,b=fields(x,v)
        if j==0:
            F=B[0][:,2]+f[:,1]
            r[:,:,1]=B[1][:,:,2]+b[:,:,1]
            lin=dot(r[:,:,1],v)
        A=np.eye(52)+h*H
        sign,l=np.linalg.slogdet(A)
        assert (sign==1).all()
        inv=np.linalg.inv(A)
        r=inv@r
        v=(A@v[...,None])[...,0]
        x=x+h*g.reshape(x.shape)
        delta-=h*np.einsum('nij,nij->n',inv,D)
        log=log+l
        if j+1 ==8:
            t=h*(j+1)
            grad=r[:,:,0]+t*r[:,:,1]
            val=e+1.e6*((delta-2*t*lin+dot(grad,grad))/DEN+energy(x)-w)
            result[str(j+1)]=np.column_stack([log+2*t*F,val])
    return result

def job(arg):
    s,i,scale=arg
    with np.load((out if s in test else Path('path'))/f'phys{s}.npz') as d:
        row=tuple(d[k][i:i+400] for k in ['x','u','v','e','w','log'])
    result={}
    for name,p in trials(scale).items():
        for n,y in trial(row,p).items():result[name+n]=y
    return result

if __name__=='__main__':
    scale=predict()
    start=time.time()
    with ProcessPoolExecutor(4) as pool:
        for s in test:
            while not (out/f'phys{s}.npz').exists():time.sleep(2)
            batches=list(pool.map(job,[(s,i,scale) for i in range(0,9600,400)]))
            d={k:np.concatenate([b[k] for b in batches]).reshape(24,400,2) for k in batches[0]}
            np.savez_compressed(out/f'drift{s}.npz',**d)
            print(s,time.time()-start,flush=True)
