# SPDX-License-Identifier: Apache-2.0
"""Exact change of variables with repeated signed radial displacements."""
from solve_coupled import *
from replay_triads import stats
def bound(p):
    # Bound the pair Hessian for central image via radial/tangential eigenvalues,
    # summing the absolute contributions of other images. Grid error uses |df/dt|.
    b=4*np.pi**2*widths
    t=np.arange(0,5001)*1e-4
    r=t[:,None]*b
    f=np.exp(-r)
    tail=sum((2*b*u-1)*np.exp(-b*u) for i in [-1,0,1] for j in [-1,0,1] if i or j
             for u in [.25*(i*i+j*j)])
    def calc(z):
        return np.pi/6*(max(abs(f@z).max(),abs(((1-2*r)*f)@z).max())+np.abs(z)@(tail+1.5e-4*b))
    a,s=np.split(p,2)
    return max(calc(a+s),calc(a-s))
def basis(kind):
    return np.flatnonzero(restrict(kind)[:P])
def stepkernel(x,v,p):
    y=np.zeros_like(v)
    h=np.zeros((len(x),52,52));d=np.zeros_like(h)
    for i,c in enumerate(p):
        if c==0:continue
        s,b=modes[i]
        if s==0:_,g,H,D=kernel(x,v,b)
        else:
            xx=np.ascontiguousarray(x)
            vv=np.ascontiguousarray(v)
            u=np.empty(len(x));g=np.zeros_like(vv);H=np.zeros_like(h);D=np.zeros_like(h)
            radial(s,b,len(x),*(a.ctypes.data for a in (xx,vv,u,g,H,D)))
        y+=c*g;h+=c*H;d+=c*D
    return y,h,d
def integrate(row,p,n,kind,angles=True):
    x,u,v,e,w,log=row
    delta=-(u*u).sum(1)
    U,g,h,d=fields(x,v)
    F,G=amplitudes(U,g,h)
    idx=basis(kind)
    F=F[:,idx]
    G=G[:,idx,:]
    # Remove constants from the log amplitude to aid numerical conditioning.
    F=F-(np.arange(P)<M)[idx]*(2*np.pi-13.)
    r=np.concatenate([u[:,:,None],G.transpose(0,2,1)],axis=2)
    lin=-(G*v[:,None]).sum(2)
    for j in range(n):
        if j==0:
            move,A,D=[np.tensordot(p/n,z,axes=(0,1)) for z in (g,h,d)]
        else:move,A,D=stepkernel(x,v,p/n)
        x=x+move.reshape(x.shape)
        A+=np.eye(52)
        sign,l=np.linalg.slogdet(A)
        assert (sign==1).all()
        inv=np.linalg.inv(A)
        r=inv@r
        v=(A@v[...,None])[...,0]
        log=log+l
        delta-=(inv*D).sum((1,2))
    Q=r.transpose(0,2,1)@r
    E=e+1e6*((delta+Q[:,0,0])/DEN+energy(x)-w)
    return log,2*F,E,2e6/DEN*(lin+Q[:,0,1:]),1e6/DEN*Q[:,1:,1:]
def job(args):
    s,i,stride,p,n,k=args
    row=block(get(s),slice(i,i+1200,stride))
    return parts(row,lambda t:integrate(t,p,n,k),32)
def batches(pool,seeds,stride,p,n,k):
    jobs=pool.map(job,[(s,i,stride,p,n,k) for s in seeds for i in range(0,9600,1200)])
    for s in seeds:
        yield tuple(map(np.concatenate,zip(*(next(jobs) for _ in range(8)))))
def opt(zs,reg=.02):
    # Ridge on centered basis scales. Start near the local quadratic solution.
    def loss(a):
        f,g=zip(*(objective(a,z) for z in zs))
        return np.mean(f)+reg*(a@a),np.mean(g,0)+2*reg*a
    t=np.zeros(zs[0][1].shape[1])
    sol=minimize(loss,t,jac=True,method='BFGS',tol=3e-6)
    return sol.x
def assess(pool,name,p,n,k,stride=20,reg=.02,save=False):
    zs=list(batches(pool,train,stride,p,n,k))
    a=opt(zs,reg)
    scores=[]
    cv=[]
    for j,(s,z) in enumerate(zip(train,zs)):
        b=opt(zs[:j]+zs[j+1:],reg)
        cv.append(b.tolist())
        row=get(s)
        y=np.c_[row[5],row[3]][::stride]
        r=objective(b,z,False)
        prob=softmax(r[:,0])
        scores.append([prob@r[:,1]-softmax(y[:,0])@y[:,1],1/(len(y)*sum(prob**2))])
    print(name,n,k,round(bound(p)/max(n,1),2),np.round(np.mean(scores,0),3),np.round(np.array(scores)[:,0],2),round(np.linalg.norm(a),2),flush=True)
    if save:
        info=dict(p=p.tolist(),n=n,kind=k,a=a.tolist(),cv=cv,scores=scores,reg=reg)
        (here/f'{name}.json').write_text(json.dumps(info,indent=2))
    return a
def screen():
    rows=list(map(read,train))
    for tag in ['two','charge','full','spin']:
        for reg in ([.1,.05] if tag!='spin' else [.1]):
            p=fit_metric(rows,tag,reg)[P:]
            yield tag+str(reg),p,tag
    for t in [2,4,6,8,12]:
        for j,p in enumerate([[0,0,t,0,0,-t],[0,0,t,0,0,0],[0,0,t/2,t/2,0,-t]]):
            yield f'r{t}_{j}',np.r_[p,np.zeros(6)],'charge'
if __name__=='__main__':
    with ProcessPoolExecutor(5) as pool:
        for name,p,k in screen():
            n=int(np.ceil(bound(p)/.8))
            assess(pool,name,p,n,k,24)
