"""Commuting translation and total-spin projection of a polarized crystal."""
from bridge_wc import *
import deep,window
from train import angles
from scipy.special import gammaln
def geom(k):
    n=64 if k in ('WCfm32','FM32') else 128
    cell=8*fc.a if n==64 else fc.L
    q=2*np.pi*np.linalg.inv(cell.T)[1]
    return n,cell,q
def spin(x,q,theta,J,exact=False):
    """Bilinear spin projections on a batch of configurations, plus d log W."""
    n=theta.shape[1];c=np.cos(theta);s=np.sin(theta);beta=1/(n+1)
    g=deep.angular(n,exact)
    z=g[:,0,None]+1j*(s[:,None]*g[:,1,None]+c[:,None]*g[:,2,None])
    w=z.prod(2)*g[:,3]
    b=1/z;v=b*(c[:,None]*g[:,1,None]-s[:,None]*g[:,2,None])
    D=J@J.transpose(0,2,1)
    def bil(p):
        a=np.ascontiguousarray(p.real);u=np.ascontiguousarray(p.imag)
        d=a@D;e=u@D
        inner=lambda a,b:np.einsum('ijk,ijk->ij',a,b)
        return inner(d,a)-inner(e,u)+2j*inner(d,u)
    h=((1+beta)*np.einsum('ijk,ik->ij',b*b,D.diagonal(axis1=1,axis2=2))-beta*bil(b)-bil(v))*.25
    def peak(k):
        f=np.exp(1j*(x.reshape(len(x),n,-1)@k))
        def rho(u):
            return np.einsum('ijk,ik->ij',u,f)*np.einsum('ijk,ik->ij',u,f.conj())
        return (abs(f.sum(1))[:,None]**2+2*n-(1+beta)*(rho(b)-rho(b*c[:,None])-rho(b*s[:,None])))/(3*n*n)
    a=np.stack([w,w*h,w*peak(q),w*peak(q*0)],2).sum(1).real
    a*=np.exp(gammaln(n/2+1.5)-gammaln(1.5)-gammaln(n/2+2))
    grad=np.einsum('ij,ijk->ik',-np.einsum('ijk,ij->ik',v,w).imag,J)/w.real.sum(1)[:,None]
    return a,grad
def score(k,label,x,y,vals,grad):
    n,cell,q=geom(k)
    z=load(k);p=np.array(z['history'][-1]['p'] if n==64 else z['p'])
    assert int(p[99])==n
    if 'WC' in k:
        data=np.load(cache/('weight'+k+'.npz'))
        a,b=data['a'],data['b'];ref=load('move'+k)
    else:
        a,b=np.ones_like(y[:,:,2]),y[:,:,2];ref=load('trend'+k)
    f=np.empty((*a.shape,3,2*n+1))
    tr.slope(n,len(x),n,cell.ctypes.data,p.ctypes.data,x.ctypes.data,f.ctypes.data)
    W,T,H,res=vals.reshape(*a.shape,4).transpose(2,0,1);grad=grad.reshape(*a.shape,2*n)
    assert W.min()>0 and abs(res/W).max()<2.e-6
    out={}
    for rs in range(30,34):
        K=5.e5/n/rs**2;u=np.r_[rs-32,[np.sqrt(rs/32)-1]*2]@f
        w=np.exp(2*(u[:,:,0]-u[:,:,0].mean()));d=u[:,:,1:]
        g=(d*d).sum(2)
        e=b*(32/rs)**2+a*(y[:,:,4]*(32/rs)+K*g)
        E0=leave(w*e)/leave(w*a)
        assert abs(E0[0]-ref['rows'][str(rs)]['E'][0])<1.e-6
        ww=w*W*a
        cost=K*(T/W+(d*grad).sum(2))
        E=leave(w*W*e+ww*cost)/leave(ww)
        # Multiplying the singlet by W^(-1/2) preserves the parent's spatial distribution.
        cn=K*(T/W-.25*(grad*grad).sum(2))
        out[rs]=dict(parent=err(E0),E=err(E),cost=err(E-E0),spin=err(leave(w*a*H)/leave(ww)),
          ess=ww.mean()**2/(ww*ww).mean(),normalizedCost=err(leave(w*a*cn)/leave(w*a)),norm=err(leave(ww)/leave(w*a)))
    print(label,k,np.round([*out[32]['E'],*out[32]['cost'],*out[32]['normalizedCost'],out[32]['spin'][0]],6),flush=True)
    return out
def run(k,t,label='frozen',model=None):
    n,cell,q=geom(k);y=bank('race'+k);x=np.ascontiguousarray(y[:,:,7:]).reshape(-1,n*2)
    def ev(u,exact=False):
        a,d=(angles(u,cell,q,t) if model is None else model(u,cell,q,t))
        return spin(u,q,a,d,exact)
    v=x[::len(x)//4][:4];a,b=ev(v,True);c,d=ev(v)
    diff=abs(a-c).max(0)/a[:,0].mean();errg=abs(b-d).max()
    assert max(diff)<1.e-5 and errg<1.e-5,(diff,errg)
    if model is None:
        np.testing.assert_allclose(c,deep.dense(v,cell,q,t),rtol=1.e-8,atol=1.e-10)
        np.testing.assert_allclose(d,window.differential(v,cell,q,t)[1],atol=1.e-9)
    # A common translation must cancel before combining the signed kernels.
    j,h=ev(v+np.tile(np.array([.625,-.233]),n))
    shift=max(abs(c-j).max()/a[:,0].mean(),abs(d-h).max())
    assert shift<.00002,shift
    val,g=map(np.concatenate,zip(*(ev(x[i:i+32]) for i in range(0,len(x),32))))
    out=score(k,label,x,y,val,g)
    np.savez(cache/(label+k+'.npz'),val=val,g=g)
    store(label+k,dict(rows=out,shift=shift,check=diff,gradient=errg,t=t,q=q))
if __name__=='__main__':
    t=np.array(load('training')['history'][-1]['t'])
    for k in sys.argv[1:]:run(k,t)
