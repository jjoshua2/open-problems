"""Linear variational subspace of four nodal derivatives, with explicit signs at crossings."""
from fluid import *
def basis(p):
    m=np.zeros((4,len(p)));m[0,67]=m[1,68]=.005
    m[2,16:24]=p[16:24];m[3,24:32]=p[24:32]
    return m
def tangent(n,r,p,y):
    x=np.ascontiguousarray(y[:,:,7:].reshape(-1,3*n))
    E=y[:,:,5].ravel();mu=E.mean();l=y[:,:,0].ravel();s=y[:,:,1].ravel()
    cols=[];hc=[];delta=.0004
    for b in basis(p):
        a,bm=[call(p+z*b,n,r,x) for z in [delta,-delta]]
        da=a[:,1]*s*np.exp(a[:,0]-l);db=bm[:,1]*s*np.exp(bm[:,0]-l)
        cols.append((da-db)/(2*delta))
        hc.append((da*(a[:,5]-mu)-db*(bm[:,5]-mu))/(2*delta))
    g=np.column_stack(cols);h=np.column_stack(hc)
    h-=(E-mu)[:,None]*g.mean(0);g-=g.mean(0)
    S=g.T@g/len(g);M=g.T@h/len(g);M=(M+M.T)*.5
    B=g.T@(E-mu)/len(g)
    scale=np.sqrt(S.diagonal());kappa=np.linalg.eigvalsh(M/np.outer(scale,scale))
    ridge=max(0.,.06*np.median(M.diagonal()/scale**2)-kappa.min())
    M+=np.diag(ridge*scale**2)
    from scipy.linalg import eigh
    w,t=eigh(np.block([[np.zeros((1,1)),B[None]],[B[:,None],M]]),np.block([[np.ones((1,1)),np.zeros((1,len(B)))],[np.zeros((len(B),1)),S]]))
    u=t[1:,0]/t[0,0]
    u*=min(1.,.22/np.sqrt(u@S@u),1.2/max(abs(u)))
    return u,dict(forecast=-w[0],u=u.tolist(),cov=B.tolist(),metric=S.tolist(),curvature=M.tolist(),ridge=ridge,eig=kappa.tolist())
def compare(pa,pb,n,r,y):
    x=np.ascontiguousarray(y[:,:,7:].reshape(-1,n*3));h=y.shape[:2]
    b=call(pb,n,r,x)
    E=y[:,:,5];W=np.exp(2*(b[:,0].reshape(h)-y[:,:,0]))
    e=b[:,5].reshape(h)
    val=leave(E.mean(1))-leave((W*e).mean(1))/leave(W.mean(1))
    return dict(gain=jk(val),ess=W.mean()**2/(W*W).mean(),crossing=np.mean(y[:,:,1]!=b[:,1].reshape(h)),peak=W.max()/W.mean())
def run(n,r):
    p=np.array(json.loads((dest/('fluid%d_%d.json'%(n,r))).read_text())['traj'][-1]['params'])
    y=np.load(cache/('fluid%d_%d.npy'%(n,r)));t,a=tangent(n,r,p,y[:8,::2]);b=basis(p)
    q=p+t@b
    a['held']=compare(p,q,n,r,y[8:]);a['params']=q.tolist()
    print(n,r,'nodes',t,a['forecast'],a['held'],flush=True)
    z=draw(q,n,r,25000000+r,(16,720),2100)
    a['new']=stats(z);a['reverse']=compare(q,p,n,r,z)
    np.save(cache/('node3%d_%d'%(n,r)),z)
    print(n,r,'rev',a['reverse'],a['new'],flush=True)
    # Refit the physical amplitude while holding the newly chosen nodes fixed.
    v,a['amp']=update(z[:8],n,r,q)
    a['amp']['params']=v.tolist();a['amp']['held']=compare(q,v,n,r,z[8:])
    print(n,r,'amp',a['amp']['held'],flush=True)
    (dest/('nodes%d_%d.json'%(n,r))).write_text(json.dumps(a,indent=1))
if __name__=='__main__':
    for tag in sys.argv[1:]:run(*map(int,tag.split('_')))
