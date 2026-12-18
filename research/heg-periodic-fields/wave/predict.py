from cells import *
from study import fit,indices,obj,chunks
from confirm import stats
from scipy.optimize import minimize

def constrained(d,offset,ids):
    f,Q,e=d
    x=f-f.mean(0)
    e=e-e.mean()
    K=Q.mean(0)
    R=.001*np.diag(np.maximum(K.diagonal(),1e-9))
    U=np.linalg.inv(np.linalg.cholesky((K+R)[np.ix_(ids,ids)]).T)
    def fn(v):
        c=offset.copy();c[ids]+=U@v
        a,grad,ess=obj(x,e,Q,c,1.5)
        return a+c@R@c,U.T@(grad+2*R@c)[ids]
    res=minimize(fn,np.zeros(len(ids)),method='BFGS',jac=True,tol=1.e-5,options={'maxiter':120})
    assert max(abs(res.jac))<.01
    c=offset.copy();c[ids]+=U@res.x
    return np.r_[c,-f.mean(0)@c]
def fitall(g,y,donor):
    F=[];Q=[]
    K=5e5/g.n/g.r**2
    for a in chunks(y,128):
        z=features2(g,a[:,7:])
        F.append(z[:,:,0].copy())
        Q.append(K*(z[:,:,1:]@z[:,:,1:].transpose(0,2,1)))
    d=np.vstack(F),np.vstack(Q),y[:,:,5].flatten()
    mu=d[0].mean(0)
    ids=indices(g,list(range(8)))
    B=np.eye(40)[:,ids]
    v=np.r_[np.zeros(32),-g.p[32:40]*np.sqrt([1,2,4,5,8,9,10,13])]
    alpha=np.sqrt(g.n*g.r)/144.
    pred=v*alpha
    c=params_for(*map(int,donor.split('_')),'joint')['coeff'][:-1]
    def centered(a):return np.r_[a,-mu@a]
    u=c.copy();u[32:]=pred[32:]
    M=d[1].mean(0)
    J=M[np.ix_(ids,ids)]
    u[ids]-=np.linalg.solve(J+.001*np.diag(J.diagonal()),(M@(u-c))[ids])
    models={'local':fit(d,idx=ids)[0],'predict':constrained(d,pred,ids),
            'free':fit(d,idx=ids+list(range(32,40)))[0],
            'constant':constrained(d,.2*v,ids),
            'slope':fit(d,basis=np.column_stack([B,v]))[0],
            'donor':centered(c),'compensate':centered(u)}
    return models,alpha,models['slope'][32]/v[32]
def run(item):
    g=target(item)
    t=time.time()
    model,alpha,b=fitall(g,np.load(cache/f'new{item}_411000.npy'),donors[item])
    y=np.load(cache/f'new{item}_421000.npy')
    C=np.stack(list(model.values()),1)
    L=[]
    for a in chunks(y,128):
        v=features2(g,a[:,7:]).transpose(0,2,1)@C[:-1]
        f=v[:,0]+C[-1]
        h=1+(f/1.5)**6
        L.append(np.stack([f*h**(-1/6),5e5/g.n/g.r**2*(v[:,1:]**2).sum(1)*h**(-7/3)],2))
    d=np.vstack(L).reshape(*y.shape[:2],-1,2)
    a=stats(g,y,np.concatenate([np.zeros_like(d[:,:,:1]),d],2),['base']+list(model))
    a.update(coeff={k:v.tolist() for k,v in model.items()},base=g.p.tolist(),donor=donors[item],pred=alpha,fit=b)
    save('size_'+item,a)
    print(item,round(time.time()-t,1),alpha,b,np.round(a['all_energy'],2),np.round(a['weights_ess'],2),a['by_trial']['predict']['local'],flush=True)
if __name__=='__main__':
    for item in sys.argv[1:] or donors:run(item)
