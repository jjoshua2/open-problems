# SPDX-License-Identifier: Apache-2.0
from triads import *
def gram(seed):
    y,e,l,z=info(seed)
    # Use interleaved subsample solely for kinetic metric. 
    sel=np.arange(seed%20,len(y),20)
    mode=select(range(len(keys)))
    w=np.exp(l);w/=w.mean()
    g=0
    for sl in np.array_split(sel,15):
        f,df=fields(y[sl],z[sl],mode,True)
        A=matrix(y[sl],P[8:])
        h=(np.linalg.inv(A)@df)*np.sqrt(w[sl,None,None])
        h=h.reshape(-1,len(keys))
        g=g+h.T@h
    np.save(f'cache/k{seed}.npy',g*(1e6/DEN/len(sel)))
def moments(seed):
    y,e,l,z=info(seed)
    w=np.exp(l);w/=w.mean()
    e=e-np.mean(w*e)
    mode=select(range(len(keys)))
    f,d=map(np.vstack,zip(*(fields(y[i:i+96],z[i:i+96],mode) for i in range(0,len(e),96))))
    f-=w@f/len(w)
    b=f.T@(w[:,None]*(e[:,None]*f+2*d*1e6/DEN))/len(e)
    np.savez(f'cache/m{seed}.npz',cov=f.T@(w[:,None]*f)/len(e),b=b+b.T)
def train_models():
    a,b,var=report(train)
    M=[np.load(f'cache/m{s}.npz') for s in train]
    cov=np.mean([m['cov'] for m in M],0)
    B=np.mean([m['b'] for m in M],0)
    K=np.mean([np.load(f'cache/k{s}.npy') for s in train],0)
    force=a*np.sqrt(var)
    cost=K+B
    ridge=22*cov+.14*np.diag(K.diagonal())
    np.testing.assert_allclose(var,cov.diagonal())
    print('minimum regularized eigenvalue',np.linalg.eigvalsh((cost+ridge)/np.sqrt(np.outer(var,var))).min())
    models={}
    def fit_one(tag,idx):
        sub=np.ix_(idx,idx)
        d=np.zeros(len(keys))
        d[idx]=-np.linalg.solve((cost+ridge)[sub],force[idx])
        sd=np.sqrt(d@cov@d)
        d*=min(1,.21/sd)
        print(tag,len(idx),np.round([sd,d@force*2,d@cost@d,d@(force*2+cost@d)],4),flush=True)
        models[tag]=d
    pair=[i for i,k in enumerate(keys) if len(k)==2]
    charge=[i for i,k in enumerate(keys) if len(k)==3 and not k[-1][0]]
    spintri=[i for i,k in enumerate(keys) if len(k)==3 and k[-1][0]]
    fit_one('pair',pair)
    fit_one('charge',pair+charge)
    fit_one('spin',pair+spintri)
    fit_one('all',pair+charge+spintri)
    top=sorted(charge,key=lambda i:-abs(a[i]/b[i]))[:12]
    fit_one('compact',pair+top)
    fit_one('twelve',top)
    np.savez('models.npz',**models)
    np.savez('moments.npz',K=K,B=B,cov=cov,force=force,sem=b*np.sqrt(var))
if __name__=='__main__':
    if 'run' in sys.argv:
        with ProcessPoolExecutor(5) as pool:
            list(pool.map(gram,train))
            list(pool.map(moments,train))
    train_models()
