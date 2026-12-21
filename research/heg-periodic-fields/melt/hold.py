from bonds import *
import draw
n=74;r=30;item='74_30'
g=SimpleNamespace(n=n,u=37,d=2,r=r,L=np.sqrt(n*np.pi))
p=draw.weights2(n,r);par=draw.pack(g,p);b=p['base']
K=5e5/n/r**2
def evaluate(y):
    X=y[:,:,7:].reshape(-1,n,2).copy()
    def grad(t):
        z=np.empty((len(X),6+2*n))
        targets.native.sample(2,n,n//2,r,b.ctypes.data,0,len(X),0,0,0,0.,X.ctypes.data,z.ctypes.data,t,None)
        return z
    T=grad(par.ctypes.data);bare=grad(None);U=T[:,6:]-bare[:,6:]
    np.testing.assert_allclose(T[:,0],y[:,:,0].ravel(),atol=1e-7,rtol=0)
    F=[];Q=[];C=[]
    for a in range(0,len(X),96):
        f,G,_=features(X[a:a+96],True)
        F.append(f);Q.append(K*(G@G.transpose(0,2,1)))
        C.append(K*(G@U[a:a+len(f),:,None])[:,:,0])
    return np.vstack(F),np.vstack(Q),np.vstack(C),T[:,5]
def freeze():
    f,q,c,e=evaluate(np.load(cache/'panel74_30.npy')[:6])
    mu=f.mean(0);f-=mu;I=np.eye(7)
    def model(M):
        V=np.column_stack([np.ones(len(f)),f@M.T])
        Y=np.column_stack([np.zeros(len(f)),c@M.T])
        H=(V.T*(e-e.mean()))@V+Y.T@V+V.T@Y
        H[1:,1:]+=M@q.sum(0)@M.T
        _,v=eigh(H,V.T@V)
        return (v[1:,0]@M/v[0,0]).tolist()
    models={k:model(m) for k,m in dict(radial=I[[6]],local=I[::2][:3],angular=I[[0,2,4]]-I[6],charge=I[[0]],split=I[[0,2,4,6]],all=I[:6]).items()}
    prior=json.load(open(rootm/'bonds74_30.json'))['fits']
    for k in ['all','local']:
        np.testing.assert_allclose(models[k][:6],prior[k]['u'],atol=1e-8)
    (rootm/'frozen.json').write_text(json.dumps(dict(mu=mu.tolist(),models=models),indent=1))
def check():
    m=json.load(open(rootm/'frozen.json'))
    y=np.load(cache/'hold74_30.npy');s=y.shape[:2]
    f,q,c,e=evaluate(y);f-=m['mu']
    def tab(a,b):return np.stack([a,b],1).reshape(*s,2)
    ref=tab(np.ones(len(e)),e)
    ans=dict(base=descr(e.reshape(s)),logrh=rh(y[:,:,0]),accept=y[:,-1,6].mean())
    tabs={}
    for key,w in m['models'].items():
        v=f@w;a=1+2*v+2*v*v
        z=a*e+2*(1+2*v)*(c@w)+(1+2*v)**2/a*np.einsum('i,bij,j->b',w,q,w)
        t=tab(a,z);tabs[key]=t
        ans[key]=dict(gain=pair(ref,t),ess=a.mean()**2/(a*a).mean(),peak=a.max()/a.mean(),halves=[pair(r,t0) for r,t0 in zip(np.split(ref,2,1),np.split(t,2,1))],starts=[pair(ref[i::2],t[i::2]) for i in [0,1]])
    ans['split_over_radial']=pair(tabs['radial'],tabs['split'])
    ans['split_over_angular']=pair(tabs['angular'],tabs['split'])
    ans['all_over_local']=pair(tabs['local'],tabs['all'])
    (rootm/'hold.json').write_text(json.dumps(ans,indent=1))
    print(ans)
if __name__=='__main__':
    if 'freeze' in sys.argv:freeze()
    else:check()
