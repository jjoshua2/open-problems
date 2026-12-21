"""How much pair-quadrupole energy is left after the spin step? Use independent chain halves."""
from stationary import *
from features import feat,old
sys.path.insert(0,".")
from origins.transfer import predict
def run(tag):
    E,F,Q,C,g,x,n,r=load_bank(tag);h=E.shape
    z=np.vstack([feat(x[i:i+144],2,old)[:,11].copy() for i in range(0,len(x),144)])
    K=5e5/n/r**2
    X=z[:,0].reshape(h);d=z[:,1:]
    A=K*np.sum(g*d,1).reshape(h);B=K*np.sum(d*d,1).reshape(h)
    D=K*np.sum(d*np.load(cache/('U'+tag+'.npy')),1).reshape(h) if tag=='star74' else np.zeros(h)
    m=h[0]//2
    F=F-F[:m].mean();X=X-X[:m].mean()
    alpha=A[:m].mean()/Q[:m].mean()
    def train(t,a):
        W=np.exp(2*t*F[:m]);W/=W.sum()
        Y=(X-a*F)[:m];E0=(E+2*t*C+t*t*Q)[:m]
        c=(D+t*A-a*(C+t*Q))[:m];b=(B-2*a*A+a*a*Q)[:m]
        return -np.sum(W*((E0-np.sum(W*E0))*Y+c))/np.sum(W*b)
    def score(t,a,u):
        v=u*(X-a*F);w=np.exp(2*(t*F+np.arcsinh(v)))
        l=u/np.sqrt(1+v*v);p=t-a*l
        H=E+2*p*C+2*l*D+p*p*Q+2*p*l*A+l*l*B
        def val(x):return leave(x[m:].mean(1))
        return val(w*H)/val(w),w[m:].mean()**2/np.mean(w[m:]**2)
    t=pt.refit(E[:m],F[:m],Q[:m],C[:m])
    if tag.startswith('bare'):t=predict(r)
    v=dict(alpha=alpha,corr=alpha*np.sqrt(Q[:m].mean()/B[:m].mean()),t=t)
    for name,b,a in [('raw',0,0),('after',t,0),('orthogonal',t,alpha)]:
        u=train(b,a)
        ref,e0=score(b,0,0);y,e1=score(b,a,u)
        v[name]=dict(step=u,gain=jk(ref-y),ess=[e0,e1])
    print(tag,'t,a,corr',np.round([t,alpha,v['corr']],4),'raw,after,perp',np.round([v[q]['gain'] for q in ['raw','after','orthogonal']],3),'ess',v['orthogonal']['ess'],flush=True)
    return v
if __name__=='__main__':
    d={tag:run(tag) for tag in ['bare74_30','bare114_30','BBB','star74','bare74_40','bare114_40']}
    (dest/'residual.json').write_text(json.dumps(d,indent=1))
