"""Freeze the partial-regression direction from q. No energy fit on the alternating endpoints."""
from gauss import *
def channel(x,d,n,t):
    return np.concatenate([calc(x,d,n,t)[:,np.r_[:10,20:40]],gauss(x,d,n,1.)[:,:1]],1)
def make(id):
    a=getj('gauss'+id)['test'];q=np.array(a['sigma1']['step'])-np.array(a['full']['step'])
    t=q[np.r_[:30,31]];y=bank('q'+id)[:8,::2];d,n,tri=geom(y)
    x=y[:,:,7:].reshape(-1,d*n)
    c=np.vstack([channel(x[i:i+128],d,n,tri)[:,:,0] for i in range(0,len(x),128)]).mean(0)
    return dict(coeff=t.tolist(),centerPerParticle=(c/n).tolist(),offsetPerParticle=-(c@t)/n)
def check(id,dirs):
    y=bank('f'+id);d,n,tri=geom(y);r=90 if d==3 else 30
    src='S74' if d==2 else 'B90'
    models={}
    for name,base,scale in [('own',id,1.),('transport',src,1.),('otherDimension','S74' if d==3 else 'B90',np.sqrt(r/(30 if d==3 else 90)))]:
        q=dirs[base];c=np.array(q['centerPerParticle'])*n;t=np.array(q['coeff'])*scale
        models[name]=(t,c)
    t,c=models['own'];models['raw']=(np.r_[np.zeros(30),t[-1]],c)
    models['sqrt']=(t*np.sqrt(r)/(7*t[-1]),c)
    models['short']=(t*np.isin(np.arange(31),[0,1,2,3,4,10,11,12,20,21,22,30]),c)
    keys=list(models);T=np.stack([a for a,b in models.values()]);off=np.array([a@b for a,b in models.values()])
    E=y[:,:,5];x=y[:,:,7:].reshape(-1,n*d);A=[]
    for i in range(0,len(x),128):
        z=T@channel(x[i:i+128],d,n,tri)
        A.append(np.stack([z[:,:,0]-off,5e5/(n*r*r)*np.sum(z[:,:,1:]**2,axis=2)],-1))
    a=np.vstack(A).reshape(*y.shape[:2],len(keys),2);out={}
    for k,name in enumerate(keys):
        v,g=a[:,:,k,:].transpose(2,0,1)
        def score(t):
            W=np.exp(2*np.arcsinh(v*t));b=leave(E)-leave(W*(E+t*t*g/(1+(v*t)**2)))/leave(W)
            return dict(gain=err(b),ess=W.mean()**2/(W*W).mean(),peak=W.max()/W.mean())
        scale=-leave(v*(E-E.mean()))/leave(g)
        out[name]=dict(score(1),half=score(.5),negative=score(-1),kinetic=g.mean(),predictedScale=err(scale),mean=v.mean(),std=v.std())
    store('transfer'+id,out)
    print(id,[(k,np.round(a['gain'],3),round(a['ess'],3)) for k,a in out.items()],flush=True)
if __name__=='__main__':
    keys=['S74','S114','B90','X90'];dirs={id:make(id) for id in keys}
    store('residuals',dirs)
    for id in ['S74','B90','S114','X90']:
        while not (J/('f'+id+'.json')).exists():time.sleep(1)
        check(id,dirs)
