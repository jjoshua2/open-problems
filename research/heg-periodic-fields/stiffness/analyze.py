"""One gradient per chain. Off-diagonal contractions suppress the squared-noise floor."""
from metrics import *
def leave(x):
    return np.concatenate([x.mean(0,keepdims=True),(x.sum(0)-x)/(len(x)-1)])
def jk(x):
    return [x[0],x[1:].std()*np.sqrt(len(x)-2)]
def estimates(arr):
    return np.stack([arr[0],arr[1:].std(0)*np.sqrt(len(arr)-2)],-1).tolist()
def split_z(x):
    a,b=np.split(x,2,axis=1)
    def z(v):return float(v.mean()/max(1e-15,v.std(ddof=1))*np.sqrt(len(v)))
    v=x.mean(1)
    return dict(time=z((a-b).mean(1)),starts=z(v[::2]-v[1::2]))
def contract(g,G,n):
    # Common empirical Gram matrix is estimated separately in each jackknife replicate.
    A=leave(G)
    inv=np.linalg.inv(A)
    v=leave(g)
    full=2*n*np.einsum('bi,bij,bj->b',v,inv,v)
    m=np.r_[len(g),np.full(len(g),len(g)-1)]
    single=2*n*np.einsum('bij,bij->b',leave(g[:,:,None]*g[:,None,:]),inv)
    cross=full+(full-single)/(m-1)
    return cross,full
def response(f,Q,counts,raw,n):
    m=len(counts);a=raw.mean(1)/counts.mean(1)
    L=2*((raw-counts*a[:,None,:])/counts.mean(1)[:,None,:])@[-1.,1.]
    g=(L[:,None,:]@f)[:,0,:]/f.shape[1]
    result={};curves={}
    def add(key,ix,M=None):
        v=g[:,ix];G=Q[:,ix][:,:,ix]
        if M is not None:v=v@M;G=M.T@G@M
        a,b=contract(v,G,n);curves[key]=a
        result[key]=dict(cross=jk(a),plugin=b[0],naiveCost=1/b[0])
    local=[0,1,2,3];lr=[5,6,7]
    subtract=np.vstack([np.eye(4),-np.ones(4)])
    add('F',local);add('noSelf',local+[4],subtract)
    add('lr',lr);add('both',local+lr)
    for i in range(8):add(str(i),[i])
    if f.shape[2]==20:
        add('charge',[17,18,19]);add('spin12',list(range(5,17)))
    else:
        star=list(range(8,30))
        add('star',star);add('starLR',star+lr);add('fixed',[30]);add('fixedLR',[30]+lr)
        add('starF',star+local);add('starBoth',star+local+lr)
    for name,A,B in [('LRgivenF','both','F'),('FgivenLR','both','lr'),('LRgivenStar','starLR','star'),('LRgivenFixed','fixedLR','fixed'),('LRgivenStarF','starBoth','starF')]:
        if A in curves:result[name]=jk(curves[A]-curves[B])
    result['grad']=estimates(leave(g))
    return result
def spectrum(z,tag,f,n,r,e):
    m,b=e.shape
    S=leave(z['spectrum']);s=S[:,:,0];y=S[:,:,1]
    x=ix*4*np.pi/n;S0=free(n)
    ind=np.searchsorted(ix,shells)
    # |rho_s|^2 multiplied state has a kinetic cost plus a stationarity residual.
    u=f[:,:,5:17]
    corr=z['c'].reshape(m,b,-1)[:,:,5:17]
    cov=leave((u*e[:,:,None]+corr).mean(1))-leave(u.mean(1))*leave(e.mean(1))[:,None]
    dim=n*r*r/1.e6
    k=x[ind]/(2*s[:,ind]);error=dim*cov/s[:,ind]
    fs=leave((u*u).mean(1))/s[:,ind]**2-1
    return dict(shell=ix.tolist(),q=np.sqrt(x).tolist(),charge=estimates(y),spin=estimates(s),free=S0.tolist(),
                enhancement=estimates(s/S0),smallSlope=estimates(s/np.sqrt(x)),dispShell=shells.tolist(),feynman=estimates(k),
                correction=estimates(error),trial=estimates(k+error),fluctuation=estimates(fs),S1checks=split_z(f[:,:,5]))
def run(tag,extended=False):
    mtx='extended' if extended else 'metric'
    z=np.load(cache/(mtx+tag+'.npz'));n=int(z['n']);r=int(z['r']);e=z['e'];f=z['f'].reshape(*e.shape,-1)
    q=z['q'] if extended else z['q'].reshape(*e.shape,20,20).mean(1)
    w=np.load(cache/('ring'+tag+'.npy')).reshape(*e.shape,2,9)
    counts=w[:,:,:,0];raw=w[:,:,:,1];res=raw-w[:,:,:,2]
    def gap(a):
        X=leave(a.mean(1))/leave(counts.mean(1))
        return jk(X@[-1.,1.])
    D=leave(res.mean(1))/leave(counts.mean(1))
    est=(res-counts*D[0])/counts.mean((0,1))
    ans=dict(n=n,r=r,h=e.shape,rawGap=gap(raw),gap=gap(res),gapChecks=split_z(est@[-1.,1.]))
    for key,R in [('res',res),('raw',raw)]:
        ans[key]=response(f,q,counts,R,n)
    if extended:
        fld=f[:,:,-1];b=e.shape[1]
        U=z['c'][:,-1].reshape(e.shape);qq=z['diag']
        # Centering affects only a constant in the exponential. Evaluate symmetric finite steps.
        def value(t):
            wt=np.exp(2*t*(fld-fld.mean()))
            E=e+2*t*U+(5e5/n/r**2)*t*t*qq
            u=leave((E*wt).mean(1))/leave(wt.mean(1))
            v=leave((res*wt[:,:,None]).mean(1))/leave((counts*wt[:,:,None]).mean(1))
            return u,v@[-1,1],wt.mean()**2/(wt*wt).mean()
        a,_,_=value(0.)
        def step(t):
            p,dp,rp=value(t);b,db,rb=value(-t)
            return dict(even=jk((p+b)/2-a),odd=jk((p-b)/2),response=jk((dp-db)/2),ess=min(rp,rb),
                        cost=jk(((p+b)/2-a)*1e-6*r**2/(.5*(dp-db))**2))
        ans.update(fixed=step(.008),half=step(.004))
    else:
        ans['spectrum']=spectrum(z,tag,f,n,r,e)
        ans.update(fd=float(z['err']),identity=float(z['identity']))
    print(tag,[(k,round(a['cross'][0]*1000,2),round(a['cross'][1]*1000,2)) for k,a in ans['res'].items() if k in ['F','lr','both','star','fixed']],flush=True)
    (out/(mtx+tag+'.json')).write_text(json.dumps(ans,indent=1,allow_nan=False))
if __name__=='__main__':
    for tag in sys.argv[1:]:
        run(tag)
        if (cache/('extended'+tag+'.npz')).exists():run(tag,True)
