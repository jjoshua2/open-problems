from check import *
from scipy.special import ndtri
from scipy.stats import rankdata
tr=ct.CDLL('./wave/trace.so')
tr.layer2.argtypes=[I,I,I,R,I,P,I,P,P]
tr.layer2.restype=None
def layer(g,c,o,x):
    x=np.ascontiguousarray(x,dtype=float).reshape(-1,g.n*g.d)
    c=Fast(g,c,o,None).c
    v=np.zeros((len(x),2+g.n*g.d))
    tr.layer2(g.d,g.n,g.u,2*np.pi/g.L,o,c.ctypes.data,len(x),x.ctypes.data,v.ctypes.data)
    return v
def rh(a):
    def r(x):return rhat(ndtri((rankdata(x).reshape(x.shape)-.375)/(x.size+.25)))
    return max(r(a),r(abs(a-np.median(a))))
def diff(a):
    u=a.mean(1)
    return (u[::2].mean()-u[1::2].mean())/np.sqrt((u[::2].var(ddof=1)+u[1::2].var(ddof=1))*2/len(u))
def descr(a):
    h=a.shape[1]//2
    x=a[:,:h]-a[:,-h:]
    return dict(energy=se(a),rhat=rh(a),groups=diff(a),split=x.mean()/se(x)[1],std=a.std())
def audit(g,c,o,s,x):
    x=np.ascontiguousarray(x).reshape(-1,g.n*g.d)[:4]
    a=layer(g,c,o,x)
    b=g.draw(x=x,spec=s) if s is not None else g.draw(x=x)
    if o:
        t=draw(g,c,o,x=x,spec=s)
    else:t=g.draw(x=x,trial=forecast(14,g.r)['primary'],spec=s)
    err=[abs(t[:,0]-b[:,0]-a[:,0]).max(),abs(t[:,6:]-b[:,6:]-a[:,2:]).max()]
    delta=1e-4
    y=np.eye(g.n*g.d)*delta
    def f(h):return np.trace(layer(g,c,o,x[0]+h*y)[:,2:])
    err+=[abs((8*(f(1)-f(-1))-f(2)+f(-2))/(12*delta)-a[0,1])]
    if not o:err+=[abs(t[:,2]-b[:,2]-a[:,1]).max()]
    assert max(err)<2e-6,err
    return err
def direct(item):
    g,c,o,s=init(item)
    y=np.load(cache/f'wave{item}.npy')
    x=y[:,:,7:]
    err=audit(g,c,o,s,x)
    z=layer(g,c,o,x).reshape(*y.shape[:2],-1)
    K=5e5/g.r**2/g.n
    d=y[:,:,5]
    ref=g.draw(x=x,spec=s) if s is not None else g.draw(x=x)
    ref=ref.reshape(*y.shape[:2],-1)
    G=ref[:,:,6:]+z[:,:,2:]
    np.testing.assert_allclose(ref[:,:,5]+K*(z[:,:,2:]**2).sum(2),d,atol=1e-6,rtol=1e-10)
    local=d-K*(z[:,:,1]+2*(G*z[:,:,2:]).sum(2))
    grad2=1e6/g.n/g.r*ref[:,:,4]+K*(G*G).sum(2)
    a=dict(err=err,local=descr(local),dirichlet=descr(d),log_rhat=rh(y[:,:,0]),kinetic_gap=se(local-grad2),dirichlet_gap=se(local-d))
    print(item,a['local'],a['dirichlet_gap'],a['kinetic_gap'],flush=True)
    np.savez(cache/f'truth{item}.npz',local=local,grad=G)
    save('energy_'+item,a)
def walk_stats(seed):
    g,c,o,s=init('14_90')
    old=seed in [351000,381000]
    if old:c,o=old3(90),0
    x=np.load(cache/f'rw{seed}.npy')
    err=audit(g,c,o,s,x)
    y=g.draw(x=x,spec=s).reshape(*x.shape[:2],-1)
    z=layer(g,c,o,x).reshape(*x.shape[:2],-1)
    K=5e5/g.r**2/g.n
    G=y[:,:,6:]+z[:,:,2:]
    d=y[:,:,5]+K*(z[:,:,2:]**2).sum(2)
    local=d-K*(z[:,:,1]+2*(G*z[:,:,2:]).sum(2))
    grad2=1e6/g.n/g.r*y[:,:,4]+K*(G*G).sum(2)
    logs=y[:,:,0]+z[:,:,0]
    np.save(cache/f"local{seed}",local)
    if old:
        b=g.draw(x=x[:2],trial=forecast(14,g.r)['primary'],spec=s).reshape(2,x.shape[1],-1)
        err.append(abs(b[:,:,5]-local[:2]).max())
        assert err[-1]<1e-6
    # The common fixed-spectrum state is used to evaluate both Dirichlet quotients.
    v=layer(g,init('14_90')[1] if old else old3(90),6 if old else 0,x).reshape(z.shape)
    w=np.exp(2*(v[:,:,0]-z[:,:,0]))
    e=y[:,:,5]+K*(v[:,:,2:]**2).sum(2)
    sums=np.stack([np.ones_like(w),d,w,w*e],2).sum(1)
    def gain(a):return (1 if old else -1)*(a[...,1]/a[...,0]-a[...,3]/a[...,2])
    jk=gain(sums.sum(0)-sums)
    pair=[gain(sums.sum(0)),jk.std()*np.sqrt(len(jk)-1)]
    ans=dict(err=err,pair=pair,ess=w.mean()**2/(w*w).mean(),local=descr(local),dirichlet=descr(d),kinetic_gap=se(local-grad2),dirichlet_gap=se(local-d),prefix={})
    for h in sorted({32,64,128,256,512,x.shape[1]}):
        ans['prefix'][h]=[rh(local[:,:h]),rh(logs[:,:h])]
    print(seed,ans['prefix'],pair,ans['local']['energy'],ans['kinetic_gap'],flush=True)
    ans['compression']=compression(Fast(g,c,o,s),x[:,np.linspace(0,x.shape[1]-1,32).astype(int)],seed)
    save(f'random{seed}',ans)
if __name__=='__main__':
    for item in sys.argv[1:]:
        if '_' in item:direct(item)
        else:walk_stats(int(item))
