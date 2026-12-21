from iterate import *
def repeat(item,j):
    g,v,c=start(item)
    w=np.load(cache/('total'+item+str(j)+'.npy'))
    u=v+w[:23];a=c+w[23:]
    seed=5100000+1000*g.n+g.r
    x,t,fn=drawnew(g,u,a,seed,40,2560)
    h=x.shape[:2];print('drawn',item,t,flush=True)
    log=fn(x).reshape(h)
    x=x[:,::2].copy();h=x.shape[:2]
    e,kin,sg,l,G,_=details(g,x,a,u)
    z=amplitude(g,x,a)
    k=5e5/g.n/g.r**2
    def field(b):return calc(g,x,b) if g.d==3 else layer(g,b,6,x)
    d=field(c)-field(a)
    q=dets(g,x,v,dress)[:,0]
    wt=np.exp(2*(q[:,0]+z[:,0]+d[:,0]-l))
    E=z[:,4]*1e6/g.n/g.r-k*(z[:,2]+q[:,2]+((z[:,6:]+q[:,3:])**2).sum(1)-(d[:,2:]**2).sum(1))
    gain=pair(np.stack([wt,wt*E],1).reshape(*h,2),np.stack([np.ones_like(e),e],1).reshape(*h,2))
    ans=dict(seed=seed,local=descr(e.reshape(h)),gap=se((e-kin).reshape(h)),logrh=rh(log),accept=t[1],gain=gain,ess=wt.mean()**2/(wt@wt/len(wt)))
    print(item,ans,flush=True)
    (out/'data'/('repeat'+item+'.json')).write_text(json.dumps(ans,indent=1))
if __name__=='__main__':
    for s in sys.argv[1:]:repeat(s.split('-')[0],int(s.split('-')[1]))
