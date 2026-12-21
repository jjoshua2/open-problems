from iterate import *
def validate(item,j):
    g,v,c=start(item)
    prev=np.zeros(23+len(c))
    if j>1:prev=np.load(cache/('total'+item+str(j-1)+'.npy'))
    st=np.load(cache/(('steps' if j==1 else 'next'+str(j))+item+'.npz'))
    w=prev+st['8']
    seed=4000000+100000*j+g.n*1000+g.r
    u=v+w[:23];a=c+w[23:]
    x,t,fn=drawnew(g,u,a,seed,32,1280)
    h=x.shape[:2]
    e,kin,sg,l,G,_=details(g,x,a,u)
    k=5e5/g.n/g.r**2
    z=amplitude(g,x,a)
    def field(b):return calc(g,x,b) if g.d==3 else layer(g,b,6,x)
    F=field(a)
    ans=dict(seed=seed,local=descr(e.reshape(h)),gap=se((e-kin).reshape(h)),logrh=rh(l.reshape(h)),accept=t[1])
    def comp(label,vec):
        d=field(c+vec[23:])-F
        q=dets(g,x,v+vec[:23],dress)[:,0]
        wt=np.exp(2*(q[:,0]+z[:,0]+d[:,0]-l))
        E=z[:,4]*1e6/g.n/g.r-k*(z[:,2]+q[:,2]+((z[:,6:]+q[:,3:])**2).sum(1)-(d[:,2:]**2).sum(1))
        gain=pair(np.stack([wt,wt*E],1).reshape(*h,2),np.stack([np.ones_like(e),e],1).reshape(*h,2))
        ans[label]=dict(gain=gain,ess=wt.mean()**2/(wt@wt/len(wt)),peak=wt.max()/wt.mean())
    comp('previous',prev)
    if j>1:comp('start',prev*0)
    else:comp('one',st['1'])
    p=dict(base=g.p,field=a,node=u)
    f=tested.make(instance(g))
    err=max(abs(np.asarray([f(p,g.r*y)[1] for y in x[:,0]])-l.reshape(h)[:,0]))
    assert err<1e-6
    ans['err']=err
    print(item,j,ans,flush=True)
    tag=item+'-'+str(j)
    np.savez(out/(tag+'.npz'),**p)
    np.save(cache/('total'+item+str(j)),w)
    np.savez(cache/('walk'+tag),x=x,e=e,G=G)
    ans['compression']=compression(fn,x[:,::80],seed)['ok']
    (out/'data'/(tag+'.json')).write_text(json.dumps(ans,indent=1))
def more(item,j):
    g,v,c=start(item)
    w=np.load(cache/('total'+item+str(j-1)+'.npy'))
    z=np.load(cache/('walk'+item+'-'+str(j-1)+'.npz'))
    x=z['x'][:16,::2];e=z['e'].reshape(32,1280)[:16,::2].flatten();G=z['G'].reshape(32,1280,-1)[:16,::2].reshape(len(e),-1)
    steps,s=matrix(g,x,e,G,v+w[:23],c+w[23:])
    np.savez(cache/('next'+str(j)+item),**{k:np.r_[u,a] for k,(u,a) in steps.items()})
    print('rebuild',item,j,s,flush=True)
if __name__=='__main__':
    for p in sys.argv[1:]:
        item,j=p.split('-');j=int(j)
        if j>1:more(item,j)
        validate(item,j)
