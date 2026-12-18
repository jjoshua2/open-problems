"""Independent walk of each spin model, including paired reverse comparisons."""
from spin import *
def confirm(r):
    g,c,s,v,p,fn=setup(r)
    a=spinvec(r);f=spinfn(g,a)
    seed=610000+100*r
    x,t=f.walk(seed,count=1536)
    print(r,'drawn',t,flush=True)
    K=5e5/g.n/r**2
    H=x.shape[:2]
    ref=g.draw(x=x)
    y=calc(g,x,a)
    grad=ref[:,6:]+y[:,2:]
    local=ref[:,5]-K*(y[:,1]+((ref[:,6:]+grad)*y[:,2:]).sum(1))
    ell=ref[:,0]+y[:,0]
    kin=1e6/g.n/r*ref[:,4]+K*(grad**2).sum(1)
    primary=np.stack([np.ones_like(local),local],1).reshape(*H,2)
    result=dict(seed=seed,step=t[0],accept=t[1],local=descr(local.reshape(H)),
                log_rhat=rh(ell.reshape(H)),kinetic_gap=se((local-kin).reshape(H)))
    diff=[]
    for j,u in enumerate(chunks(x,1024)):
        z,w=fields(g,c,s,v,u)
        raw=np.asarray(json.load(open(dest/f'project{r}.json'))['raw'])
        vals=np.stack([z[:,44]+z[:,45],w,contract(z,raw,6)],1)
        delta=vals-y[j*1024:j*1024+len(u),np.r_[0,2:44]][:,None,:]
        diff.append(np.stack([delta[:,:,0],K*(delta[:,:,1:]**2).sum(2)],2))
    d=np.vstack(diff)
    for j,label in enumerate(['B','free','raw']):
        w=np.exp(2*d[:,j,0])
        sums=np.stack([w,w*(local+d[:,j,1])],1).reshape(*H,2)
        result[label]=dict(gain=pair(sums,primary),ess=w.mean()**2/(w*w).mean(),
                           share=w.reshape(H).sum(1).max()/w.sum())
    print(r,result,flush=True)
    result['compression']=compression(f,x[:,np.linspace(0,H[1]-1,32).astype(int)],seed)
    record(f'spin{r}',result)
    np.save(cache/f'sx{r}',x);np.save(cache/f'se{r}',local.reshape(H))
if __name__=='__main__':
    for r in sys.argv[1:]:confirm(int(r))
