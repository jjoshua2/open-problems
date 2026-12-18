import sys
sys.path.insert(0,'nodes')
from stable import *
root=Path('modes')
def save(key,a):
    (root/'data'/(key+'.json')).write_text(json.dumps(a,indent=1,allow_nan=False)+'\n')
def source(item):
    file=Path('nodes')/ (('response-' if item in ('14_90','26_30') else 'params-')+item+'.npz')
    p=dict(np.load(file))
    g=Gas(*map(int,item.split('_')))
    np.testing.assert_array_equal(g.p,p['base'])
    return g,p['node'],p['field']
def direct_old(item):
    g,v,c=source(item)
    seed=1270000+1000*g.n+g.r
    literal=g.r==30
    initial=v.copy() if literal else zero
    if literal:v[8:10]=[.08,-.04]
    fn=Model(g,v,field=c,fused=True)
    x,t=fn.sample(seed,chains=48,count=1536)
    h=x.shape[:2]
    a=direct(g,x,v,field=c)
    e,b,l,dlog,kin,sgn=a[:,:6].T
    if literal:
        b=direct(g,x,initial,field=c)[:,0]
        dlog=det(g,x,[initial,v])[:,:,0]@np.array([-1.,1.])
    w=np.exp(-2*dlog)
    gain=pair(np.stack([w,w*b],1).reshape(*h,2),np.stack([np.ones_like(e),e],1).reshape(*h,2))
    ans=dict(seed=seed,shape=h,accept=t[1],local=descr(e.reshape(h)),kinetic_gap=se((e-kin).reshape(h)),log_rhat=rh(l.reshape(h)),gain=gain,ess=w.mean()**2/(w*w).mean(),max_weight=w.max(),share=w.reshape(h).sum(1).max()/w.sum(),literal=literal)
    ans['compression']=compression(fn,x[:,::48],seed)
    print(item,str(ans)[:630],flush=True)
    save('walk'+item,ans)
    if not literal:np.save(cache/f'interp{item}',x)
if __name__=='__main__':
    for item in sys.argv[1:]:direct_old(item)
