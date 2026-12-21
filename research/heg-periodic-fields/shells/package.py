from features import *
import importlib.util
def module(path):
    spec=importlib.util.spec_from_file_location('trial',path)
    obj=importlib.util.module_from_spec(spec);spec.loader.exec_module(obj)
    return obj
def build(d):
    base=Path('order/state%d.py'%d);path=Path('shells/state%d.py'%d)
    s=base.read_text()
    if d==2:
        s=s.split('"""Charge moments')[0]
        s=s.replace("J+=correction(xp,pos,L,params['shell_mu'],params['shell_w'])","J+=star_log(xp,pos,L,params['star_mu'],params['star_w'])")
        parent='compact74_30';training='direct74';name='star74_30'
    else:
        s=s.replace('        return sign, base + t /','        base+=star_log(xp,pos,L,params["star_mu"],params["star_w"])\n        return sign, base + t /')
        parent='tcs14_30';training='qdraw';name='star14_30'
    assert s.count('star_log(')==1
    path.write_text(s+'\n'+Path('shells/star.py').read_text())
    z=json.load(open(dest/(training+'.json')))
    p=dict(np.load('order/'+parent+'.npz'))
    fit=z['model']['all'];ix=fit['ids']
    if d==2:
        p.pop('shell_w');p.pop('shell_mu')
    p.update(star_mu=np.array(z['mu'])[ix],star_w=np.array(fit['coef']))
    np.savez('shells/'+name+'.npz',**p)
    inst=dict(model='HEG3D',lattice='sc',params=dict(N_up=7,N_dn=7,rs=30))
    state=module(path)
    fn=state.make(74,30) if d==2 else state.make(inst)
    if d==2:
        data=np.load(cache/'star74.npy')[:,0];x=data[:,7:];target=data[:,0]
    else:
        x=np.load(cache/'qdraw.npz')['x'][:,0]
        ref=module(base).make(inst)
        target=np.array([ref(p,30*t)[1] for t in x])
    f=np.concatenate([feat(x,d,w)[:,:,0] for w in (old,narrow(d))],1)[:,ix]
    val=(f-p['star_mu'])@p['star_w']
    if d==3:target+=np.arcsinh(val)+(val/np.hypot(1,val))**3/6
    err=max(abs(np.array([fn(p,t*30)[1] for t in x])-target))
    assert err<1.e-7,err
    def value(a):
        L=(np.pi*(len(a)//d)*(1 if d==2 else 4/3))**(1/d)
        return state.star_log(np,a.reshape(-1,d),L,p['star_mu'],p['star_w'])
    y=x[0];dx=1.e-5*np.eye(len(y))
    g=np.concatenate([feat(y[None],d,w)[0,:,1:] for w in [old,narrow(d)]],0)[ix]
    v=val[0];h=1/np.hypot(1,v)
    exact=(p['star_w']@g)*(h+.5*v*v*h**5)
    eps=max(abs(np.array([value(y+t)-value(y-t) for t in dx])/2.e-5-exact))
    assert eps<1.e-7,eps
    return dict(log=err,grad=eps)
if __name__=='__main__':
    tests={str(d):build(d) for d in (2,3)}
    print(tests)
    (dest/'package.json').write_text(json.dumps(tests,indent=1))
