from screen import *
from triangle import features
from shell_fit import compute
import state3
def evaluate(tag):
    g,v,c,*_=bank('14_30-2')
    item='14_30-2'
    Z=np.load(cache/(tag+'.npz'));x=Z['x'];h=x.shape[:2]
    u=np.array(json.load(open(dest/'quad14_30-2.json'))['results']['charge']['step'][23:27])
    z0=dets(g,x,v,dress)[:,0];z1=detq(g,x,np.r_[v,u])[:,0]
    f=amplitude(g,x,c)
    K=5e5/g.n/g.r**2
    def energy(q):
        return f[:,4]*1.e6/g.n/g.r-K*(f[:,2]+q[:,2]+((f[:,6:]+q[:,3:])**2).sum(1))
    ref=z1 if tag=='qdraw' else z0
    l=f[:,0]+ref[:,0];e=energy(ref)
    kin=f[:,4]*1.e6/g.n/g.r+K*((f[:,6:]+ref[:,3:])**2).sum(1)
    fit=json.load(open(out/'data'/('triangle'+item+'.json')))['fits']['both']
    vals=[]
    for b in chunks(x,192):
        F=features(g,b)[0].transpose(0,2,1)@fit['w']
        F[:,0]+=fit['offset']
        A=raw(g,b).transpose(0,2,1)@c[:-1];A[:,0]+=c[-1]
        def capped(m):
            a,b=limit(m[:,0],6)
            return np.column_stack([a,b[:,None]*m[:,1:]])
        vals.append(capped(A+F)-capped(A))
    d=np.vstack(vals)
    model=json.load(open(dest/'resp14_30-2.json'))
    w=np.array(model['fit']['orth']['weights'])
    mu=np.array(model['mu'])
    V=compute(g,x).transpose(0,2,1)@w;r=V[:,0]-mu@w
    W=1+2*r+2*r*r
    D=np.column_stack([.5*np.log(W),V[:,1:]*((1+2*r)/W)[:,None]])
    _,vp,cp=start('14_30')
    zp=dets(g,x,vp,dress)[:,0]
    dp=calc(g,x,cp)-calc(g,x,c)
    assert dp.shape[1]==g.n*g.d+2
    dp=np.delete(dp,1,axis=1) # calc includes a Laplacian between log value and gradient
    def tab(z,d):
        wt=np.exp(2*(z[:,0]+d[:,0]-ref[:,0]))
        return np.stack([wt,wt*(energy(z)+K*(d[:,1:]**2).sum(1))],1).reshape(*h,2)
    tables=dict(pr=tab(zp,dp),base=tab(z0,0*d),charge=tab(z1,0*d),tri=tab(z0,d),tc=tab(z1,d),ts=tab(z0,d+D),tcs=tab(z1,d+D))
    a=dict(logrh=rh(l.reshape(h)),energy=descr(e.reshape(h)),gap=se((e-kin).reshape(h)),flips=int((z0[:,1]!=z1[:,1]).sum()),ess={k:z[:,:,0].mean()**2/(z[:,:,0]**2).mean() for k,z in tables.items()})
    if tag=='qdraw':a.update(seed=int(Z['seed']),samplerErr=float(Z['err']),accept=Z['t'][1])
    for i,j in [('base','charge'),('tri','tc'),('tri','ts'),('tc','tcs'),('tri','tcs'),('pr','tri'),('pr','tc'),('pr','tcs')]:
        p,q=tables[i],tables[j]
        a[j+'_over_'+i]=dict(gain=pair(p,q),split=[pair(b,t) for b,t in zip(np.split(p,2,1),np.split(q,2,1))])
    fn=state3.make(instance(g))
    p=dict(np.load(out/'tri-14_30-2.npz'));p['quad']=u
    for key,t in [('tc',d),('tcs',d+D)]:
        if key=='tcs':p.update(shell_mu=mu,shell_w=w)
        val=np.array([fn(p,g.r*pos) for pos in x[:,0]])
        err=max(abs(val[:,1]-(z1[:,0]+f[:,0]+t[:,0]).reshape(h)[:,0]))
        assert err<1.e-7
        a[key+'_err']=err
        np.savez('order/'+key+'14_30.npz',**p)
    print(tag,[(k,v['gain']) for k,v in a.items() if '_over_' in k],flush=True)
    (dest/('joint'+tag+'.json')).write_text(json.dumps(a,indent=1))
if __name__=='__main__':
    for tag in sys.argv[1:]:evaluate(tag)
