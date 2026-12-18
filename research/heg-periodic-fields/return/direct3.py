"""Sample both 3D corrections with a common fixed spectrum. Reverse reweight to older field."""
from back3 import *
from combined import coeff

def validate(r):
    g=Gas(14,r)
    c=donor3(r,6)
    s=coeff(g)
    y=draw(g,c,6,seed=211000,count=1024,chains=32,spec=s)
    orig=forecast(14,r)['primary'] if r in [40,70,90] else source(14,r)
    a=[];K=5e5/14/r**2
    for chunk in chunks(y):
        x=chunk[:,7:]
        v=modes(g,x,6).transpose(0,2,1)@c[:-1]
        z=v[:,0]+c[-1];h=1+(z/1.5)**6
        v[:,0]=z*h**(-1/6)
        v[:,1:]*=h[:,None]**(-7/6)
        u=field(g,x,orig)
        a.append(np.stack([u[:,0]-v[:,0],K*((u[:,1:]**2).sum(1)-(v[:,1:]**2).sum(1))],1))
    d=np.vstack(a).reshape(*y.shape[:2],1,2)
    ans=compare(g,y,np.zeros_like(d),d)
    ans['labels']=['sixth_plus','combined','sixth_plus']
    ans['sampling']=ans.pop('pass')
    x=y[:5,0,7:]
    t=draw(g,c,6,x=x,spec=s);base=g.draw(x=x,spec=s)
    a=modes(g,x,6).transpose(0,2,1)@c[:-1]
    v=a[:,0]+c[-1];h=1+(v/1.5)**6
    err=[abs(t[:,0]-base[:,0]-v*h**(-1/6)).max(),abs(t[:,6:]-base[:,6:]-a[:,1:]*h[:,None]**(-7/6)).max()]
    assert max(err)<1e-7
    ans['errors']=err
    for label,x in [('uniform',np.random.default_rng(8713).uniform(-g.L/2,g.L/2,(64,42))),('equilibrium',y[:,::32,7:].reshape(-1,42))]:
        def log(x):return draw(g,c,6,x=x,spec=s)[:,0]
        f=log(x)
        ans[label]={a:float((2*(log(a*x)-f)+42*np.log(a)).max()) for a in [.14,.5,.7,.85]}
    print(r,ans['gain'][0],ans['se'][0],ans['energy'][0],ans['energy_se'][0],ans['weights_ess'][1],ans['sampling'],flush=True)
    json.dump(ans,open(root/f'checks/direct3_{r}.json','w'),indent=1)
if __name__=='__main__':
    for r in [90,70,40,30,60,80]:validate(r)
