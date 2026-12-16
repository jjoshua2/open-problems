# SPDX-License-Identifier: Apache-2.0
"""Return the polarized triangle rule to previously sampled 26-electron neural trials."""
import cell_bank as cb, cell_score as cs
from star_gauss import *
cases=['trishort30','trishort42','metric','tri42','dense','hold']
factors=dict(full=1.,quarter=.25,reverse=-.25)
def profile(x,tri,r):
    A,R=geometry(tri)[:2]
    m=np.array([(i,j) for i in range(7) for j in range(-6,7) if i or j>0])
    g=m@R.T
    g=g[(g*g).sum(1)<14.5]
    q=np.linalg.norm(g,axis=1)*np.sqrt(4*np.pi/26)
    w=-strengths(r)['time']*np.exp(-q*q/4)/26
    G=2*np.pi*g
    co,si=np.cos(x@G.T),np.sin(x@G.T)
    a,b=co.sum(1),si.sum(1)
    return (a*a+b*b-26)@w,(2*((co*b[:,None]-si*a[:,None])*w)@G).reshape(-1,52)
def return_bank(name):
    tri,r,rows,sh,_,_=cb.source(name)
    z=rows.reshape(-1,106)
    x,u=cb.positions(z,26)
    old=cb.features
    def augmented(x,tri,r):
        a,b=old(x,tri,r)
        c,d=profile(x,tri,r)
        return np.column_stack([a[:,:10],c]),np.concatenate([b[:,:,:10],d[:,:,None]],axis=2)
    prior=np.load(cb.root/(name+'_arms.npz'))
    stages={8:'s8_8',16:'16_old',24:'24_fit'}
    stages={i:k for i,k in stages.items() if k in prior}
    cb.features=augmented
    try:
        data=[cb.group(x[i:i+32],u[i:i+32],z[i:i+32,0],sh.ravel()[i:i+32],tri,r,list(stages)) for i in range(0,len(x),32)]
    finally:cb.features=old
    f=np.vstack([a for a,b in data])
    Q={}
    scales=np.array([1.,.85,.7,.55,.4,.3,.25,.22,.19,.16,.14,.12,.10,.08,.06,.04])
    c=geometry(tri)[0].sum(0)/2
    y=(c+scales[:,None,None,None]*(x[::80][:8]-c)).reshape(-1,26,2)
    par0=cb.params(tri,r,False)
    log=2*np.array([cb.wave(pt,par0)[1] for pt in y])
    F=augmented(y,tri,r)[0]
    dx=np.random.default_rng(13).normal(size=y.shape)
    diff=(profile(y+1.e-6*dx,tri,r)[0]-profile(y-1.e-6*dx,tri,r)[0])/2.e-6
    err=abs(diff-dot(dx.reshape(-1,52),profile(y,tri,r)[1])).max()
    assert err<1.e-6
    pressure={}
    for m in range(1,max(stages)+1):
        D,H,T=cb.tensor(tri)(y,np.zeros((len(y),52)))
        sg,ld=np.linalg.slogdet(np.eye(52)+H/8)
        assert (sg>0).all()
        log+=ld
        y+=D.reshape(y.shape)/8
        if m not in stages:continue
        key=stages[m]
        i=list(stages).index(m)
        a,l,h=[np.vstack(v) for v in zip(*[t[1][i] for t in data])]
        b=np.pad(spectral,(0,6)) if m==8 else vector(r,m,key.split('_')[1])[:10]
        for tag,val in dict(original=0.,**factors).items():
            name0=key+'_'+tag
            coeff=np.r_[b,val]
            q=cost(a.reshape(24,80,2),f,l,h,coeff)
            if tag=='original':np.testing.assert_allclose(q,prior[key],atol=1.e-7,rtol=0)
            else:Q[name0]=q
            w=(log+2*F@coeff).reshape(-1,8)
            pressure[name0]=(w[1:]-w[:1]+52*np.log(scales[1:,None])).max()
    save(root/(name+'_return_guard.json'),dict(pressure=pressure,grad=err))
    np.savez_compressed(root/(name+'_return.npz'),**Q)
def return_score(name):
    z=dict(np.load(root/(name+'_return.npz')))
    p=read(name+'_return_guard')['pressure']
    ok=cs.safety(name)['ok'] and max(json.loads((cb.root/(name+'_checks.json')).read_text())['pressure'].values())<0
    out={}
    prior=np.load(cb.root/(name+'_arms.npz'))
    for k,v in z.items():
        key=k.rsplit('_',1)[0]
        d=compare([prior[key],v],{0:1,1:-1},ok and max(p[k],p[key+'_original'])<0)
        print(name,k,np.round(d['value'],2),d['admit'],flush=True)
        out[k]=d
    return dict(arms={k:describe(v) for k,v in z.items()},gains=out)
if __name__=='__main__':
    for name in sys.argv[1:] or cases:
        return_bank(name)
        save(root/(name+'_return.json'),return_score(name))
