# SPDX-License-Identifier: Apache-2.0
"""Account for correlated lengths and repeated use of the 30,42 pair."""
from residual_lock import *
from base import weights
from scipy.stats import chi2
def readfile(p):return json.loads(Path(p).read_text())
def errors(name):
    old=readfile(f'cell/{name}_results.json')
    z=dict(np.load(f'cell/{name}_arms.npz'))
    cols=['fit','spectral','pair','interaction']
    def delta(a):
        val=[]
        for m in range(16,33,2):
            def E(k):
                v=a[str(m)+'_'+k]
                return (weights(v[:,:,0])*v[:,:,1]).sum()
            base=E('old')
            j,s,p=[base-E(k) for k in cols[:3]]
            val.append([j,s,p,j-s-p])
        return np.array(val)
    obs=delta(z)
    err=np.array([[old['errors'][str(m)][k]['geometric'] for k in cols] for m in range(16,33,2)])
    assert all(old['gains'][f'{m}_{k}']['admit'] for k in cols for m in range(16,33,2))
    np.testing.assert_allclose(err[:,0],err[:,1:].sum(1),atol=1.e-7)
    pred=obs-err
    def evaluate(a):
        v=delta(a)-pred
        return np.stack([v.mean(0),abs(v).mean(0)])
    loo=np.array([evaluate({k:np.delete(v,i,axis=0) for k,v in z.items()}) for i in range(24)])
    se=loo.std(0,ddof=1)*23/np.sqrt(24)
    return dict(error=err,mean=evaluate(z)[0],mae=evaluate(z)[1],signed_se=se[0],mae_se=se[1])
def pricing():
    a,b=[errors(n) for n in ['metric','tri42']]
    return dict(square=a,tri=b,delta=b['mean']-a['mean'],delta_se=np.hypot(a['signed_se'],b['signed_se']),
                delta_mae=b['mae']-a['mae'],delta_mae_se=np.hypot(a['mae_se'],b['mae_se']))
def fit(r,y,se):
    # In log space, first order uncertainty propagation and one independent ensemble per row.
    x=np.log(np.array(r)/30)
    y=np.array(y)
    s=np.array(se)/y
    A=np.stack([np.ones_like(x),-x],axis=1)/s[:,None]
    v=np.linalg.inv(A.T@A)
    par=v@A.T@(np.log(y)/s)
    def loss(e,p):
        z=(e/s)@(e/s)
        return [z,len(r)-p,chi2.sf(z,len(r)-p)]
    offset=np.log(y)+4*x/3
    lnC=np.average(offset,weights=s**-2)
    return dict(amplitude30=np.exp(par[0]),exponent=par[1],se=np.sqrt(v[1,1]),
        free=loss(np.log(y)-A@par*s,2),renormalized=loss(offset-lnC,1),
        locked=loss(offset-np.log(150/3**(4/3)),0),renormalized30=np.exp(lnC))
def exponent(a,b,u,v):
    L=np.log(b/a)
    return [np.log(u[0]/v[0])/L,np.hypot(u[1]/u[0],v[1]/v[0])/L]
def science():
    def interaction(p):
        d=readfile(p)['gains']['interaction']
        assert d['admit']
        return d['value']
    y={r:interaction(f'cell/trishort{r}_results.json') for r in [16,30,42,50]}
    alpha=exponent(16,50,y[16],y[50])
    train=exponent(30,42,y[30],y[42])
    tests={}
    zs=[]
    cov=[]
    for k,d in lock().items():
        r=d['r']
        t=np.log(42/r)/np.log(42/30)
        pred=d['fit']
        s=y[r][1]
        sensitivity=pred*np.array([t*y[30][1]/y[30][0],(1-t)*y[42][1]/y[42][0]])
        sig=np.hypot(s,np.linalg.norm(sensitivity))
        tests[k]=dict(measured=y[r],canonical_z=(y[r][0]-d['canonical'])/s,fit_dest_z=(y[r][0]-pred)/s,fit_prop_z=(y[r][0]-pred)/sig)
        cov.append(sensitivity)
        zs.append(y[r][0]-pred)
    cov=np.diag([y[r][1]**2 for r in [16,50]])+np.array(cov)@np.array(cov).T
    z2=np.array(zs)@np.linalg.solve(cov,zs)
    group={}
    for k in ['s14','s22','s30','s42','t14','t22','t30','s9','t19','t31']:
        if k=='t31':
            h=readfile(folder/'t31_polar.json')['bare']
            if not h['admit']:continue
            obs=h['gains']['interaction']['value']
        else:obs=interaction(f'star/{k}_results.json')
        group[k]=(int(np.load(root/(k+'.npz'))['r']),*obs)
    return dict(primary=alpha,old=train,change_z=(alpha[0]-train[0])/np.hypot(alpha[1],train[1]),tests=tests,
                fit_cov=cov,fit_joint=[z2,2,chi2.sf(z2,2)],neural=fit(list(y),*zip(*y.values())),
                small13=fit(*zip(*list(group.values())[:7])),small_all=fit(*zip(*group.values())))
if __name__=='__main__':
    for k,fn in [('price',pricing),('slope',science)]:
        result=fn()
        print(k,result,flush=True)
        save(folder/(k+'.json'),result)
