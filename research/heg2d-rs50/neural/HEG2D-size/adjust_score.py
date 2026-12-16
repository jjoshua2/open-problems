# SPDX-License-Identifier: Apache-2.0
"""Archive finite normalized tests, control failures and energy-free geometry projections."""
from adjust_draw import *
def safety(name):
    tri,r,a,s,p,q=spec(name)
    x=a[:,:,2:54].reshape(24,80,26,2)
    star=cell26.geometry(tri)[2]
    mode=cs.rhat((abs(np.exp(2j*np.pi*x@star.T).mean(2))**2).mean(2))
    prop=cs.describe(np.stack([p*0,p],axis=-1))
    if name.startswith('new'):
        scales=np.array([1.,.85,.7,.55,.4,.3,.25,.22,.19,.16,.14,.12,.10,.08,.06,.04])
        center=cell26.geometry(tri)[0].sum(0)/2
        y=(center+scales[:,None,None,None]*(x[:8,0]-center)).reshape(-1,26,2)
        pressure={}
        for key,guide in [('base',False),('proposal',True)]:
            par=params(tri,r,guide)
            v=2*np.array([cell26.wave(pt,par)[1] for pt in y]).reshape(-1,8)
            pressure[key]=(v[1:]-v[:1]+52*np.log(scales[1:,None])).max()
    else:pressure=json.loads((cb.root/(name+'_checks.json')).read_text())['pressure']
    ok=bool(q[:,0].min()>0 and mode<=1.05 and prop['ok'] and max(pressure.values())<0)
    return dict(ok=ok,mode=mode,move=q[:,0].min(),prop=prop,pressure=pressure)
def projected(K,mu,tri,r):
    # Deliberately no energy argument. Keep source response coefficients.
    R,_=residual(K,list(range(width)),[92,102])
    arms=read('plan')['arms']
    b=adapt(arms['dual']['b'],tri,r)
    dv=R@b[[92,102]]
    a=adapt(arms['shape']['b'],tri,r)
    return {k:(v,mu@v) for k,v in [('geo',a+dv),('center',a),('project',dv),('recenter',a+b)]}
def coefficients(tri,r,K,mu):
    data={k:(adapt(v['b'],tri,r),v['offset']*np.sqrt(r/50)) for k,v in read('plan')['arms'].items()}
    return dict(**data,**projected(K,mu,tri,r))
def make(name):
    tri,r,*_=spec(name)
    Z,f,l,h,p=a=bank(name)
    t=moments(a)
    mu=meanF(a)
    K=t['K']
    D=coefficients(tri,r,K,mu)
    b,c=zip(*D.values())
    b=np.array(b)
    u=f@b.T-np.array(c)
    linear=l@b.T
    square=h@((b[:,ii]*b[:,jj])*np.where(ii==jj,1.,2.)).T
    # Archive the per-chain components so saturation and gates can be replayed.
    np.savez_compressed(root/(name+'_pack.npz'),u=u,linear=linear,square=square,P=p,mu=mu,
                        d=t['d'],djk=t['djk'],K=K)
def trials(name):
    tri,r,*_=spec(name)
    Z=ref(name)
    t=dict(np.load(root/(name+'_pack.npz')))
    D=coefficients(tri,r,t['K'],t['mu'])
    p=t['P']
    out,pressure={},{}
    for raw in [False,True]:
        F=t['u']
        v,g=(F,np.ones_like(F)) if raw else cap(F)
        z=Z[None]+np.stack([2*v.T,(g*(t['linear']+g*t['square'])).T],axis=-1).reshape(len(D),*Z.shape)
        for i,(k,(b,c)) in enumerate(D.items()):
            if raw and k=='base':continue
            label=('linear_' if raw else '')+k
            out[label]=z[i]
            pressure[label]=max(p@np.r_[1,b]) if raw or k=='base' else max(p[:,0])+4
    np.testing.assert_array_equal(out['base'],Z)
    return out,pressure,t
def report(name):
    out,pressure,t=trials(name)
    sam=safety(name)
    desc={k:cs.describe(v) for k,v in out.items()}
    def diff(a,b):
        d=cs.diag([out[a],out[b]],{0:1,1:-1})
        d['admit']=bool(sam['ok'] and cs.valid(d) and all(desc[j]['ok'] and pressure[j]<0 for j in (a,b)))
        return d
    g={k:diff('base',k) for k in out if k!='base'}
    for prefix in ['','linear_']:
        for a,b in [('shape','shape_dual'),('eb','eb_dual'),('eb','net'),('field','field_dual'),
                    ('center','geo'),('center','recenter'),('shape_dual','eb_dual'),('naked','flow')]:
            g[prefix+b+'_over_'+a]=diff(prefix+a,prefix+b)
    A=scan(t)
    screen={k:{j:A[j][i] for j in ['k','d','se','fraction']} for i,k in enumerate(new)}
    return dict(safety=sam,pressure=pressure,arms=desc,gains=g,screen=screen)
def summary(reports):
    def pair(k):
        x,y=[reports[u]['gains'][k] for u in ['new50','new50b']]
        a,b=np.array([x['value'],y['value']]).T
        z,s=a.mean(),np.linalg.norm(b)/2
        ok=x['admit'] and y['admit']
        return dict(value=[z,s],admit=ok,positive=bool(ok and z>2*s),negative=bool(ok and z< -2*s))
    pooled={k:pair(k) for k in reports['new50']['gains']}
    def status(k):
        test=[reports[u]['gains'][k] for u in ['new46','newtri']]
        return dict(admitted=all(x['admit'] for x in test),
                    strong=all(x['admit'] and x['value'][0]>2*x['value'][1] for x in test))
    primary='shape_dual'
    extra=primary+'_over_shape'
    return dict(pooled=pooled,primary=pooled[primary]['positive'],increment=pooled[primary]['positive'] and pooled[extra]['positive'],
                transfer={k:status(k) for k in [primary,extra]})
if __name__=='__main__':
    for name in sys.argv[1:]:
        if name=='summary':
            save(root/'summary.json',summary({k:read(k+'_report') for k in cases}))
            continue
        make(name)
        a=report(name)
        save(root/(name+'_report.json'),a)
        print(name,a['safety']['ok'],a['arms']['base']['value'],flush=True)
        for k in ['shape','shape_dual','shape_dual_over_shape','naked','flow','dual','eb','eb_dual','eb_dual_over_eb','geo','geo_over_center','recenter']:
            g=a['gains'][k]
            print(k,np.round(g['value'],4),g['admit'],flush=True)
