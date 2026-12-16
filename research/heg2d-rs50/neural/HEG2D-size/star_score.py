# SPDX-License-Identifier: Apache-2.0
"""The registration applies to each geometry separately. No pooling of rejected arms."""
from star_bank import *
corners=['s4_4','s8_4','s4_8','s8_8']
def stress(name,coeff,radius=None):
    n,tri,r,z=fetch(name)
    if radius is not None:r=radius
    par=config(n,tri,r)
    points=z['data'][:8,0,:2*n].copy().reshape(-1,n,2)
    scales=np.array([1.,.85,.7,.55,.4,.3,.25,.22,.19,.16,.14,.12,.10,.08,.06,.04])
    c=par[0].sum(0)/2
    x=(c+scales[:,None,None,None]*(points-c)).reshape(-1,n,2)
    f=features(x,n,tri,r)[0]
    l=2*np.array([logval(pt,par)[1] for pt in x])
    def press(q):
        y=q.reshape(-1,8)
        res=y[1:]-y[:1]+2*n*np.log(scales[1:,None])
        assert np.isfinite(res).all()
        return res.max()
    out={'base':press(l)}
    for m in range(1,max(t[0] for t in coeff.values())+1):
        d,H,_=tensor(n,tri)(x,np.zeros((len(x),2*n)))
        sg,v=np.linalg.slogdet(np.eye(2*n)+H/8)
        assert (sg>0).all()
        l+=v
        x+=d.reshape(x.shape)/8
        for key,(i,b) in coeff.items():
            if m==i:out[key]=press(l+2*f@b)
    return out
def verify(name):
    n,tri,r,z=fetch(name)
    x=z['data'][:6,0,:2*n].copy().reshape(-1,n,2)
    y=x.copy()
    A=geometry(tri)[0]
    ang=np.pi/(3 if tri else 2)
    rot=np.array([[np.cos(ang),np.sin(ang)],[-np.sin(ang),np.cos(ang)]])
    y[:,0]+=A[0]-2*A[1]
    u=x.copy()
    u[:,[0,1]]=u[:,[1,0]]
    probes=np.concatenate([x,y,x@rot,u,x+.641])
    fn=state(n,tri,r)
    sg,l=map(np.array,jax.jit(jax.vmap(fn))(probes))
    # A single determinant has one orbital permutation cycle per occupied star orbit.
    order=6 if tri else 4
    assert (n-1)%order==0
    parity=(-1)**((n-1)//order)
    np.testing.assert_array_equal(sg,np.r_[sg[:6],sg[:6],parity*sg[:6],-sg[:6],sg[:6]])
    err=dict(symmetry=abs(l.reshape(5,6)-l[:6]).max(),
             ewald=abs(ewald(x,tri)-ewald(x,tri,2.9)).max())
    f,g=features(probes,n,tri,r)
    err['features']=abs(f.reshape(5,6,-1)-f[:6]).max()
    v=np.random.default_rng(1753).normal(size=x.shape)/10
    h=2e-6
    diff=(features(x+h*v,n,tri,r)[0]-features(x-h*v,n,tri,r)[0])/(2*h)
    err['gradient']=abs(diff-np.einsum('ijk,ij->ik',g[:6],v.reshape(6,-1))).max()
    err['sampler']=float(np.load(root/(name+'_energy.npz'))['error'])
    print(name,'checks',err,flush=True)
    assert max(err.values())<1e-6
    return dict(rotation_sign=parity,errors=err,pressure=stress(name,vectors(n,tri,r)))
def safety(name):
    n,tri,r,z=fetch(name)
    x=z['data'][:,:,:2*n].reshape(24,80,n,2)
    m=rhat((abs(np.exp(2j*np.pi*x@geometry(tri)[2].T).mean(2))**2).mean(2))
    base=np.load(root/(name+'_energy.npz'))['e'].reshape(24,80)
    start=describe(np.stack([0*base,base],axis=2))
    move=z['rates'][:,0].min()
    chk=read(name+'_checks')
    return dict(mode=m,move=move,base=start,ok=bool(m<=1.05 and move>0 and start['ok'] and chk['pressure']['base']<0))
def response_model(n,tri,r):
    _,q,O,M=shells(n,tri)
    S,h,_,P,Q=fields_q(q,r,O)
    A=P+Q*(1+(-.75+4*h)/(1+16*h*h))
    w=1e6*M.sum(0)*(q/r)**2/n
    ell=(1+h/8)**-8
    def D(t):return .5*t*((1/S/(1+t*(1/S-1-A)))**2-1)
    x=w*(D(ell)-D(ell*ell))
    return np.stack([x,-x,np.zeros_like(x)])
def derivatives(name):
    n,tri,r,_=fetch(name)
    out=[]
    for m in [4,8]:
        z,f,l,h,V=bank(name,m)
        for i in [4,8]:
            b=vectors(n,tri,r)[f's{m}_{i}'][1]
            q=cost(z,f,l,h,b)
            out.append(np.column_stack([q.reshape(-1,2),2*f[:,12:],(l+2*(h@b))[:,12:]]))
    return np.stack(out,axis=1).reshape(24,80,4,-1)
def measured(a):
    c=[]
    for z in a.reshape(-1,4,a.shape[-1]).transpose(1,0,2):
        w=weights(z[:,0])
        e=z[:,1]
        b,d=np.split(z[:,2:],2,axis=1)
        c.append(w@d+(w*(e-w@e))@b)
    return (mat@np.array(c))[:3]
def metrics(y,x):
    a=np.linalg.svd(y,compute_uv=False)
    return np.array([a[0]**2/(a@a),np.linalg.norm(y-x)/np.linalg.norm(y)])
def report(name):
    n,tri,r,z=fetch(name)
    s=safety(name)
    p=read(name+'_checks')['pressure']
    q=dict(np.load(root/(name+'_arms.npz')))
    arms={k:describe(v) for k,v in q.items()}
    def measure(keys,c):
        return compare([q[k] for k in keys],{i:d for i,d in enumerate(c) if d},s['ok'] and all(p[k]<0 for k in keys))
    gains={k:measure(corners,c) for k,c in zip(labels,mat)}
    for m in ['16','24','32']:
        keys=[m+'_'+t for t in ('old','spectral','pair','fit')]
        gains[m+'_fit']=measure([keys[0],keys[-1]],[1,-1])
        gains[m+'_interaction']=measure(keys,[-1,1,1,-1])
        gains[m+'_net']=measure(['16_old',keys[-1]],[1,-1])
    data=np.load(root/(name+'_jets.npz'))['z']
    np.testing.assert_allclose(data[:,:,:,:2],np.stack([q[k] for k in ['s4_4','s4_8','s8_4','s8_8']],axis=2),atol=1e-9)
    data=data[:,:,[0,2,1,3]]
    X=response_model(n,tri,r)
    Y=measured(data)
    stat=metrics(Y,X)
    jk=np.std([metrics(measured(np.delete(data,i,axis=0)),X) for i in range(24)],axis=0,ddof=1)*23/np.sqrt(24)
    pred=theory(n,tri,r)
    target=gains['interaction']
    admitted=target['admit']
    tests={}
    def test(key,b):tests[key]='reject' if not admitted else ('pass' if b else 'miss')
    test('power',abs(pred['power']-target['value'][0])<=3)
    test('osc',abs(pred['osc'][2]-target['value'][0])<=3)
    test('rank',stat[0]>.98)
    test('derivative',stat[1]<.2)
    print(name,s['ok'],s['mode'],s['base']['value'],tests,stat,jk)
    print('bad arms',[k for k,a in arms.items() if not a['ok'] or p[k]>=0])
    for k,a in gains.items():print(k,np.round(a['value'],3),a['admit'])
    return dict(safety=s,arms=arms,gains=gains,forecast=pred,predicted=X,observed=Y,metrics=stat,se=jk,tests=tests)
if __name__=='__main__':
    for name in read(sys.argv[1]):
        save(root/(name+'_checks.json'),verify(name))
        np.savez_compressed(root/(name+'_jets.npz'),z=derivatives(name))
        save(root/(name+'_results.json'),report(name))
        jax.clear_caches()
