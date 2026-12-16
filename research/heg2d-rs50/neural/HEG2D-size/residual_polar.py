# SPDX-License-Identifier: Apache-2.0
"""Keep the shell polynomial so off-stationary gradients can be replayed without JAX."""
from star_gauss import *
from residual_lock import folder
from scipy.optimize import minimize_scalar
polar=['t22','t19','t31','s22','s42','t30']
def configs(name):
    n,tri,r,z=fetch(name)
    V,C=design(n,tri,r)
    g=C['time']
    return dict(bare=0*g,time=g,reverse=-g,flat=np.full_like(g,-strengths(r)['time']))
def archive(name):
    n,tri,r,_=fetch(name)
    a=12
    opt=configs(name)
    v=vectors(n,tri,r,[4,8])
    probes={}
    data={}
    for m in (4,8):
        z,f,l,h,pot=bank(name,m)
        for i in (4,8):
            k=f's{m}_{i}'
            b=v[k][1]
            base=cost(z,f,l,h,b)
            np.testing.assert_allclose(base,np.load(root/(name+'_arms.npz'))[k],atol=1.e-7,rtol=0)
            data[k]=(l+2*h@b)[:,a:]
            for tag,d in opt.items():
                u=b.copy()
                u[a:]+=d
                probes[tag+k]=m,u
        data['h'+str(m)]=h[:,a:,a:]
    data['f']=f[:,a:]
    save(folder/(name+'_pressure.json'),stress(name,probes))
    np.savez_compressed(folder/(name+'_shell.npz'),**data)
def score(name):
    n,tri,r,z=fetch(name)
    s=safety(name)
    P=json.loads((folder/(name+'_pressure.json')).read_text())
    a=dict(np.load(folder/(name+'_shell.npz')))
    base=dict(np.load(root/(name+'_arms.npz')))
    g=configs(name)['time']
    X=response_model(n,tri,r)
    f=a['f']
    out=dict(q=shells(n,tri)[1],strength=strengths(r)['time'])
    for tag,b in configs(name).items():
        A=[]
        D=[]
        for k in corners:
            h=a['h'+k[1]]
            c=cost(base[k],f,a[k],h,b)
            if tag=='time':
                np.testing.assert_allclose(c,np.load(root/(name+'_gauss.npz'))['time_'+k],atol=1.e-8,rtol=0)
            w=weights(c[:,:,0].ravel())
            e=c[:,:,1].ravel()
            D.append(w@(a[k]+2*h@b)+2*(w*(e-w@e))@f)
            A.append(c)
        ok=s['ok'] and max(P[tag+k] for k in corners)<0
        gains={k:compare(A,{i:d for i,d in enumerate(c) if d},ok) for k,c in zip(labels,mat)}
        Y=mat@np.array(D)
        stat=metrics(Y[:3],X)
        shift=compare([base['s8_8'],A[-1]],{0:1,1:-1},ok and P['bares8_8']<0) if tag!='bare' else None
        admit=bool(all(a['admit'] for a in gains.values()) and (shift is None or shift['admit']))
        out[tag]=dict(shift=shift,admit=admit,derivative=D,rank=stat[0],relative=stat[1],
                       norm=np.linalg.norm(D[-1]),gains=gains,arms=[describe(ar) for ar in A])
        print(name,tag,admit,np.round([*stat,np.linalg.norm(D[-1])],5),np.round(shift['value'],3) if shift else np.round(gains['interaction']['value'],3),flush=True)
    # Local optimal strength from identical coordinates. Descriptive, never a test gain.
    z=base['s8_8']
    t=np.column_stack([z.reshape(-1,2),2*f@g,a['s8_8']@g,(a['h8']@g)@g]).reshape(24,80,5)
    def fit(v):
        z,e,x,d,h=v.reshape(-1,5).T
        def E(b):return weights(z+b*x)@(e+b*d+b*b*h)
        return minimize_scalar(E,bounds=(-1.,1.),method='bounded').x
    v=fit(t)
    se=np.std([fit(np.delete(t,i,0)) for i in range(24)],ddof=1)*23/np.sqrt(24)
    out['within_unit_optimum']=[v,se]
    print(name,'within unit',v,se)
    return out
if __name__=='__main__':
    for name in sys.argv[1:] or polar:
        if name=='t31':
            save(root/(name+'_checks.json'),verify(name))
        archive(name)
        save(folder/(name+'_polar.json'),score(name))
