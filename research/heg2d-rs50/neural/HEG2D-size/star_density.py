# SPDX-License-Identifier: Apache-2.0
"""Exact mixed-estimator transport and projection onto the measured antisymmetric response."""
from star_score import *
from star_law import plan
eps=.0001
def bridge(name,dest=14,suffix=''):
    n,tri,r,z=fetch(name)
    e=np.load(root/(name+'_energy.npz'))
    x=z['data'][:,:,:2*n].copy().reshape(-1,n,2)
    ts=np.array([1.,np.exp(-eps),np.exp(eps),dest/r])
    def block(i):
        y=x[i:i+32]
        def extra(f,g):
            vals=[]
            for t in ts:
                L=r*t*np.sqrt(n*np.pi)
                tau=tau50*(r*t/50)**1.5
                a,b=ewald(y,tri,soft=L/(4*np.sqrt(tau)))
                vals.append((-tau*a/L,-tau*b/L))
            np.testing.assert_allclose(vals[0][0],f[:,0],atol=1.e-12)
            return [np.stack(a,axis=-1) for a in zip(*vals)]
        return group(n,tri,r,y,e['g'][i:i+32],e['e'][i:i+32],[4,8],extra)
    chunks=[block(i) for i in range(0,len(x),32)]
    f=np.vstack([a for a,b in chunks])
    arrays={}
    for j,m in enumerate([4,8]):
        z0,l,h,pot=[np.concatenate(v) for v in zip(*[c[1][j] for c in chunks])]
        for k,t in enumerate(ts):
            z=z0.copy()
            z[:,1]=(z0[:,1]-pot)/t**2+pot/t
            for i in [4,8]:
                b=np.zeros(f.shape[1])
                b[1:4]=np.sqrt(t)*spectral[1:]*i/8
                b[len(b)-4+k]=spectral[0]*i/8
                b[10:12]=[np.sqrt(t)-1,t-np.sqrt(t)]
                arrays[k,f's{m}_{i}']=cost(z.reshape(24,80,2),f,l/t**2,h/t**2,b)
    raw=np.stack([[arrays[k,key] for key in corners] for k in range(4)])
    np.testing.assert_allclose(raw[0],np.stack([np.load(root/(name+'_arms.npz'))[k] for k in corners]),atol=1e-8,rtol=1e-11)
    np.savez_compressed(root/(name+suffix+'_bridge.npz'),z=raw)
def forecasts(name,dest=14,suffix=''):
    n,tri,r,z=fetch(name)
    raw=np.load(root/(name+suffix+'_bridge.npz'))['z']
    def predict(a):
        def energy(x):
            v=x.reshape(-1,2)
            return weights(v[:,0])@v[:,1]
        C=np.array([mat@np.array(list(map(energy,v))) for v in a])
        ratios=C/C[:,2,None]
        deriv=(ratios[2]-ratios[1])/(2*eps)
        axis=np.array([1.,-1.,0.,0.])
        I=theory(n,tri,dest)['osc'][2]
        shift=deriv*np.log(dest/r)
        b=ratios[0]
        return dict(fixed=I*b,linear=I*(b+shift),project=I*(b+axis*(axis@shift)/2),full=C[-1],direct_ratio=I*ratios[-1])
    pred=predict(raw)
    jk=[predict(np.delete(raw,j,axis=2)) for j in range(24)]
    se={k:np.std([v[k] for v in jk],axis=0,ddof=1)*23/np.sqrt(24) for k in pred}
    gate=[compare(raw[-1],{i:d for i,d in enumerate(c) if d},safety(name)['ok']) for c in mat]
    return dict(pred=pred,se=se,source_diagnostics=gate,source_ess=[describe(q)['ess'] for q in raw[-1]])
def second():
    data={}
    for j,(key,n,tri,r) in enumerate([('s14',13,0,14),('t14',13,1,14),('s9',9,0,30),('t7',7,1,30)]):
        d=plan(n,tri,r,1791200+100*j)
        if n==13:d['transport']=forecasts(key[0]+'30')
        data[key]=d
    return data
if __name__=='__main__':
    for name in read('first'):
        bridge(name)
        a=forecasts(name)
        print(name,a['source_ess'],[v['admit'] for v in a['source_diagnostics']],a['pred'],a['se'],flush=True)
    save(root/'second.json',second())
