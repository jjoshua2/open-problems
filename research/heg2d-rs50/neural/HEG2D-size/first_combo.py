# SPDX-License-Identifier: Apache-2.0
"""Frozen neural updates through 16 motion steps with an independent shape update."""
from first_score import *
import cell_bank as cb, adjust_plan as ap
keys=['ref','warm','warm2','shift2']
def guide(k,r):
    p=at(k,r)
    p[2][:8]+=np.sqrt(r/50)*np.array(json.loads(Path('arc/fresh_lock.json').read_text())['proposal'])
    return p
def sample(name,r,seed):
    m=pack([guide(k,r) for k in keys])
    a,rates=bridge(m,seed,1)
    assert np.isfinite(a).all() and rates[:,:,0].min()>0
    np.savez_compressed(folder/(name+'.npz'),x=a[0],rates=rates[0],r=r,seed=seed,offset=m[-1])
    print(name,rates[0].mean(0),flush=True)
def evaluate(name):
    r,x,proposal,rates,off=source(name)
    a=ap.read('plan')['arms']['shape']
    b0=cb.vector(r,16,'old')
    db=np.zeros_like(b0)
    db[:10]=ap.adapt(a['b'],False,r)[64:74]
    center=a['offset']*np.sqrt(r/50)
    s=r/50
    p=potentials(x)
    pts=x[::80][:8]
    scales=np.array([1.,.85,.7,.55,.4,.3,.25,.22,.19,.16,.14,.12,.10,.08,.06,.04])
    z=(.5+scales[:,None,None,None]*(pts-.5)).reshape(-1,26,2)
    f=cb.features(z,False,r)[0]
    ld=ap.flow(z,False)[2]
    P={}
    Z={}
    w=[]
    Y=[]
    G=[]
    def energy(e):return 1e6*((e-p)/s**2+p/s)
    def press(v):
        a=v.reshape(-1,8)
        return (a[1:]-a[:1]+52*np.log(scales[1:,None])).max()
    for j,k in enumerate(keys):
        par=at(k,r)
        gp=guide(k,r)
        w.append(2*(logs(x,gp)-off[j])-proposal)
        ep,_,g=batch(x,gp)
        Y.append(energy(ep))
        G.append(g)
        P[k+'_guide']=pressure(gp,pts)
        P[k+'_native']=pressure(par,pts)
        P[k]=press(2*logs(z,par)+ld+2*f@b0)
        P[k+'_shape']=P[k]+4
        e,_,u=batch(x,par)
        shift=.5*proposal-logs(x,par)
        Z[k+'_native']=np.stack([-2*shift,energy(e)],1).reshape(24,80,2)
        out=[]
        for i in range(0,len(x),64):
            sl=slice(i,i+64)
            F,D=cb.group(x[sl],u[sl],energy(e)[sl],shift[sl],False,r,[16])
            v,l,h=D[0]
            base=cb.cost(v,F,l,h,b0)
            val,slope=ap.cap(F@db-center)
            linear=l@db+2*((h@b0)@db)
            quad=(h@db)@db
            extra=base+np.column_stack([2*val,slope*(linear+slope*quad)])
            out.append(np.column_stack([base,extra]))
        t=np.vstack(out).reshape(24,80,4)
        Z[k]=t[:,:,:2]
        Z[k+'_shape']=t[:,:,2:]
        print(name,k,'ready',flush=True)
    err=abs(logsumexp(w,axis=0)).max()
    assert err<1.e-7
    w=np.exp(w)
    g=np.stack(G)
    var=(w*np.sum(g*g,2)).sum(0)-np.sum(np.einsum('ij,ijk->jk',w,g)**2,1)
    prop=(w*np.stack(Y)).sum(0)-1e6/(52*(s*L)**2)*var
    np.savez_compressed(folder/(name+'_states.npz'),**Z,pressure=list(P.values()),prop=prop.reshape(24,80),err=err)
def result(name):
    r,x,proposal,rates,off=source(name)
    Z=dict(np.load(folder/(name+'_states.npz')))
    v=Z.pop('prop')
    err=Z.pop('err').item()
    P=dict(zip([k+t for k in keys for t in ['_guide','_native','','_shape']],Z.pop('pressure'),strict=True))
    prop=cs.describe(np.stack([v*0,v],axis=-1))
    mode=cs.rhat((abs(np.exp(2j*np.pi*x).mean(1))**2).mean(1).reshape(24,80))
    ok=bool(err<1e-7 and mode<=1.05 and rates[:,0].min()>0 and prop['ok'] and max(P[k+'_guide'] for k in keys)<0)
    arms={k:cs.describe(v) for k,v in Z.items()}
    gains={}
    def contrast(a,b):
        d=cs.diag([Z[a],Z[b]],{0:1,1:-1})
        d['admit']=bool(ok and cs.valid(d) and all(P[j]<0 and arms[j]['ok'] for j in (a,b)))
        gains[a+'-'+b]=d
    for k in keys:
        contrast(k,k+'_shape')
        if k!='ref':
            contrast('ref_native',k+'_native')
            contrast('ref',k)
            contrast('ref',k+'_shape')
            contrast('ref_shape',k+'_shape')
    return dict(ok=ok,mode=mode,proposal=prop,move=rates[:,0].min(),err=err,pressure=P,arms=arms,gains=gains)
if __name__=='__main__':
    for k,r,seed in [('combo50',50,1801500),('combo42',42,1801600)]:
        if '--sample' in sys.argv:sample(k,r,seed)
        evaluate(k)
        a=result(k)
        save(k,a)
        for h,d in a['gains'].items():print(k,h,np.round(d['value'],4),d['admit'],flush=True)
