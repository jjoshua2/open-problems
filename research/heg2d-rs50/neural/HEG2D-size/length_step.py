# SPDX-License-Identifier: Apache-2.0
"""Validate the incremental bounded readout direction on fresh chains."""
from length_trial import *
from first_score import L,pressure,potentials,cs
import cell_bank as cb
scales={'shape':0.,'half':.5,'step':1.,'double':2.}
def evaluate(k):
    a=np.load(folder/(k+'.npz'))
    x=a['x']
    r,seed=tests[k]
    assert a['seed']==seed and a['r']==r
    s=r/50
    q=a['q'].ravel()
    p=at('ref',r)
    gp=guide('ref',r)
    pot=potentials(x)
    def energy(e):return 1.e6*((e-pot)/s**2+pot/s)
    prop=energy(batch(x,gp)[0])
    np.testing.assert_allclose(logs(x,gp),q,atol=1.e-7,rtol=0)
    e,_,u=batch(x,p)
    e=energy(e)
    delta=q-logs(x,p)
    b=cb.vector(r,16,'old')
    B,C=trial(r)
    pts=x[::80][:8]
    grid=np.array([1.,.85,.7,.55,.4,.3,.25,.22,.19,.16,.14,.12,.10,.08,.06,.04])
    y=(.5+grid[:,None,None,None]*(pts-.5)).reshape(-1,26,2)
    w=2*logs(y,p)+ap.flow(y,False)[2]+2*cb.features(y,False,r)[0]@b
    w=w.reshape(-1,8)
    bounds=[pressure(gp,pts),(w[1:]-w[:1]+52*np.log(grid[1:,None])).max()]
    out=[]
    for i in range(0,len(x),32):
        z=slice(i,i+32)
        F,D=cb.group(x[z],u[z],e[z],delta[z],False,r,[16])
        v,l,h=D[0]
        base=cb.cost(v,F,l,h,b)
        f,d,H,log=ap.block(x[z],u[z],False,r)
        np.testing.assert_allclose(log-2*delta[z],base[:,0],atol=1e-7,rtol=0)
        deltaF=f@B-C
        lin=d@B
        quad=B.T@(H@B)
        out.append(np.column_stack([base,deltaF,lin,quad.reshape(len(f),4)]))
    np.savez_compressed(folder/(k+'_step.npz'),data=np.vstack(out),proposal=prop.reshape(24,80),bounds=bounds)
def states(t):
    a=t['data']
    z=a[:,:2].reshape(24,80,2)
    Z={'base':z}
    saturation={}
    for k,h in scales.items():
        v=np.array([1,h])
        val,g=ap.cap(a[:,2:4]*v)
        d=g*v
        lin=np.sum(a[:,4:6]*d,1)
        quad=np.einsum('ni,nij,nj->n',d,a[:,6:].reshape(-1,2,2),d)
        Z[k]=z+np.stack([2*val.sum(1),lin+quad],1).reshape(z.shape)
        w=weights(Z[k][:,:,0].ravel())
        saturation[k]=dict(mean_slope=w@g,spread=np.sqrt(w@((val-w@val)**2)))
    return Z,saturation
def score(k):
    a=np.load(folder/(k+'.npz'))
    r,seed=tests[k]
    assert a['seed']==seed and a['r']==r
    x=a['x']
    t=np.load(folder/(k+'_step.npz'))
    p=t['proposal']
    prop=cs.describe(np.stack([p*0,p],2))
    mode=cs.rhat((abs(np.exp(2j*np.pi*x).mean(1))**2).mean(1).reshape(24,80))
    move=a['rates'][:,0].min()
    gp,b=t['bounds']
    P=dict(base=b,shape=b+4,half=b+8,step=b+8,double=b+8)
    ok=bool(mode<=1.05 and move>0 and gp<0 and prop['ok'])
    Z,sat=states(t)
    gains={i+'-'+j:cs.compare([Z[i],Z[j]],{0:1,1:-1},ok and max(P[i],P[j])<0)
           for i,j in [('base','shape'),('base','step'),('shape','half'),('shape','step'),('shape','double')]}
    return dict(ok=ok,move=move,mode=mode,proposal=prop,guide_bound=gp,bounds=P,saturation=sat,
                arms={n:cs.describe(v) for n,v in Z.items()},gains=gains)
def pool(rows):
    x=np.array([a['value'] for a in rows])
    v=x[:,0].mean()
    e=np.linalg.norm(x[:,1])/len(x)
    ok=all(d['admit'] for d in rows)
    return dict(value=[v,e],admit=ok,positive=bool(ok and x[:,0].min()>0 and v>2*e))
def result():
    d={k:score(k) for k in tests}
    for r in [50,42]:
        d[str(r)]={n:pool([d[k]['gains'][n] for k,v in tests.items() if v[0]==r]) for n in d['t1']['gains']}
    return d
if __name__=='__main__':
    for k in (sys.argv[1:] or tests):
        evaluate(k)
        print(k,score(k)['gains']['shape-step']['value'],flush=True)
    if not sys.argv[1:]:save(folder/'steps.json',result())
