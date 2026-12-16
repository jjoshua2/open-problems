# SPDX-License-Identifier: Apache-2.0
"""Two analytic, equal kinetic metric directions. No numerical fit to gradients."""
import spin_rank as rk,spin_modes as sm,spin_response as sr
import spin14_input as rd
from spin_split import dp,read,save,Path,weights,np,box
from base import positions,fields,features,ids,spectral
import projected as pj
from audit import diag
from size_eval import delta_fn
import size_checks,jax
trials=['equal','high','outer','dense']
def choose(k):
    th=sr.theory(k)
    K=th['w']*th['S']
    m=th['exact'][0]
    a=-m/K
    x=sr.sp.sr.wave(box(k)[0])**2
    b=a*(x-np.average(x,weights=K*a*a))
    unit=lambda v:3*v/np.sqrt(K@(v*v))
    B=np.stack([unit(a),unit(b)])
    np.testing.assert_allclose((B*K)@B.T,np.eye(2)*9,atol=1e-10)
    pred=B@m
    assert abs(pred[1])<1.e-10
    return B,pred
def shifts(k,B):
    return delta_fn(dict(enumerate(B/box(k)[0])),np.zeros(8))
def quadratic(k,raw,B):
    n,r,u,L=box(k)
    x,v=positions(raw,n)
    _,R=shifts(k,B)(x,k)
    pieces=[]
    for j in range(8):
        d,h=fields(x,np.zeros_like(v),n/26)[2:4]
        R=np.linalg.solve(np.eye(2*n)+h/8,R)
        x+=d.reshape(x.shape)/8
        if j in [3,7]:pieces.append(np.sum(R**2,axis=1)*(1.e6/(2*n*L**2)))
    return np.stack(pieces,1)
def pressure(k,raw,p,B):
    n,r,up,L=box(k)
    start=positions(raw[:8,0],n)[0]
    c=np.array([1.,.85,.7,.55,.4,.3,.25,.22,.19,.16,.14,.12,.10,.08,.06,.04])
    x=(.5+c[:,None,None,None]*(start[None]-.5)).reshape(-1,n,2)
    inst=read('instances/'+k)
    log=np.asarray(jax.jit(size_checks.build_base(inst))(p,x.reshape(len(x),-1)*L)[1])
    f=features(x,L,r)[0][:,ids]@spectral
    delta=shifts(k,B)(x,k)[0]
    ld=np.zeros(len(x))
    z=[]
    for j in range(8):
        d,h=fields(x,np.zeros((len(x),n*2)),n/26)[2:4]
        sig,a=np.linalg.slogdet(np.eye(2*n)+h/8)
        assert min(sig)>0
        ld+=a
        x+=d.reshape(x.shape)/8
        if j in [3,7]:
            for b in [.5,1.]:
                w=(2*log+ld+2*b*f)[:,None]+2*np.column_stack([delta,-delta])
                w=w.reshape(len(c),8,-1)
                z.append((w[1:]-w[:1]+2*n*np.log(c[1:,None,None])).max((0,1)))
    assert np.max(z)<0
    jax.clear_caches()
    return np.array(z)
def make(name):
    folder,k=sm.inputs(name)
    raw=np.load(Path(folder,k+'.npz'))['rows']
    p=dict(np.load(Path(folder,k+'_model.npz')))
    B,_=choose(k)
    flat=raw.reshape(-1,raw.shape[-1])
    g=np.vstack([quadratic(k,flat[i:i+48],B) for i in range(0,len(flat),48)])
    z=pressure(k,raw,p,B)
    np.savez_compressed(Path('spin26',name+'_finite.npz'),quadratic=g.reshape(24,80,2,2),stress=z)
def assess(name):
    folder,k=sm.inputs(name)
    z=np.load(Path(folder,k+'_arms.npz'))['z'][1:5]
    a=np.load(Path('spin26',name+'_jets.npz'))['z']
    B,pred=choose(k)
    data=np.load(Path('spin26',name+'_finite.npz'))
    assert data['stress'].max()<0
    q=data['quadratic']
    result={}
    for i,tag in enumerate(['along','null']):
        t=a@B[i]
        def arm(sign):
            y=z.copy()
            y[:,:,:,0]+=sign*t[:,:,0]
            for j in range(4):y[j,:,:,1]+=sign*t[:,:,1+j]+q[:,:,j%2,i]
            return y
        x=np.vstack([arm(1),arm(-1)])
        v=[pj.describe(w) for w in x]
        d={j:diag(x,{a:int(b) for a,b in enumerate(row) if b}) for j,row in zip(dp.labels,np.hstack([dp.mat,-dp.mat]))}
        ok=all(r['ok'] for r in v) and all(pj.valid(r) for r in d.values())
        result[tag]=dict(arms=v,paired=d,ok=bool(ok),vector=B[i],motion=2*pred[i])
        print(name,tag,round(2*pred[i],2),np.round([u['value'] for u in d.values()],2).ravel(),ok,
              min(x['ess'] for x in v),flush=True)
    return result
if __name__=='__main__':
    rd.register()
    for name in trials:make(name)
    save('spin26/finite.json',{n:assess(n) for n in trials})
