# SPDX-License-Identifier: Apache-2.0
"""Residual angular response, spectral mixed difference and compression checks."""
from arc_density import *
import arc_check as ac
from arc_angular import corr,v
from energy26 import field,capped
import density_path as dp
from refine_neural import state26
def capval(x):
    _,c,_,_,_,_,_,b=coefficients()
    a=[capped(field(z,c,b),4.) for z in x]
    return np.array([w[0] for w in a]),np.array([w[1] for w in a])
def dense_z():
    raw=sources('dense')[0]['rows'].reshape(-1,106)
    x,u=positions(raw,26)
    f,g=capval(x)
    a=bank('dense',8)
    z=cost(*a,vec(8,True,False))
    angular=v*.5*scale
    def batch(i):
        xx=x[i:i+32].copy()
        uu=u[i:i+32].copy()
        h=g[i:i+32]
        y=features(xx,length,36)[1][:,:,ids]@spectral
        b=basis(xx,k)[1]@angular[4:]
        R=np.stack([uu+y,b,h],axis=2)
        for _ in range(8):
            d,H=fields(xx,np.zeros_like(uu),1.)[2:4]
            R=np.linalg.solve(np.eye(52)+H/8,R)
            xx+=d.reshape(xx.shape)/8
        s=1e6/(52*length**2)
        return s*np.column_stack([2*(dot(R[:,:,0],R[:,:,2])-dot(uu,h)),2*dot(R[:,:,1],R[:,:,2]),dot(R[:,:,2],R[:,:,2])])
    l,m,h=np.vstack([batch(i) for i in range(0,len(raw),32)]).T
    def arm(alpha,c):
        w=cost(*a,vec(8,True,False)+alpha*angular)
        w+=np.column_stack([2*c*f,c*(l+alpha*m+c*h)]).reshape(w.shape)
        return w
    out={tag:arm(a0,c) for tag,a0,c in [('full',0,0),('full_ang',1,0),('weak',0,-.2),('weak_ang',1,-.2)]}
    for j in [4,8]:
        t=bank('dense',j)
        for i in [4,8]:out[f's{j}_{i}']=cost(*t,vec(i,True,False))
    p=bank('dense',16)
    out['pair']=cost(*p,vec(16,False,True)*np.r_[np.ones(4),np.full(32,scale)])
    out['bare']=cost(*p,vec(16,False,False))
    return out
def dense_score(z):
    arms={a:describe(y) for a,y in z.items()}
    d={}
    for tag,keys in [('full',['full','full_ang']),('weak',['weak','weak_ang']),('pair',['bare','pair'])]:
        d[tag]=compare(*[z[t] for t in keys])
    keys=['s4_4','s8_4','s4_8','s8_8']
    for tag,c in zip(dp.labels,dp.mat):
        a=diag([z[t] for t in keys],{i:int(b) for i,b in enumerate(c) if b})
        a['admit']=bool(valid(a) and all(arms[t]['ok'] for t,b in zip(keys,c) if b))
        d[tag]=a
    for tag,g in d.items():print(tag,g['value'],g['admit'],flush=True)
    return dict(arms=arms,gains=d)
def stress(name):
    data,_=sources(name)
    x=positions(data['rows'][:8,0],26)[0]
    z,press=ac.probes(x)
    inst,L,fn=ac.spec(name)
    r=inst['params']['rs']
    if name=='plain':
        p=dict(np.load('refine26/'+k+'_model.npz'))
        fn=build_base(inst)
    else:p=dict(np.load(root/'dense_model.npz' if name=='dense' else prev.params))
    val=np.asarray(jax.jit(fn)(p,z.reshape(-1,52)*L)[1])
    ang=np.asarray(jax.jit(jax.vmap(local(k)))(z))@v[4:28]*.5*np.sqrt(r/50)
    F=features(z,L,r)[0][:,ids]
    out=dict(base=press(2*val),base_ang=press(2*(val+ang)))
    if name in ['train','cap']:
        a=corr(z)[0]
        for i in [0,1]:
            for x0 in [0,1]:
                for w in [0,1]:out[f'{i}_{x0}_{w}']=press(2*(val+w*ang-x0*a[:,i]))
    if name=='dense':
        C=capval(z)[0]
        pair=np.asarray(jax.jit(jax.vmap(local(k)))(z))@candidates()['pair'][:24]*scale
    ld=np.zeros(len(z))
    for i in range(1,25):
        D,H=fields(z,np.zeros((len(z),52)),1.)[2:4]
        sg,l=np.linalg.slogdet(np.eye(52)+H/8)
        assert (sg>0).all()
        ld+=l
        z+=D.reshape(z.shape)/8
        if i in (4,8,16,20,24):
            for w in (0,1):out[str(i)+'a'+str(w)]=press(2*(val+w*ang+F@vec(i,i==8,False)[:4])+ld)
            if i in (4,8):
                for j in (4,8):out[f's{i}_{j}']=press(2*(val+F@spectral*(j/8))+ld)
            if name=='dense' and i in (4,8):
                for j in (4,8):
                    for w in (0,1):out[f'c{i}_{j}_{w}']=press(2*(val+F@spectral*(j/8)+w*(ang-.2*C))+ld)
                out['weak'+str(i)]=press(2*(val+F@spectral-.2*C)+ld)
            if name=='dense' and i==16:out['pair']=press(2*(val+F@(2*long)+pair)+ld)
    print(name,max(out.values()),flush=True)
    jax.clear_caches()
    return out
if __name__=='__main__':
    z=dense_z()
    np.savez_compressed(root/'components.npz',**z)
    save(root/'components.json',dense_score(z))
    save(root/'pressure.json',{name:stress(name) for name in ['dense','plain','train','cap','tilt']})
