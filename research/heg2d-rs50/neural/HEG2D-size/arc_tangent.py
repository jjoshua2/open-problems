# SPDX-License-Identifier: Apache-2.0
"""Density tangent on the capped family. No optimization at the destination."""
from arc_components import *
from kernel35 import compact
import tangent as tn
import forecast_new as fw
from arc_score import safety
def differential(x,key,p,fraction):
    n,r,up,L=box(key)
    sgn=np.r_[np.ones(13),-np.ones(13)]
    c=p['uc']
    i,h=np.triu_indices(n,1)
    same=(i<13)==(h<13)
    diff=x[:,i]-x[:,h]
    diff-=np.rint(diff)
    t=2*np.linalg.norm(diff,axis=-1)
    m=np.minimum(0,t-1)
    a,b=np.zeros_like(t),np.zeros_like(t)
    for y in c.T[::-1]:
        b=b*t+a
        a=a*t+np.where(same,y[0],y[1])
    U=(a*m**3).sum(1)
    B=aggregate(n,i,h,(4*(3*a*m**2+b*m**3)/t)[:,:,None]*diff)
    from state_capped import _g_shells
    groups=_g_shells(1.,8)
    vecs=np.vstack(groups)
    phase=x@vecs.T
    co,si=np.cos(phase),np.sin(phase)
    for block,S in enumerate([np.ones(n),sgn]):
        v=np.repeat(p['p'][8*block:8*block+8],[len(g) for g in groups])
        C=co*S[None,:,None]
        T=si*S[None,:,None]
        U+=.5*(C.sum(1)**2+T.sum(1)**2-n)@v
        B+=(((C*T.sum(1)[:,None]-T*C.sum(1)[:,None])*v)@vecs).reshape(len(x),-1)
    # Uncapped polynomial and neural contributions are linear in their coefficients.
    from refine_cap_draw import nn
    for ix,pt in enumerate(x):
        U[ix]+=nn.correction(pt,p['w'],p['bb'],p['a'])
        B[ix]+=nn.corr_derivs(pt,p['w'],p['bb'],p['a'])[0]
    def displacement(t):
        q=[capped(field(pt,p['ec'],p['p'][16]*t),4.) for pt in x]
        return np.array([v[0] for v in q]),np.array([v[1] for v in q])
    if fraction is None:
        h0=1.e-5
        D=[(z-y)/(2*h0) for z,y in zip(displacement(1+h0),displacement(1-h0))]
        return [(U*.5,B*.5),tuple(y*.5 for y in D),tuple(y*.5 for y in compact(x,key))]
    a,b=displacement(np.sqrt(fraction))
    e,g=displacement(1.)
    return tuple((np.sqrt(fraction)-1)*z+(fraction-np.sqrt(fraction))*y+q for z,y,q in zip((U,B),compact(x,key),(a-e,b-g)))
def sample(name):
    raw,prop=sources(name)
    f=raw['rows'].reshape(-1,106)
    key=test if name=='dense' else k
    n,r,up,L=box(key)
    p=dict(np.load(root/'dense_model.npz' if name=='dense' else prev.params))
    old=tn.directions
    try:
        tn.directions=lambda x,key:differential(x,key,p,None)
        z=np.vstack([tn.batch(key,f[i:i+32],i==0) for i in range(0,len(f),32)])
    finally:tn.directions=old
    correction=2*shift(positions(f,26)[0],prop)
    z[:,:,0]-=correction[:,None]
    def offset(h):
        t=np.exp(h)
        original=fw.box,fw.shift
        try:
            fw.box=lambda key:(n,r*t,up,L*t)
            fw.shift=lambda x,key:differential(x,key,p,t)
            y=f[:32].copy()
            y[:,0]=(y[:,0]-y[:,1]*1e6)*(r/15)**2+1e6*(r/15)*y[:,1]
            y[:,1]*=r/15
            a=fw.batch(key,y,True)[:,1:5]
            return dp.mat@np.array([weights(b[:,0]-correction[:32])@b[:,1] for b in a.transpose(1,0,2)])
        finally:fw.box,fw.shift=original
    h=1e-4
    err=np.max(abs((offset(h)-offset(-h))/(2*h)-moments(z[:32])[1].sum(1)))
    print('check',name,err,flush=True)
    assert err<3.e-4
    z=z.reshape(24,80,4,-1)
    if name=='dense':
        q=np.load(root/'components.npz')
        np.testing.assert_allclose(z[:,:,:,:2],np.stack([q[s] for s in ('s4_4','s8_4','s4_8','s8_8')],axis=2),atol=1.e-7,rtol=0)
    return z,err
def moments(z):
    m=[]
    for b in z.reshape(-1,4,12).transpose(1,0,2):
        w=weights(b[:,0])
        e=w@b[:,1]
        m.append(np.r_[e,w@(b[:,7:]+(b[:,1]-e)[:,None]*b[:,2:7])])
    q=dp.mat@np.array(m)
    return q[:,0],q[:,1:]
def analyze(name,z,err):
    def summarize(z):
        c,d=moments(z)
        alpha=-d[2]/c[2]
        a=np.cumsum(alpha)
        ratio=d.sum(1)/c[2]+a[-1]*c/c[2]
        y=36 if name!='dense' else 50
        pred=150*(10/y)**(4/3)*(c/c[2]+np.log(y/(50 if y==36 else 36))*ratio)
        return np.r_[c,alpha,a,pred]
    arms=[describe(w) for w in z[:,:,:,:2].transpose(2,0,1,3)]
    details=[diag(z[:,:,:,:2].transpose(2,0,1,3),{i:int(d) for i,d in enumerate(row) if d}) for row in dp.mat]
    ok=all(a['ok'] for a in arms) and all(valid(a) for a in details)
    stats0=summarize(z)
    se=np.std([summarize(np.delete(z,i,0)) for i in range(24)],axis=0,ddof=1)*23/np.sqrt(24)
    print(name,ok,'est',stats0.round(3),'se',se.round(3),flush=True)
    return dict(values=stats0,se=se,error=err,arms=arms,contrasts=details,ok=bool(ok))
if __name__=='__main__':
    for name in sys.argv[1:]:
        z,e=sample(name)
        np.savez_compressed(root/(name+'_slope.npz'),z=z,error=e)
        save(root/(name+'_slope.json'),analyze(name,z,e))
