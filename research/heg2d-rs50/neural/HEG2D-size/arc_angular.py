# SPDX-License-Identifier: Apache-2.0
"""Separate an angular derivative from the response to removing old correlations."""
from arc_path import *
from refine_lock import models
from refine_cap_draw import field,capped,params,nn
from angular26 import harmonics
from functools import lru_cache
v=np.r_[np.zeros(4),models(50)['angular']]
def price(t):
    d,H=response(*t)
    slope=-v@d
    norm=v@H@v
    alpha=slope/(2*norm)
    y=cost(*t,.5*v)
    g=compare(t[0],y)
    return dict(slope=slope,norm=norm,alpha=alpha,pred=slope*.5-norm*.25,gain=g,arms=[describe(t[0]),describe(y)])
def matched():
    out={}
    for name in ('plain','train','cap','tilt'):
        out[name]={}
        for j in ([0,8,16] if name!='tilt' else [8,16,20,24]):
            t=bank(name,j)
            out[name][j]=price(move(t,vec(j,j==8,False)))
    return out
def corr(x):
    _,c,_,w,bb,a,_,coeff=params()
    out=[]
    for z in x:
        V,G,_=capped(field(z,c,coeff),4.)
        m=nn.correction(z,w,bb,a)
        h=nn.corr_derivs(z,w,bb,a)[0]
        out.append((V,m,G,h))
    u,b,g,h=map(np.array,zip(*out))
    return np.stack([u,b],axis=1),np.stack([g,h],axis=2)
def dat(name):
    raw=sources(name)[0]['rows'].reshape(-1,106)
    x,u=positions(raw,26)
    z=bank(name,0)[0]
    f,g=corr(x)
    F=lambda q:harmonics(k)(q).sum()*np.sqrt(50/30)
    a,b=jax.jit(jax.vmap(jax.value_and_grad(F)))(x.reshape(-1,52))
    A=np.column_stack([a,f])
    B=np.concatenate([np.asarray(b)[:,:,None],g],axis=2)
    H=prev.s*(B.transpose(0,2,1)@B)
    np.testing.assert_allclose(cost(z,A,A*0,H,np.array([.5,0,0])),cost(*bank(name,0),v*.5),atol=1e-7,rtol=0)
    return z,A,A*0,H
def shrink(name):
    t=dat(name)
    D,H=response(*t)
    out={}
    for i,key in enumerate(['capped','network']):
        b=np.eye(3)[i+1]
        result={}
        for x in [0.,.05,.1,.2,.3,.5,1.]:
            t1=move(t,-b*x)
            d,h=response(*t1)
            z=t1[0]
            s=-d[0]
            y=cost(*t1,np.array([.5,0,0]))
            a=compare(z,y)
            result[str(x)]=dict(slope=s,metric=-D[0]+2*x*H[0,i+1],gain=a,arms=[describe(z),describe(y)])
            print(name,key,x,np.round([s,-D[0]+2*x*H[0,i+1],*a['value'],stats(z)[3]],3),a['admit'],flush=True)
        out[key]=result
    return dict(d=D,H=H,shrink=out)
if __name__=='__main__':
    save(root/'angular.json',dict(matched=matched(),ablation={key:shrink(key) for key in ('train','cap')}))
