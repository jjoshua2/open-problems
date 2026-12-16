# SPDX-License-Identifier: Apache-2.0
"""Kinetic metric and exact reweighting at several points of one flow."""
import refine_tilt as prev
from refine_model import *
from projected import describe,valid
from audit import diag
from candidate import long
from refine_holdout import candidates
import sys
root=Path('arc')
k=prev.k
def sources(name):
    if name=='tilt':return prev.data(),prev.coef()
    if name=='plain':return np.load('refine26/'+k+'.npz'),np.zeros(8)
    if name=='cap':return prev.second(),np.zeros(8)
    if name=='train':return prev.load(),np.zeros(8)
    return np.load(root/(name+'.npz')),np.array(json.loads((root/(name+'_lock.json')).read_text())['proposal'])
def shift(x,proposal):
    return prev.charges(x)@proposal
def group(raw,steps,proposal,k=k):
    n,r,up,L=box(k)
    s=1e6/(2*n*L**2)
    x,u=positions(raw,n)
    F,G=features(x,L,r)
    a,b=basis(x,k)
    f=np.column_stack([F[:,ids],a])
    g=np.concatenate([G[:,:,ids],b],axis=2)
    y=x.copy()
    R=np.concatenate([u[:,:,None],g],axis=2)
    v=u.copy()
    ld=np.zeros(len(x))
    div=ld.copy()
    source_weight=2*shift(x,proposal)
    out=[]
    V=energy(x,L)
    for i in range(max(steps)+1):
        if i in steps:
            intercept=raw[:,0]+1e6*(energy(y,L)-V)+s*(div-dot(u,u)+dot(R[:,:,0],R[:,:,0]))
            B=R[:,:,1:]
            l=2*s*(np.einsum('ni,nij->nj',R[:,:,0],B)-np.einsum('ni,nij->nj',u,g))
            h=s*(B.transpose(0,2,1)@B)
            out.append((np.column_stack([ld-source_weight,intercept]),l,h))
        if i==max(steps):break
        d,H,T=fields(y,v,1.)[2:5]
        J=np.eye(52)+H/8
        sg,ell=np.linalg.slogdet(J)
        assert (sg>0).all()
        ld+=ell
        inv=np.linalg.inv(J)
        div-=np.einsum('nij,nij->n',inv,T)/8
        R=inv@R
        v=mul(J,v)
        y+=d.reshape(y.shape)/8
    return f,out
def raw_bank(name,steps,k=k):
    a,p=sources(name)
    raw=a['rows'].reshape(-1,106)
    data=[group(raw[i:i+32],steps,p,k) for i in range(0,len(raw),32)]
    f=np.vstack([t[0] for t in data])
    for i,j in enumerate(steps):
        z,l,h=[np.vstack(v) for v in zip(*[t[1][i] for t in data])]
        np.savez(f'.arc/{name}{j}.npz',z=z.reshape(24,80,2),a=f,l=l,h=h)
    print('computed',name,steps,flush=True)
def bank(name,i):
    return list(np.load(f'.arc/{name}{i}.npz').values())
def vec(step,spec=False,pair=True):
    b=np.zeros(36)
    b[:4]=step/8*(spectral if spec else long)
    if pair:b[4:]=candidates()['pair']
    return b
def move(t,b):
    z,a,l,h=t
    return cost(*t,b),a,l+2*h@b,h
def compare(x,y):
    d=diag([x,y],{0:1,1:-1})
    d['admit']=bool(valid(d) and describe(x)['ok'] and describe(y)['ok'])
    return d
def dev(name,steps):
    old=cost(*bank(name,16),vec(16))
    out={}
    for j in steps:
        t=bank(name,j)
        m=move(t,vec(j))
        z=m[0]
        d,h=response(*m)
        result=describe(z)
        gain=compare(old,z) if j!=16 else None
        out[str(j)]=dict(arm=result,gain=gain,d=d,h=h)
        print(name,j,np.round(result['value'],3),round(result['ess'],3),result['ok'],None if not gain else (np.round(gain['value'],3),gain['admit']),flush=True)
    return out
if __name__=='__main__':
    for name in sys.argv[1:]:
        steps=[0,8,12,14,16,18,20,22,24,28,32] if name=='tilt' else [0,8,16]
        raw_bank(name,steps)
        if name=='tilt':
            z=np.load('refine26/tilt_arms.npz')['z']
            for i,(j,pair) in enumerate([(16,False),(16,True),(8,False),(8,True)]):
                np.testing.assert_allclose(cost(*bank(name,j),vec(j,j==8,pair)),z[:,:,i],atol=1e-7,rtol=0)
        dev(name,steps)
