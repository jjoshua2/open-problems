# SPDX-License-Identifier: Apache-2.0
"""Energy polynomial and exact amplitude reweighting on fixed transported nodes."""
from base import *
import sys
import plasma, crossed, action, blind35, convention, check_action
from size_eval import delta_fn
from functools import lru_cache
from scipy.special import erfc

cases=plasma.cases
# W, H (full long coefficient), normalization shift, q^2 H, q^4 H.
D=5
root=Path('response_bank')
@lru_cache(None)
def grid(k):
    n,r,up,L=box(k)
    tau=tau50*(r/50)**1.5
    p=1+r/20
    vec=np.array([(i,j) for i in range(33) for j in range(-32,33) if i>0 or j>0])
    g=2*np.pi*np.linalg.norm(vec,axis=1)/L
    q2=(g*r)**2
    coeff=-p*tau*2*np.pi/(L**2*g)*erfc(2*np.sqrt(tau)*g)*np.exp(-q2/4)
    c=coeff[:,None]*np.column_stack([np.ones(len(g)),q2,q2*q2])
    keep=np.max(abs(c),axis=1)>1e-15
    return 2*np.pi*vec[keep],c[keep]

@lru_cache(None)
def norm_change(name):
    folder,k=cases[name]
    if name in ['29','37','42','37pol']:
        c=convention.case(folder)[2]
        return c['normalized']-c['locked']
    if name.startswith('test'):
        from predict25 import trial
        return -trial(k)[2]
    if name=='blind':
        _,p,old=blind35.trial()
        return old-p['p']
    if name in ['29s','29x','37s','37x','42x']:
        import size_rule as sr
        r=box(k)[1]
        p=check_action.load(name)[1]['p']
        m=26
        src=sr.source(sr.cells[1])
        a=m*np.pad(sr.load_source(sr.cells[1])['p'],(0,4))
        pure=sr.rpa_charge(k[:-2]+'30')*np.interp(sr.wave(box(k)[0]),sr.wave(m),a/sr.rpa_charge(src))*np.sqrt(r/30)/box(k)[0]
        return .5*(pure-p)
    return np.zeros(8)

def basepoint(name):
    return np.array([0.,0.,float(not name.startswith('test') and name!='blind' and np.any(norm_change(name))),0.,0.])

def changes(x,k,b):
    n,r,up,L=box(k)
    tau=tau50*(r/50)**1.5
    p=1+r/20
    v,c=grid(k)
    a=x@v.T
    co,si=np.cos(a),np.sin(a)
    C,S=co.sum(1),si.sum(1)
    f=(C*C+S*S-n)@c
    g=(2*(co*S[:,None]-si*C[:,None]))@(v[:,:,None]*c[:,None,:]).reshape(len(v),-1)
    g=g.reshape(len(x),2*n,-1)
    z,dz=delta_fn({'shift':b},np.zeros(8))(x,k)
    y,u=potential(x,L,tau)
    y1,u1=potential(x,L,p*tau)
    w=-p*tau*(y1[:,2]-y[:,2])
    grad=-p*tau*(u1[:,:,2]-u[:,:,2])
    return np.column_stack([w,f[:,0],z,f[:,1:]]),np.concatenate([grad[:,:,None],g[:,:,:1],dz,g[:,:,1:]],axis=2),u[:,:,2]

def moments(x,u,k,b):
    n,r,up,L=box(k)
    s=1.e6/(2*n*L**2)
    tau=tau50*(r/50)**1.5
    p=1+r/20
    f,g,v=changes(x,k,b)
    y=x.copy()
    for i in range(8):
        d,h=fields(y,np.zeros_like(u),n/26)[2:4]
        if i==0:
            a=u-p*tau*v-L**2/(p*tau)*mul(h,d)-gauss(x,L,up,r/4)[1]
            R=np.concatenate([a[:,:,None],g],axis=2)
        J=np.eye(2*n)+h/8
        assert (np.linalg.slogdet(J)[0]>0).all()
        R=np.linalg.solve(J,R)
        y+=d.reshape(y.shape)/8
    grad=R[:,:,0]+gauss(y,L,up,r/4)[1]
    G=R[:,:,1:]
    lin=2*s*(np.einsum('ni,nij->nj',grad,G)-np.einsum('ni,nij->nj',u,g))
    gram=s*(G.transpose(0,2,1)@G)
    return np.column_stack([2*f,lin,gram[:,*np.triu_indices(D)]])

def evaluate(a,b):
    z=a[:,:,:2].copy()
    z[:,:,0]+=a[:,:,2:2+D]@b
    cross=np.outer(b,b)
    cross+=np.triu(cross,1)
    z[:,:,1]+=a[:,:,2+D:2+2*D]@b+a[:,:,2+2*D:]@cross[np.triu_indices(D)]
    return z

def read(name):return np.load(root/(name+'.npz'))['a']

def make(name):
    folder,k=cases[name]
    n,r,up,L=box(k)
    ref=np.load(Path(folder,k+'_arms.npz'))['z'][7]
    raw=np.load(Path(folder,k+'.npz'))['rows']
    x,u=positions(raw.reshape(-1,raw.shape[-1]),n)
    b=norm_change(name)
    h=1e-5
    dx=np.random.default_rng(711).normal(size=x[:4].shape)/n
    fd=(changes(x[:4]+h*dx,k,b)[0]-changes(x[:4]-h*dx,k,b)[0])/(2*h)
    np.testing.assert_allclose(fd,np.einsum('ij,ijk->ik',dx.reshape(4,-1),changes(x[:4],k,b)[1]),atol=2e-6)
    z=np.vstack([moments(x[i:i+32],u[i:i+32],k,b) for i in range(0,len(x),32)])
    a=np.concatenate([ref,z.reshape(24,80,-1)],axis=-1)
    root.mkdir(exist_ok=True)
    np.savez_compressed(root/(name+'.npz'),a=a)
    check(name)

def check(name):
    a=read(name)
    path=Path('action',name+'.npz')
    if name.startswith('test'):
        folder,k=cases[name]
        raw=np.load(Path(folder,k+'.npz'))['rows'][:4,:4].reshape(16,-1)
        ref=np.load(Path(folder,k+'_arms.npz'))['z'][7,:4,:4].reshape(16,2)
        y=plasma.transform(k,raw,ref,action.shifts)
        for i,b in enumerate([[0,0],[1,0],[0,1/3],[1,1/3]]):
            np.testing.assert_allclose(evaluate(a,np.r_[b,0,0,0])[:4,:4].reshape(-1,2),
                                       y[:,i],atol=1.e-7,rtol=0)
    if name=='blind':path=Path('blind','blind.npz')
    if path.exists():
        y=np.load(path)['z']
        for j,b in enumerate([[0,0],[1,0],[0,1/3],[1,1/3]]):
            np.testing.assert_allclose(evaluate(a,np.r_[b,0,0,0]),y[:,:,j],atol=1e-7,rtol=0)
    path=Path('normalized',name+'.npz')
    if path.exists():
        np.testing.assert_allclose(evaluate(a,np.array([1,1/3,1,0,0])),np.load(path)['z'][:,:,3],atol=1e-7,rtol=0)
    print(name,'verified',flush=True)

if __name__=='__main__':
    for key in sys.argv[1:]:make(key)
