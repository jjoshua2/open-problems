# SPDX-License-Identifier: Apache-2.0
"""Physical features for the 26-electron fixed-node retraining comparison."""
import cell_bank as cb, cell26, cell_score as cs
import residual_readout as rd
from base import weights,save
from pathlib import Path
from functools import lru_cache
import numpy as np, jax, jax.numpy as j, sys, json
root=Path('adjust')
cache=Path('.adjust')
width=91
new=['duplicate','flow','spinflow','charge_square','spin_square','charge_spin','same','opposite','cross',
     'split','imbalance','quartic','shear','spin_shear','skew','charge_tail','spin_tail']
labels=[f'net{i}' for i in range(64)]+[f'shape{i}' for i in range(10)]+[f'{s}{i}' for s in ('charge','spin') for i in range(8)]+['cap']+new
assert labels[width:]==new
def read(name):return json.loads((root/(name+'.json')).read_text())
def spec(name):
    if name.startswith('new'):
        raw=np.load(root/(name+'.npz'))
        a=np.load(root/(name+'_eval.npz'))
        return bool(raw['tri']),int(raw['r']),a['rows'],a['shift'],a['proposal'],raw['rates']
    return cb.source(name)
def ref(name):
    folder=root if name.startswith('new') else cb.root
    return np.load(folder/(name+'_arms.npz'))['16_old']
@lru_cache(None)
def details(tri,r):
    A,R,star,beta,K,G,cg,mg,u,c,w,bb,a,bc,coeff,mult=cell26.params(tri,r,False)
    d=cell26.geometry(tri)[-1]
    knots=np.sqrt([1,2,4,5,8,9,10,13,16])
    # A common set of eight interpolation nodes, zero at normalized radius four.
    B=np.column_stack([np.interp(np.sqrt(d),knots,v) for v in np.eye(9)[:8]])
    if tri: B=np.eye(8)[np.unique(d.round(10),return_inverse=True)[1]]
    q2=4*np.pi*d/26
    t=q2/(4*np.pi*14.5/26)
    profile=-np.exp(-q2/4)*np.where(t<1,1-np.maximum(0,2*t-1)**2,0.)
    b=np.linalg.lstsq(B,profile,rcond=1e-10)[0]
    assert np.max(abs(B@b-profile))<1.e-8
    allg=np.array([(i,k) for i in range(10) for k in range(-9,10) if i or k>0])@R.T
    qsq=(allg**2).sum(1)
    mask=(qsq>15.999999)&(qsq<34.5)
    tailG=2*np.pi*allg[mask]
    tq=qsq[mask]*4*np.pi/26
    tail=np.exp(-tq/4)
    return B,profile,b,tailG,tail
def duplicate(tri,r):
    out=np.zeros(width)
    out[74:82]=details(tri,r)[2]
    return out
@lru_cache(None)
def funcs(tri,r,plain=False):
    A,R,star,beta,K,G,cg,mg,u,c,w,bb,a,bc,coeff,mult=cell26.params(tri,r,False)
    B,profile,b,tailG,tail=details(tri,r)
    ii,jj=np.triu_indices(26,1)
    sp=np.r_[np.ones(13),-np.ones(13)]
    h=((ii<13)!=(jj<13)).astype(int)
    images=np.array([(i,k) for i in range(-1,2) for k in range(-1,2)])@A
    def charges(x,g):
        phase=x@g.T
        s,t=j.sin(phase),j.cos(phase)
        return j.stack([s.sum(0)**2+t.sum(0)**2-26,(sp@s)**2+(sp@t)**2-26])/26
    def pull(x):
        z=x.reshape(26,2)
        d=z[ii]-z[jj]
        cen=d-j.round(d@R)@A
        k=j.argmin(j.sum((cen[:,None,:]+images)**2,axis=2),axis=1)
        v=cen+j.asarray(images)[k]
        t=2*j.linalg.norm(v,axis=1)
        eta=0.
        for q in c[h].T[::-1]:eta=eta*t+q
        edge=(eta*j.minimum(t-1,0.)**3)[:,None]*v
        f=j.zeros((26,2,2)).at[ii,h].add(edge).at[jj,h].add(-edge)*j.sqrt(coeff/2)
        p,o=f[:,0],f[:,1]
        total=p+o
        def sq(x):return (x*x).sum(1)
        def cap(t):
            y=j.maximum(t-4,0.)
            return t-y+y/j.sqrt(1+(y/4)**2)
        q=sq(total)
        s,opp=cap(sq(p)),cap(sq(o))
        prod=2*(p*o).sum(1)
        cr=prod/j.sqrt(1+(prod/4)**2)
        split=cap(sq(p-o))
        # Directional stresses at one spacing scale in physical Cartesian axes.
        ph=2*j.pi*d@star.T
        length=26*beta/(2*j.pi)*(1-j.cos(ph)).sum(1)
        v=beta*j.sqrt(26*j.pi)/(2*j.pi)*j.sin(ph)@star
        z2=j.stack([v[:,0]**2-v[:,1]**2,2*v[:,0]*v[:,1]],axis=1)
        field=j.exp(-length[:,None]/1.45**2)*z2/1.45**2
        H=j.zeros((26,2,2)).at[ii,h].add(field).at[jj,h].add(field)
        shear=H[:,0]+H[:,1]
        traceless=j.stack([total[:,0]**2-total[:,1]**2,2*total[:,0]*total[:,1]],axis=1)
        skew=(traceless*shear).sum(1)/(1+q/4)
        u=charges(z,G)
        g=u@profile
        extra=j.stack([s,opp,cr,split,(s-opp)/(1+s+opp),q*q/(1+q*q),
                       cap(sq(shear)),cap(sq(H[:,0]-H[:,1])),skew]).sum(1)
        return j.concatenate([(u@B).ravel(),j.array([cap(q).sum(),g[0],-g[0],-g[1]]),
                              j.zeros(3),extra,charges(z,tailG)@tail])
    def push(x):
        u=charges(x.reshape(26,2),G)
        g=u@profile
        # Same Fourier envelope, applied to the mapped coordinates.
        base=u*j.array(profile)
        return j.concatenate([g,j.array([(base[0]**2).sum(),(base[1]**2).sum(),base[0]@base[1]])])
    def jet(fn):
        def one(x):
            a,b=jax.vjp(fn,x.ravel())
            return a,jax.vmap(b)(j.eye(len(a)))[0].T
        op=jax.jit(jax.vmap(one))
        return lambda x:tuple(map(np.asarray,op(x)))
    if plain:return pull,push
    return jet(pull),jet(push)
def inputs(x,tri,r):
    U,V=rd.feature(x,tri,r)
    A,B=cb.features(x,tri,r)
    F,C=funcs(tri,r)[0](x)
    return np.column_stack([U[:,1:],A[:,:10],F]),np.concatenate([V[:,:,1:],B[:,:,:10],C],axis=2)
def flow(x,tri):
    y=x.copy()
    J=np.broadcast_to(np.eye(52),(len(x),52,52)).copy()
    ld=np.zeros(len(x))
    for step in range(16):
        D,H,_=cb.tensor(tri)(y,np.zeros((len(x),52)))
        dy=np.eye(52)+H/8
        sign,v=np.linalg.slogdet(dy)
        assert (sign>0).all()
        J=dy@J
        ld+=v
        y+=D.reshape(y.shape)/8
    return y,J,ld
def jet(x,tri,r):
    f,g=inputs(x,tri,r)
    y,J,ld=flow(x,tri)
    p,q=funcs(tri,r)[1](y)
    f[:,92:97]+=p
    g[:,:,92:97]+=J.transpose(0,2,1)@q
    return f,g,J,ld
def block(x,u,tri,r):
    f,g,J,ld=jet(x,tri,r)
    assert len(labels)==f.shape[1]
    v=rd.arm(16,r)
    grad=u+g[:,:,64:74]@v
    V=np.linalg.solve(J.transpose(0,2,1),np.concatenate([grad[:,:,None],g],2))
    s=1e6/(52*26*np.pi*r*r)
    mul=lambda a,b:np.einsum('ni,nij->nj',a,b)
    l=2*s*(mul(V[:,:,0],V[:,:,1:])-mul(u,g))
    h=s*(V[:,:,1:].transpose(0,2,1)@V[:,:,1:])
    return f,l,h,ld+2*f[:,64:74]@v
def verify(name,tri,r,x):
    pts=x[::80][:8]
    center=cell26.geometry(tri)[0].sum(0)/2
    scales=np.array([1.,.85,.7,.55,.4,.3,.25,.22,.19,.16,.14,.12,.10,.08,.06,.04])
    y=(center+scales[:,None,None,None]*(pts-center)).reshape(-1,26,2)
    f,g,J,ld=jet(y,tri,r)
    p=cell26.params(tri,r,False)
    base=2*np.array([cell26.wave(z,p)[1] for z in y])+ld+2*f[:,64:74]@rd.arm(16,r)
    press=np.column_stack([base,2*f]).reshape(-1,8,1+len(labels))
    P=press[1:]-press[:1]
    P[:,:,0]+=52*np.log(scales[1:,None])
    delta=np.random.default_rng(2193).normal(size=pts.shape)/20
    diff=(jet(pts+1.e-6*delta,tri,r)[0]-jet(pts-1.e-6*delta,tri,r)[0])/2.e-6
    pred=np.einsum('ni,nij->nj',delta.reshape(8,-1),g[:8])
    b=duplicate(tri,r)
    phi=np.pi/(3 if tri else 2)
    rot=np.array([[np.cos(phi),np.sin(phi)],[-np.sin(phi),np.cos(phi)]])
    yy=pts[:,np.r_[13:26,0:13]]@rot+.641
    yy[:,1]+=p[0][0]
    err=dict(derivative=abs(diff-pred).max(),symmetry=abs(jet(yy,tri,r)[0]-f[:8]).max(),
             identity=abs(f[:,:width]@b-f[:,width]).max(),identity_g=abs(g[:,:,:width]@b-g[:,:,width]).max())
    assert max(err.values())<3.e-5,err
    return P.reshape(-1,1+len(labels)),err
def build(name):
    tri,r,rows,sh,*_=spec(name)
    x,u=cb.positions(rows.reshape(-1,106),26)
    Z=ref(name)
    P,err=verify(name,tri,r,x)
    print(name,err,P[:,0].max(),flush=True)
    ii,jj=np.triu_indices(len(labels))
    H=np.lib.format.open_memmap(cache/(name+'_h.npy'),mode='w+',dtype='float64',shape=(len(x),len(ii)))
    F,L=[],[]
    diff=0.
    for i in range(0,len(x),32):
        f,l,h,w=block(x[i:i+32],u[i:i+32],tri,r)
        H[i:i+32]=h[:,ii,jj]
        F.append(f)
        L.append(l)
        diff=max(diff,abs(w-2*sh.ravel()[i:i+32]-Z[:,:,0].ravel()[i:i+32]).max())
    err['weight']=diff
    assert diff<1.e-7
    np.savez(cache/(name+'.npz'),F=np.vstack(F),L=np.vstack(L),P=P,Z=Z)
    save(root/(name+'_check.json'),err)
    print(name,'done',flush=True)
if __name__=='__main__':
    for name in sys.argv[1:]:build(name)
