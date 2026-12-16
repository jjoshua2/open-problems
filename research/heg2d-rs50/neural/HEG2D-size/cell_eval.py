# SPDX-License-Identifier: Apache-2.0
"""Independent differentiable evaluation and unit-area 2D Ewald."""
from cell26 import *
import jax
jax.config.update('jax_enable_x64',True)
import jax.numpy as j
from scipy.special import erfc
import sys
from base import save
ii,jj=np.triu_indices(N,1)
def ewald(x,tri,alpha=3.5,soft=None):
    A,R=geometry(tri)[:2]
    shifts=np.array([(a,b) for a in range(-3,4) for b in range(-3,4)])@A
    rt=np.linalg.norm(shifts,axis=1)
    g=np.array([(a,b) for a in range(10) for b in range(-9,10) if a or b>0])@R.T
    q=np.linalg.norm(g,axis=1)
    w=erfc(np.pi*q/alpha)/q
    g,w=2*np.pi*g[w>1e-17],w[w>1e-17]
    const=N/2*(erfc(alpha*rt[rt>0])/rt[rt>0]).sum()-N*alpha/np.sqrt(np.pi)-N*N*np.sqrt(np.pi)/alpha
    ph=x@g.T
    c,s=np.cos(ph),np.sin(ph)
    u,v=c.sum(1),s.sum(1)
    energy=(u*u+v*v)@w+const
    grad=2*((c*v[:,None]-s*u[:,None])*w)@g
    z=x[:,ii]-x[:,jj]
    z-=np.rint(z@R)@A
    # The omitted real-space tail below 1e-19 is negligible at these Ewald widths.
    disp=z[:,:,None,:]+shifts
    d2=np.einsum('...a,...a->...',disp,disp)
    b,k,l=np.where(d2<(7/alpha)**2)
    r=np.sqrt(d2[b,k,l])
    value=erfc(alpha*r)/r
    slope=-2/np.sqrt(np.pi)*alpha*np.exp(-(alpha*r)**2)
    if soft is not None:
        value-=erfc(soft*r)/r
        slope+=2/np.sqrt(np.pi)*soft*np.exp(-(soft*r)**2)
    energy+=np.bincount(b,value,minlength=len(x))
    if soft is None:return energy
    # Subtract only constants to match the earlier spectral potential convention.
    energy-=const+N*w.sum()
    h=disp[b,k,l]*((slope-value)/r**2)[:,None]
    np.add.at(grad,(b,ii[k]),h)
    np.add.at(grad,(b,jj[k]),-h)
    return energy,grad.reshape(len(x),52)

def state(tri,r,guide=False,parameters=None):
    A,R,star,beta,K,G,cg,mg,u,c,w,bb,a,bc,coeff,mult=params(tri,r,guide) if parameters is None else parameters
    diff=np.array([(a,b) for a in [-1,0,1] for b in [-1,0,1]])@A
    h=((ii<13)!=(jj<13)).astype(int)
    sp=np.r_[np.ones(13),-np.ones(13)]
    def fn(x):
        x=x.reshape(N,2)
        z=x[ii]-x[jj]
        cen=z-j.round(z@R)@A
        shifts=j.argmin(j.sum((cen[:,None,:]+diff)**2,axis=2),axis=1)
        d=cen+j.asarray(diff)[shifts]
        t=2*j.linalg.norm(d,axis=1)
        def radial(p):
            v=0.
            for b in p[h].T[::-1]:v=v*t+b
            return v*j.minimum(t-1,0.)**3
        val=radial(u).sum()
        edge=radial(c)[:,None]*d
        F=j.zeros_like(x).at[ii].add(edge).at[jj].add(-edge)
        q=.5*coeff*(F*F).sum(1)
        e=j.maximum(q-4.,0.)
        val+=mult*j.sum(q-e+e/j.sqrt(1+(e/4)**2))
        phase=x@G.T
        sn,cs=j.sin(phase),j.cos(phase)
        val+=(sn.sum(0)**2+cs.sum(0)**2-N)@cg+((sp@sn)**2+(sp@cs)**2-N)@mg
        ph=2*j.pi*z@star.T
        dist=beta*N/(2*j.pi**2)*(1-j.cos(ph)).sum(1)
        g=beta/(2*j.pi)*j.sin(ph)@star
        qs=.5*j.exp(-.5*((dist[:,None]-nn.CENTERS)/nn.WIDTHS)**2)
        vs=j.exp(-dist[:,None]*bf.BETA)[:,:,None]*g[:,None,:]
        Q=j.zeros((N,2,6)).at[ii,h].add(qs).at[jj,h].add(qs).reshape(N,12)
        V=j.zeros((N,2,3,2)).at[ii,h].add(vs).at[jj,h].add(-vs).reshape(N,6,2)
        val+=j.sum(j.tanh(Q@w+bb)@a)
        B=j.concatenate([j.ones((N,1)),j.tanh(Q@bf.W+bf.B)],1)
        y=x+F+j.einsum('ij,ijk->ik',B@bc.T,V)
        p=y@K.T
        mats=j.concatenate([j.ones((N,1)),j.cos(p),j.sin(p)],1).reshape(2,13,13)
        sg,ld=j.linalg.slogdet(mats)
        return sg.prod(),val+ld.sum()
    return fn

def evaluate(name):
    data=np.load(root/(name+'.npz'))
    tri,r=bool(data['tri']),int(data['r'])
    L=np.sqrt(np.pi*N)*r
    raw=data['data'].reshape(-1,54)
    x=raw[:,:52].copy()
    ps=x.reshape(-1,N,2)
    v=np.concatenate([ewald(z,tri) for z in np.array_split(ps,60)])/(N*L)
    np.testing.assert_allclose(ewald(ps[:12],tri,2.9),v[:12]*N*L,atol=1e-9,rtol=0)
    out={}
    for guide in ([False] if name.startswith("trishort") else [False,True]):
        fn=state(tri,r,guide)
        def log(x):return fn(x)[1]
        def obs(x):
            s,a=fn(x)
            g=jax.grad(log)(x)
            T=-.5*(g@g+j.trace(jax.hessian(log)(x)))/(N*L**2)
            return j.concatenate([j.array([s,a,T]),g])
        batch=jax.jit(jax.vmap(obs))
        u=np.vstack([np.asarray(batch(z)) for z in np.array_split(x,120)])
        assert np.isfinite(u).all()
        E=1e6*(u[:,2]+v)
        print(name,guide,E.mean(),np.std(E),flush=True)
        check=np.array([wave(pt,params(tri,r,guide)) for pt in ps[:12]])
        np.testing.assert_allclose(u[:12,:2],check,atol=1e-8,rtol=0)
        if guide:
            np.testing.assert_allclose(u[:,:2],raw[:,52:],atol=1e-7,rtol=0)
            out['proposal']=E.reshape(24,80)
            out['shift']=(u[:,1]-out['log']).reshape(24,80)
        else:
            out['log']=u[:,1]
            out['rows']=np.column_stack([E,v,x,u[:,3:]]).reshape(24,80,106)
        jax.clear_caches()
    if name.startswith("trishort"):
        np.testing.assert_allclose(u[:,:2],raw[:,52:],atol=1e-7,rtol=0)
        out.update(proposal=E.reshape(24,80),shift=np.zeros((24,80)))
    np.savez_compressed(root/(name+'_eval.npz'),**out)
if __name__=='__main__':evaluate(sys.argv[1])
