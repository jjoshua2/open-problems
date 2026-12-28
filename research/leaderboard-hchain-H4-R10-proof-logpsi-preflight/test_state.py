"""Local JAX qualification, run before scorer; not yet run in hosted JS."""
import json
import sys
from pathlib import Path
import itertools
import numpy as np
import jax
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
from state import build, terms

perms=[(0,2,1,3,1),(2,0,1,3,-1),(0,2,3,1,-1),(2,0,3,1,1)]
sites=np.zeros((4,3)); sites[:,2]=np.arange(4)*10.

def literal(x, baseline=False):
    # Independent literal antisymmetrizer, no orbit-replacement code.
    y=x.reshape(4,3); amp=action=0.
    m=sum(min(np.linalg.norm(y[i]-sites[s]) for s in ((0,2) if i<2 else (1,3))) for i in range(4))
    for *order,sgn in perms:
        rr=y[np.argsort(order)]-sites
        r=np.linalg.norm(rr,axis=1)
        p=rr*(1+r[:,None]/4)
        q=np.stack([rr[:,0]*rr[:,2],rr[:,1]*rr[:,2],rr[:,2]**2-(rr[:,0]**2+rr[:,1]**2)/2],axis=1)
        lp=rr*(1+r[:,None])/(2*r[:,None])
        lq=2*q/r[:,None]
        P=1.; LP=W=0.
        for i,j in itertools.combinations(range(4),2):
            d=10*(j-i)
            if not baseline:
                u=-.41*np.array([1,1,-2])/d**3
                v=1.6*np.array([1,1,-1])/d**4
                P+=np.dot(u,p[i]*p[j])+np.dot(v,p[i]*q[j]-q[i]*p[j])
                LP+=np.dot(u,lp[i]*p[j]+p[i]*lp[j])+np.dot(v,lp[i]*q[j]+p[i]*lq[j]-lq[i]*p[j]-q[i]*lp[j])
            a,b=y[order.index(i)],y[order.index(j)]
            W+=1/d+1/np.linalg.norm(a-b)-1/np.linalg.norm(a-sites[j])-1/np.linalg.norm(b-sites[i])
        e=sgn*np.exp(m-r.sum())
        amp+=e*P; action+=e*(LP+W*P-2*P)
    return amp,m,action/amp if amp!=0 else np.nan

def potential(y):
    y=y.reshape(4,3)
    return sum(1/np.linalg.norm(y[i]-y[j])+1/(10*(j-i)) for i,j in itertools.combinations(range(4),2))-sum(np.linalg.norm(y[i]-sites[a])**-1 for i in range(4) for a in range(4))

def main():
    inst=json.loads(Path(sys.argv[1]).read_text())
    fn=build(inst); params={"fixed":jnp.asarray(1.,dtype=jnp.float64)}
    rng=np.random.default_rng(271101)
    c=sites[[0,2,1,3]]
    loc=c+rng.normal(size=(500,4,3))
    overlap=rng.uniform([-8,-8,-10],[8,8,42],size=(500,4,3))
    cfg=np.concatenate([loc,overlap]).reshape(-1,12)
    ref=[]
    for x in cfg:
        a,m,_=literal(x); ref.append(np.log(abs(a))-m+(1j*np.pi if a<0 else 0j))
    ref=np.array(ref)
    got=np.asarray(jax.jit(fn)(params,jnp.asarray(cfg)))
    np.testing.assert_allclose(got.real,ref.real,atol=1e-8,rtol=0)
    np.testing.assert_allclose(got.imag,ref.imag,atol=0,rtol=0)
    swap=cfg.reshape(-1,4,3).copy()
    swap[:,[0,1]]=swap[:,[1,0]]
    gs=np.asarray(fn(params,jnp.asarray(swap.reshape(-1,12))))
    np.testing.assert_allclose(gs.real,got.real,atol=1e-10,rtol=0)
    np.testing.assert_allclose(np.abs(gs.imag-got.imag),np.pi,atol=0,rtol=0)
    # Exact duplicate coordinates produce a mathematical node. Avoid evaluating
    # Coulomb or log derivatives at that singular point.
    nodes=loc[:50].copy(); nodes[:,1]=nodes[:,0]
    gn=np.asarray(fn(params,jnp.asarray(nodes.reshape(-1,12))))
    assert np.all(np.isneginf(gn.real))
    for eps in (1e-5,1e-8,1e-10):
        near=nodes.copy();near[:,1,0]+=eps
        vals=np.asarray(fn(params,jnp.asarray(near.reshape(-1,12))))
        for k,y in enumerate(near):
            # Near-node subtraction is ill-conditioned; compare scaled
            # amplitudes with an absolute rather than arbitrary relative gate.
            a,m,_=literal(y.ravel())
            v=np.exp(vals[k].real+m)*(-1 if vals[k].imag else 1)
            assert abs(a-v)<2e-12
            if abs(a)>1e-12: assert np.sign(v)==np.sign(a)
    # Actual derivatives of submitted JAX code compared with independent
    # analytic full-H action of the literal proof, including every Coulomb pair.
    real=lambda x:jnp.real(fn(params,x[None,:])[0])
    g=jax.jit(jax.grad(real)); h=jax.jit(jax.hessian(real))
    errors=[]
    for x in cfg[:80]:
        _,_,refE=literal(x)
        E=-.5*(np.trace(np.asarray(h(jnp.asarray(x))))+np.sum(np.asarray(g(jnp.asarray(x)))**2))+potential(x)
        errors.append(abs(E-refE))
    assert max(errors)<1e-8,max(errors)
    assert len(terms())==55
    # Never include nodes in logpsi-check; the independent reference is the
    # literal proof, not the adapter's own emitted result.
    np.savez("configs.npz",x=cfg,logpsi=ref)
    np.savez("params.npz",fixed=np.asarray(1.,dtype=np.float64))
    print(json.dumps({"amplitude_configs":len(cfg),"node_configs":len(nodes),"near_configs":150,
                      "physical_action_configs":80,"max_abs_local_energy_dev_Ha":max(errors)}))
if __name__=="__main__":main()
