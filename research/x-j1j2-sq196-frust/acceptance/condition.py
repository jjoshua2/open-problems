"""Independent near-node check by exact rank-one interpolation of amplitudes.

For each fixed vector v, every spin configuration has a determinant affine
in d for f+d*v*v.T. So is its image under any FIXED polynomial in H.
Interpolate amplitudes and H psi separately. This does not apply to the
old nonlinear damping. Never average local energies at +/-d.
"""
import json
from pathlib import Path
import sys
import jax
import jax.numpy as jnp
import numpy as np
from qrec_verify.hamiltonians import spin_lattice, spin_model
from qrec_verify.instance import per_site_divisor
import state


def compare(paths):
    jax.config.update('jax_enable_x64',True)
    inst=json.loads(Path('instance.json').read_text())
    l=spin_lattice(inst)
    _,H,_=spin_model(**{k:l[k] for k in ('n','nn','nnn','J1','J2')})
    p=dict(np.load('state.npz'))
    func=jax.jit(state.build(inst))
    # A single update that stabilizes x can make a neighbor singular.
    # Each amplitude is separately affine. Choose v for that determinant.
    def shifted(x,v,d):
        f=p['f'] + d*jnp.outer(v,v)
        return state.build(inst)(dict(p,f=f,K=jnp.asarray(p['K'])),x[None])[0]
    batch=jax.jit(jax.vmap(shifted))
    for filename in paths:
        z=np.load(filename)
        info=json.loads(str(z['info']))
        assert info['scale']==.8 and info['quadratic']==.64
        q=z['o'].reshape(-1,5)
        i=int(q[:,1].argmax())
        x=z['xs'].reshape(-1,196)[i]
        y,h=H.get_conn(x)
        xs=np.concatenate([x[None],y])
        blocks=np.pad(xs,((0,-len(xs)%64),(0,0)),mode='edge').reshape(-1,64,196)
        f=p['f']
        U,s,Vh=np.linalg.svd(f[x>0][:,x<0])
        v=np.empty(len(x))
        v[x>0],v[x<0]=U[:,-1],Vh[-1]
        R=np.outer(v,v)
        def psi(d):
            pp=dict(p,f=f+d*R)
            return np.concatenate([np.asarray(func(pp,b)) for b in blocks])[:len(xs)]
        ref=psi(0.)
        def amplitudes(d):
            return np.exp(psi(d)-ref[0].real)
        def individual():
            # Keep the perturbed smallest singular mode away from zero
            # on both sides, even on already well-conditioned neighbors.
            vectors,mins=[],[]
            for spin in xs:
                u,sig,w=np.linalg.svd(f[spin>0][:,spin<0])
                vec=np.empty(len(x))
                vec[spin>0],vec[spin<0]=u[:,-1],w[-1]
                vectors.append(vec)
                mins.append(sig[-1])
            vv=np.pad(vectors,((0,-len(xs)%64),(0,0)),mode='edge').reshape(blocks.shape)
            def amp(d):
                step=np.sign(d)*np.maximum(abs(d),2*np.array(mins))
                steps=np.pad(step,(0,-len(xs)%64),mode='edge').reshape(-1,64)
                logs=np.concatenate([np.asarray(batch(a,b,c)) for a,b,c in zip(blocks,vv,steps)])
                return np.exp(logs[:len(xs)]-ref[0].real)
            return amp
        def energy(a):
            val=h@(a[1:]/a[0])/per_site_divisor(inst)
            assert np.isfinite(val) and abs(val.imag)<1.e-9
            return float(val.real)
        plain=np.exp(ref-ref[0].real)
        offsets=[.00005,.00013,.00026]
        common=[energy((amplitudes(d)+amplitudes(-d))/2) for d in offsets]
        individual_psi=individual()
        stable=[(individual_psi(d)+individual_psi(-d))/2 for d in offsets]
        energies=[energy(a) for a in stable]
        yield filename,dict(index=i,condition=s[0]/s[-1],recorded=q[i,4]/196,
            dense_raw=energy(plain),offsets=offsets,common=common,interpolated=energies,
            spread=float(np.ptp(energies)),recorded_minus_stable=q[i,4]/196-energies[0],
            log_abs_correction=float(np.log(abs(stable[0][0]))),same_sign=bool(plain[0].real*stable[0][0].real>0))


if __name__=='__main__':
    results=dict(compare(sys.argv[1:]))
    print(json.dumps(results,indent=2,allow_nan=False))
    assert all(r['spread']<1.e-8 and r['same_sign'] for r in results.values())
