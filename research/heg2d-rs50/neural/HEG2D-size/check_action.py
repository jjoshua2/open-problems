# SPDX-License-Identifier: Apache-2.0
"""Check compressed regions, independent gradients and core/long-wave conventions."""
import action as act, plasma, breadth
from base import *
from size_checks import jax, build_base
import jax.numpy as j
from jax.scipy.special import erf
from scipy.special import erfc

def load(name):
    folder,k=act.cases[name]
    root=Path(folder)
    tp=Path('../HEG2D-tangent')
    if name in ['26','21']:
        file=tp/'models'/(k+'_close')/'params.npz'
        inst=tp/'instances'/(k+'.json')
    else:
        file=root/('parameters.npz' if folder.startswith('long') else k+'_model.npz')
        inst=Path('instances',k+'.json')
    p=dict(np.load(file))
    p.setdefault('cutoff',np.array(box(k)[3]/2))
    return json.loads(inst.read_text()),p,np.load(root/(k+'.npz'))['rows']

def builder(k,time=True,boost=True):
    # Additional input log amplitude at fractional coordinates.
    n,r,up,L=box(k)
    t=tau50*(r/50)**1.5
    p=1+r/20
    i,h=np.triu_indices(n,1)
    v=np.array([(a,b) for a in range(21) for b in range(-20,21) if a>0 or b>0])
    g=2*np.pi*np.linalg.norm(v,axis=1)/L
    coeff=-p*t*2*np.pi/(3*L**2*g)*erfc(2*np.sqrt(t)*g)*np.exp(-.25*(g*r)**2)
    def shift(x):
        z=x.reshape(n,2)
        d=z[i]-z[h]
        R=j.linalg.norm(d-j.round(d),axis=-1)*L
        width=-p*t*j.sum((erf(R/(4*np.sqrt(p*t)))-erf(R/(4*np.sqrt(t))))/R)
        phase=2*j.pi*(z@v.T)
        extra=coeff@(j.cos(phase).sum(0)**2+j.sin(phase).sum(0)**2-n)
        return time*width+boost*extra
    return shift

def screen(name):
    folder,k=act.cases[name]
    inst,p,raw=load(name)
    n,r,up,L=box(k)
    start=positions(raw[:8,0],n)[0]
    c=np.array([1.,.85,.7,.55,.4,.3,.25,.22,.19,.16,.14,.12,.10,.08,.06,.04])
    x=(.5+c[:,None,None,None]*(start[None]-.5)).reshape(-1,n,2)
    psi=build_base(inst)
    base=np.asarray(jax.jit(psi)(p,x.reshape(len(x),-1)*L)[1])
    y=x.copy()
    C=gauss(x,L,up,r/4)[0]
    ld=np.zeros(len(x))
    for j0 in range(8):
        D,H=fields(y,np.zeros((len(x),2*n)),n/26)[2:4]
        sg,l=np.linalg.slogdet(np.eye(2*n)+H/8)
        assert (sg==1).all()
        if not j0:
            t=tau50*(r/50)**1.5
            a,b=reciprocal(r)[:2]
            amp=-a*t*potential(x,L,t)[0][:,2]-b*L**2/(2*t)*dot(D,D)
        ld+=l
        y+=D.reshape(x.shape)/8
    original=2*(base+amp+gauss(y,L,up,r/4)[0]-C)+ld
    def pressure(f):
        z=(original[:,None]+2*f).reshape(len(c),-1,f.shape[1])
        return (z[1:]-z[:1]+2*n*np.log(c[1:,None,None])).max((0,1))
    if name in act.dev:
        names=plasma.kernels(k)[2]
        F=np.vstack([plasma.delta(x[i:i+8],k)[0] for i in range(0,len(x),8)])
    else:
        names=act.which(k)
        F=act.shifts(x,k)[0]
    stress=dict(zip(names,pressure(F),strict=True))
    pred,grad=jax.jit(jax.vmap(jax.value_and_grad(builder(k))))(start[:3].reshape(3,-1))
    v,g=act.shifts(start[:3],k)
    err=float(abs(pred-v[:,3]).max())
    dg=float(abs(grad-g[:,:,3]).max())
    assert max(err,dg)<1.e-7
    print(name,max(stress.values()),err,dg,flush=True)
    jax.clear_caches()
    return dict(stress=stress,log_error=err,gradient_error=dg)

if __name__=='__main__':
    save('filter_checks.json',{name:screen(name) for name in act.cases})
