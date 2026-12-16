# SPDX-License-Identifier: Apache-2.0
"""Restore just the radial Jastrow cusp in the physical box using a short-range difference."""
from data import *
from generate import fields,features,mul,dot
from state_capped import build
from imbalance import k as spin
import jax
jax.config.update('jax_enable_x64',True)


def radial(x,L,up,width):
    n=x.shape[1]
    i,j=np.triu_indices(n,1)
    gamma=np.where((i<up)==(j<up),1/3,1.)
    a=np.pi*(x[:,i]-x[:,j])
    d=(L/np.pi)*np.linalg.norm(np.sin(a),axis=-1)
    t=(d/width)**2
    f=gamma*np.exp(-t)
    delta=(f*(1-2*t)/np.maximum(d,1e-30))[:,:,None]*(L**2/(2*np.pi))*np.sin(2*a)
    grad=np.zeros_like(x)
    np.add.at(grad,(slice(None),i),delta)
    np.add.at(grad,(slice(None),j),-delta)
    return (d*f).sum(-1),grad.reshape(len(x),-1)


def evaluate_cell(k,folder='draws'):
    n,r,_=dims(k)
    up=int(k.split('_')[2])
    L=r*np.sqrt(n*np.pi)
    s=1e6/(2*n*L**2)
    widths=np.sqrt(r)*np.array([.5,1.,2.] if folder=='draws' else [2.])
    coef=reciprocal(40) if k==targets[0] else spectral
    def batch(raw):
        x=raw[:,2:2+2*n].copy().reshape(-1,n,2)
        u=raw[:,2+2*n:].copy()
        f,g=features(x,L,r)
        parts=[radial(x,L,up,w) for w in widths]
        grad=np.stack([u+g[:,:,ids]@coef]+[a[1] for a in parts],axis=2)
        log=2*f[:,ids]@coef
        y=x.copy()
        v=u.copy()
        for _ in range(8):
            D,H=fields(y,v,n/26)[2:4]
            J=np.eye(2*n)+H/8
            log+=np.linalg.slogdet(J)[1]
            grad=np.linalg.solve(J,grad)
            v=mul(J,v)
            y+=D.reshape(y.shape)/8
        out=[]
        for j,(w,(a,b)) in enumerate(zip(widths,parts)):
            A,B=radial(y,L,up,w)
            q=B-grad[:,:,1+j]
            e=s*(2*dot(grad[:,:,0],q)+dot(q,q)-2*(dot(v,B)-dot(u,b)))
            out.append(np.column_stack([log+2*(A-a),e,log]))
        return np.stack(out,axis=1)
    raw=np.load(folder+'/'+k+'.npz')['rows']
    pos=raw[:3,0,2:2+2*n].copy().reshape(-1,n,2)
    h=1e-6
    dx=np.random.default_rng(37).normal(size=pos.shape)/n
    for w in widths:
        fn=lambda z:radial(z,L,up,w)
        fd=(fn(pos+h*dx)[0]-fn(pos-h*dx)[0])/(2*h)
        np.testing.assert_allclose(fd,dot(fn(pos)[1],dx.reshape(3,-1)),atol=1e-7)
    flat=raw.reshape(-1,raw.shape[-1])
    a=np.vstack([batch(flat[i:i+32]) for i in range(0,len(flat),32)]).reshape(*raw.shape[:2],len(widths),3)
    y=evaluate(fresh(k,folder)[1][-1],coef)
    np.testing.assert_allclose(a[:,:,0,2],y[:,:,0],atol=1e-8)
    c=np.array([1.,.85,.7,.55,.4,.3,.25,.22,.19,.16,.14,.12,.10,.08,.06,.04])
    z=np.tile(raw[:4,0],(len(c),1))
    z[:,2:2+2*n]=.5+np.repeat(c,4)[:,None]*(z[:,2:2+2*n]-.5)
    p=dict(np.load('models/'+k+'/params.npz'))
    l=build(json.loads(Path('instances',k+'.json').read_text()))(p,z[:,2:2+2*n]*L)[1]
    v=(2*np.asarray(l)[:,None]+batch(z)[:,:,0]).reshape(len(c),4,-1)
    stress=(v-v[:1]+2*n*np.log(c[:,None,None]))[1:].max((0,1))
    out={}
    for j,w in enumerate(widths):
        val=np.stack([a[:,:,j,0],a[:,:,j,1]+y[:,:,1]],-1)
        b=stats(val)
        out[str(round(w/np.sqrt(r),1))]=dict(saving=gain(b,stats(y)),ess=b[3],peak=b[5],stress=stress[j])
    print(k,out,flush=True)
    return out


if __name__=='__main__':
    save('radial_fix.json',{k:evaluate_cell(k) for k in [targets[0],*targets[-2:],spin]})
    save('radial_repeat.json',evaluate_cell(targets[0],'repeat'))
