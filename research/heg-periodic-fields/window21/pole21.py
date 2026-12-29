# SPDX-License-Identifier: Apache-2.0
"""Check determinant plus two-row replacements at a singular Slater matrix.

Use only the input features of the pinned state. Form a different polynomial
continuation of its signed amplitude. Never modify the submission evaluator.
"""
from pathlib import Path
from itertools import permutations
import hashlib
import json
import sys
import types
import numpy as np
import jax
import jax.numpy as jnp

jax.config.update('jax_enable_x64',True)
assert jax.default_backend()=='cpu' and __debug__
DATA=Path('window21/data')
SOURCE='8d602d4816f8b2308fe59c22498ffa5387d4fdf74c936110ad66d91e07df4c3c'


def terms(M,D,W,u,v):
    A=M+jnp.outer(u,v)
    s,log=jnp.linalg.slogdet(A)
    inverse=jnp.linalg.inv(A)
    right=v@inverse
    d=1-right@u
    H=D@inverse
    J=(H@u)[:,:,None]*right[None,None,:]
    def pair(X,Y):
        diag=jnp.einsum('aii->ai',X)
        other=jnp.einsum('aii->ai',Y)
        return (jnp.einsum('ijab,ai,bj->',W,diag,other)-
                jnp.einsum('ijab,aij,bji->',W,X,Y))/2
    c=d*(1+pair(H,H))+pair(H,J)+pair(J,H)
    return s*c,log,d


def toy():
    # Explicit polynomial, including the singular determinant. Derivatives
    # must work with the old matrix singular, including for varying D and W.
    r=np.random.default_rng(214873)
    n=4
    q=lambda *s:jnp.asarray(r.normal(size=s))
    M=jnp.diag(jnp.array([2.,1.,-3.,0.]))
    V=q(n,n); C=q(2,n,n); B=q(2,n,n); F=q(n,n,2,2); G=q(n,n,2,2)
    perms=np.asarray(list(permutations(range(n))))
    sign=jnp.asarray([(-1)**sum(x>y for i,x in enumerate(p) for y in p[i+1:]) for p in perms])
    indices,orders=jnp.arange(n),jnp.asarray(perms)
    def det(x):
        entries=x[indices,orders]
        return sign@(entries[:,0]*entries[:,1]*entries[:,2]*entries[:,3])
    ix=jnp.asarray([(i,j,a,b) for i in range(n) for j in range(n) if i!=j
                    for a in range(2) for b in range(2)])
    def truth(M,D,W):
        def exchange(c):
            i,j,a,b=c
            R=M.at[i].set(D[a,i]).at[j].set(D[b,j])
            return W[i,j,a,b]*det(R)
        return det(M)+jax.vmap(exchange)(ix).sum()/2
    @jax.jit
    def point(t):
        def pair(z):
            x,d,w=M+z*V,C+jnp.sin(z)*B,F+z*z*G
            a,b,_=terms(x,d,w,jnp.array([0.,0.,0.,1.]),jnp.array([0.,0.,0.,1.]))
            return jnp.stack([a*jnp.exp(b),truth(x,d,w)])
        return jnp.stack([pair(t),jax.jacfwd(pair)(t),jax.jacfwd(jax.jacfwd(pair))(t)])
    tests=[]
    for z in (0.,1.e-13,-1.e-13,.002,-.08,.15):
        x=np.asarray(point(z))
        assert np.isfinite(x).all()
        np.testing.assert_allclose(x[:,0],x[:,1],rtol=2.e-12,atol=2.e-11)
        tests.append(dict(offset=z,explicit=x[:,1].tolist(),error=(x[:,0]-x[:,1]).tolist()))
    return tests


def features(path,inst):
    code=Path(path).read_bytes()
    assert hashlib.sha256(code).hexdigest()==SOURCE
    # For this one polarized liquid, U, M, row slopes and pair tensor W
    # suffice. Cut the source before the slogdet and inverse contractions.
    a,b=code.decode().split('        for M in rows:\n')
    assert b.startswith('            sg, la = jnp.linalg.slogdet(M)')
    a+='        return U, rows[0], slopes[0], W\n    return single\n'
    module=types.ModuleType('polar_features')
    module.__file__=str(path)
    exec(compile(a,str(path),'exec'),module.__dict__)
    return module.build(inst)


def reference(key,build):
    if build:
        path=Path('work/window21')/(key+'-probe.npz')
        r=json.loads((DATA/(key+'build.json')).read_bytes())
        assert hashlib.sha256(path.read_bytes()).hexdigest()==r['probe_sha256']
        assert r['checkpoint']==hashlib.sha256((DATA/(key+'.npz')).read_bytes()).hexdigest()
        with np.load(path,allow_pickle=False) as z:
            y=z['main']
            return path,dict(x=z['x'],logpsi=y[:,1]+1j*np.pi*(y[:,3]<0),
                             grad=y[:,7:],T=y[:,4]),r
    path=DATA/(key+'ref.npz')
    with np.load(path,allow_pickle=False) as z:
        return path,dict(z),None

def run(file,key,mode='pilot'):
    assert mode in ('build','pilot')
    r=toy()
    inst=json.loads((DATA/'instance30.json').read_text())
    f=features(file,inst)
    with np.load(DATA/(key+'.npz'),allow_pickle=False) as raw:
        w={k:jnp.asarray(raw[k]) for k in raw}
    assert w['P2'].size and not w['tp'].size and not w['cq'].size and 'joint' not in w
    assert inst['params']['N_up']==21 and inst['params']['N_dn']==0
    @jax.jit
    def matrix(x):
        return f(w,x)[1]
    @jax.jit
    def evaluate(x,u,v,ref,phase):
        def amp(y):
            U,M,D,W=f(w,y)
            a,b,d=terms(M,D,W,u,v)
            return phase*a*jnp.exp(U+b-ref)
        def row(e):
            return jax.jvp(lambda z:jax.jvp(amp,(z,),(e,))[1],(x,),(e,))
        g,t=jax.lax.map(row,jnp.eye(42,dtype=x.dtype))
        U,M,D,W=f(w,x)
        a,b,d=terms(M,D,W,u,v)
        return amp(x),g,-5.e5/21*t.sum(),a,d
    tests=[]
    path,z,build=reference(key,mode=='build')
    def measure():
        for i,(x,y,g,t) in enumerate(zip(z['x'],z['logpsi'],z['grad'],z['T'])):
            a,s,b=np.linalg.svd(np.asarray(matrix(x)))
            shifts=[]
            for k in (.5,2.):
                out=evaluate(x,a[:,-1]*k*s[0],b[-1],y.real,float(1 if y.imag==0 else -1))
                mass,grad,num,c,d=[np.asarray(v) for v in out]
                shifts.append(dict(k=k,amplitude=float(mass),dgrad=float(abs(grad/mass-g).max()),
                    numeratorError=float(num-t),kineticError=float(num/mass-t),
                    correction=float(c),anchorRatio=float(d)))
            tests.append(dict(index=i,condition=float(s[0]/s[-1]),reference=float(t),shifts=shifts))
    measure()
    group=[j['shifts'] for j in tests]
    summary=dict(shiftSpread=max(abs(p['kineticError']-q['kineticError']) for p,q in group),
             maxAmplitudeError=max(abs(s['amplitude']-1) for h in group for s in h),
             **{n:max(abs(s[n]) for h in group for s in h) for n in ('dgrad','numeratorError','kineticError')})
    print(key,summary,flush=True)
    doc=dict(toy=r,checks=tests,summary=summary,source=SOURCE,jax=jax.__version__,
             reference=hashlib.sha256(path.read_bytes()).hexdigest())
    if build:
        # compare both shifts with the Hessian of the packaged log-amplitude
        diff=np.asarray(build['main']['perRow']['kinetic'])
        err=np.asarray([[s['kineticError'] for s in h] for h in group])
        spread=abs(err[:,0]-err[:,1])
        doc['packagedError']=-err-diff[:,None]
        doc['packagedError']=doc['packagedError'].tolist()
        doc['rankTwoCondition']=[]
        for x in z['x']:
            sigma=np.linalg.svd(np.asarray(matrix(x)),compute_uv=False)
            doc['rankTwoCondition'].append(float(sigma[0]/sigma[-2]))
        print('max errors on full set, direct, worst index, shift spread',
              abs(err+diff[:,None]).max(),abs((err+diff[:,None])[48:]).max(),
              int(np.argmax(abs(err+diff[:,None]).max(1))),spread.max())
    with (DATA/(key+('build' if build else '')+'pole.json')).open('x') as f:
        f.write(json.dumps(doc,allow_nan=False)+'\n')
    if build:
        return
    assert summary['shiftSpread']<.0001 and summary['maxAmplitudeError']<1.e-7
    assert summary['dgrad']<1.e-6 and summary['kineticError']<.0001


if __name__=='__main__':
    run(*sys.argv[1:])
