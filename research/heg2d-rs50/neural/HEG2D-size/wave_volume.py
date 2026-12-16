# SPDX-License-Identifier: Apache-2.0
"""Trace-controlled Gaussian estimator of the flow Jacobian and its logarithmic derivative."""
import numpy as np
from scipy.sparse.linalg import cg, LinearOperator
from common import fields
from wave_flow import Flow
from base import box,positions,Path,save
import wave_forecast as wf

def step(op,x,v,z,w):
    """v is transported input score, z and w independent standard normal probes."""
    eps=1.e-16
    D,h,t=op.evaluate(x+1j*eps*v.reshape(x.shape),trace=True)
    X=lambda a:h(a).real/8
    dX=lambda a:h(a).imag/(8*eps)
    J=LinearOperator((len(v),len(v)),matvec=lambda a:a+X(a),dtype=float)
    def solve(a):
        y,info=cg(J,a,rtol=1.e-13,maxiter=200)
        if info:raise ArithmeticError('volume solve failed')
        return y
    # e^X z by Taylor action. The inherited norm bound on X is strictly below one.
    p=s=z.copy()
    for j in range(1,21):
        p=X(p)/j
        s=s+p
        if np.linalg.norm(p)<1.e-16*np.linalg.norm(z):break
    b=solve(s)
    logw=t.real/8+.5*((z-b)@(z+b))
    dlog=t.imag/(8*eps)+(solve(w)-w)@dX(w)
    return x+D.real/8,v+X(v),logw,dlog

def cv2(l):
    # l contains log eigenvalues of the remaining Gaussian determinant factor.
    if max(l)>=.5*np.log(2):return None
    # 1/(c sqrt(2-c^2)), without subtracting nearly equal linear terms.
    return -.5*np.log1p(-np.expm1(2*l)**2).sum()

def test(name):
    k=wf.keys[name]
    n,r,u,L=box(k)
    op=Flow(n)
    assert wf.breadth.bound(n)<1
    raw=np.load(Path(wf.folder,k+'.npz'))['rows'][:8,0]
    x,v=positions(raw,n)
    x=np.concatenate([x,.5+.08*(x[:1]-.5)])
    v=np.concatenate([v,v[:1]])
    # Compressed point uses a fixed test vector, not a score of its physical state.
    rng=np.random.default_rng(3698+n)
    out=[]
    for i,(a,g) in enumerate(zip(x,v)):
        mx=a.copy()
        mg=g.copy()
        dvar=basevar=0.
        logvar=rawvar=0.
        logw=grad=exact=derivative=0.
        e=np.zeros(4)
        for j in range(8):
            D,H,T=fields(a[None],g[None],n/26)[2:5]
            X,Y=H[0]/8,T[0]/8
            A=np.eye(2*n)+X
            eig=np.linalg.eigvalsh(X)
            assert np.max(abs(eig))<1.
            logdet=np.log1p(eig).sum()
            residual=np.log1p(eig)-eig
            logvar+=cv2(residual)
            naive=cv2(np.log1p(eig))
            if naive is None:rawvar=np.inf
            else:rawvar+=naive
            U=np.linalg.solve(A,Y)
            dlog=np.trace(U)
            def var(M):return .5*np.sum((M+M.T)**2)
            dvar+=var(U-Y)
            basevar+=var(U)
            z,w=rng.normal(size=(2,2*n))
            # Matrix-free path tested on two draws and a contraction. Dense reference on all.
            if i in [0,1,8]:
                mx,mg,value,slope=step(op,mx,mg,z,w)
                l,Q=np.linalg.eigh(X)
                ref=np.trace(X)+.5*((1-(np.exp(l)/(1+l))**2)@(Q.T@z)**2)
                ref_slope=np.trace(Y)+w@(U-Y)@w
                logw+=value
                grad+=slope
            a=a+D.reshape(a.shape)/8
            g=A@g
            exact+=logdet
            derivative+=dlog
            if i in [0,1,8]:
                e=np.maximum(e,[np.max(abs(mx-a)),np.max(abs(mg-g)),abs(ref-value),abs(ref_slope-slope)])
        unit=1.e6/(2*n*L**2)
        d=dict(logdet=exact,directional=derivative,log_second_ratio=logvar,
               naive_log_second_ratio=rawvar if np.isfinite(rawvar) else 'infinite',
               cv=np.sqrt(np.expm1(logvar)),slope_se=unit*np.sqrt(dvar),naive_slope_se=unit*np.sqrt(basevar))
        if i in [0,1,8]:
            d.update(errors=e,probe_log_weight=logw,probe_slope=grad)
            assert max(e[:3])<1.e-7 and e[3]<1.e-5, e
        out.append(d)
    print(name,'regular medians',np.median([[d['cv'],np.sqrt(np.expm1(d['naive_log_second_ratio'])),d['slope_se'],d['naive_slope_se']] for d in out[:8]],0),
          'compressed',out[-1],flush=True)
    return out
if __name__=='__main__':save('volume_results.json',{name:test(name) for name in wf.keys})
