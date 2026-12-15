# SPDX-License-Identifier: Apache-2.0
"""Zero-expectation physical-coordinate observables on the compact state."""
from trail import np, ct, fields, root, par, Path, new, old, sys, time, ProcessPoolExecutor
score = ct.CDLL(str((root/'score.so').resolve())).scores
score.argtypes = [ct.c_int]+[ct.c_void_p]*5
score.restype = None

def features(x,u,v,check=False):
    x = np.ascontiguousarray(x, dtype=float)
    n = len(x)
    g,H,D,f,b = fields(x,v)
    # Derivative in time of the log importance weight at zero time.
    L = np.trace(H,axis1=1,axis2=2)+2*f.sum(1)+26
    dl = np.zeros((n,52))
    vec = np.zeros((n,12,52))
    div = np.zeros((n,12))
    score(n,*(a.ctypes.data for a in (x,par,dl,vec,div)))
    np.testing.assert_allclose((dl*v).sum(1),np.trace(D,axis1=1,axis2=2),atol=1.e-8)
    dl += 2*b.sum(2)
    S = div+2*(vec@u[...,None])[...,0]
    if check:
        from eval_coupled import controls
        np.testing.assert_allclose(S,controls(x,u),atol=1.e-10)
    T = (vec@dl[...,None])[...,0]
    # Group Fourier pair fields over the dihedral orbits, with both spin channels.
    out,proj = [S],[T]
    a = np.arange(0,8)
    ph = 2*np.pi*x[:,:,:,None]*a
    co = np.exp(1j*ph)
    for i in range(1,8):
        for j in range(i+1):
            if i*i+j*j>49: break
            c = p = 0
            for h,k in set([(i,j),(j,i),(i,-j),(j,-i)]):
                if h==0 and k<0: continue
                z = co[:,:,0,h]*(co[:,:,1,k] if k>=0 else co[:,:,1,-k].conj())
                y = np.stack([z,z*np.where(np.arange(26)<13,1,-1)],2)
                rho = y.sum(1)
                wave = np.array([h,k])*(2*np.pi)
                # Gradient of |rho|^2 divided by two.
                vel = -(y*rho[:,None].conj()).imag.transpose(0,2,1)
                c = c+(26-abs(rho)**2)*(wave@wave)+2*(vel@(u.reshape(n,26,2)@wave)[...,None])[...,0]
                p = p+(vel@(dl.reshape(n,26,2)@wave)[...,None])[...,0]
            out.append(c)
            proj.append(p)
    S,T = np.column_stack(out),np.column_stack(proj)
    l = L[:,None]
    return np.column_stack([S,l*S+T,(l*l-1)*S+2*l*T])

def job(t):
    s,i = t
    folder = Path('order') if s in old else root
    with np.load(folder/f'phys{s}.npz') as z:
        return features(*(z[k][i:i+400] for k in ['x','u','v']),check=i==0)

if __name__=='__main__':
    with ProcessPoolExecutor(2) as pool:
        for s in map(int,sys.argv[1:]):
            if s in new:
                while not (root/f'phys{s}.npz').exists(): time.sleep(2)
                time.sleep(1)
            a = np.concatenate(list(pool.map(job,[(s,i) for i in range(0,9600,400)])))
            assert np.isfinite(a).all()
            print(s,a.shape,flush=True)
            np.save(root/f'score{s}.npy',a)
