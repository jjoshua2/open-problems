"""Rebuild local energies from independent JAX log amplitudes over all connected rows."""
import jax
jax.config.update('jax_enable_x64',True)
import numpy as np
from pathlib import Path
import sys, json, ctypes, hashlib
n=int(sys.argv[1])
root=Path('candidate'+str(n))
sys.path.insert(0,str(root.resolve()))
import model
z=dict(np.load(root/'weights.npz'))
K=z['K']
i,j=np.nonzero(np.triu(K))
apply=jax.jit(model.build(dict(model='Heisenberg',n_sites=n)))
host=ctypes.CDLL(str((root/'host.so').resolve()))
assert host.qmbl_init(str(root/'state.dat').encode())==0
host.logpsi.argtypes=[ctypes.c_void_p,ctypes.c_int,ctypes.c_int,ctypes.c_void_p,ctypes.c_void_p]
host.logpsi.restype=None
fit=json.loads(Path(f'fit-{n}.json').read_text())
c=np.array(fit['fits']['history'][-1]['coef'])*.5
c[0]+=.5
checks=[]
allx=[]
ally=[]
for f in sorted(Path('sp').glob(f'half{n}-*.npz')):
    a=np.load(f)
    x=a['xs'].reshape(-1,n)
    energy=((a['Y']@c)/(a['X']@c)).reshape(-1)
    idx=np.r_[np.arange(16)*len(x)//16,np.argsort(abs(energy-np.median(energy)))[-8:]]
    xs=[]
    js=[]
    offsets=[0]
    for row in x[idx]:
        m=row[i]!=row[j]
        rows=np.repeat(row[None,:],1+m.sum(),axis=0)
        r=np.arange(1,len(rows))
        rows[r,i[m]]*=-1
        rows[r,j[m]]*=-1
        xs.extend(rows)
        js.append(K[i[m],j[m]])
        offsets.append(len(xs))
    xs=np.ascontiguousarray(xs,np.int8)
    y=np.asarray(apply(z,xs))
    re=np.empty(len(xs))
    im=np.empty_like(re)
    host.logpsi(xs.ctypes.data,len(xs),n,re.ctypes.data,im.ctypes.data)
    assert np.isfinite(y).all() and np.isfinite(re+im).all()
    err=np.max(abs(np.expm1(re+1j*im-y)))
    val=[]
    hostval=[]
    ly=re+1j*im
    for k,(start,end) in enumerate(zip(offsets,offsets[1:])):
        row=xs[start]
        val.append(.125*row@K@row+.5*js[k]@np.exp(y[start+1:end]-y[start]))
        hostval.append(.125*row@K@row+.5*js[k]@np.exp(ly[start+1:end]-ly[start]))
    ix=int(np.argmax(abs(np.array(val)-energy[idx])))
    print("extreme",idx[ix],"JAX",val[ix]/n,"dense C",hostval[ix]/n,"pivot",energy[idx[ix]]/n,"original",a["o"].reshape(-1,6)[idx[ix]],"weight",(a["X"]@c).ravel()[idx[ix]]**2,"fresh error",np.max(abs(np.array(val)-hostval))/n)
    delta=np.max(abs(np.array(val)-energy[idx]))/n
    result=dict(data=f.name,n=len(idx),rows=len(xs),max_relative_amplitude=float(err),max_abs_energy_per_site=float(delta))
    print(result,flush=True)
    fresh=float(np.max(abs(np.array(val)-hostval))/n)
    result.update(archived_screen_pass=bool(delta<1.e-7),max_fresh_abs_energy_per_site=fresh,
                  worst_row=int(idx[ix]),worst_weight=float((a['X']@c).ravel()[idx[ix]]**2))
    assert err<1.e-6 and fresh<1.e-7
    if n==64:
        assert delta<1.e-7
    checks.append(result)
    allx.append(xs)
    ally.append(y)
assert checks
np.savez(root/'configs.npz',x=np.concatenate(allx),logpsi=np.concatenate(ally))
(root/'parity.json').write_text(json.dumps(dict(checks=checks,sha256={k:hashlib.sha256((root/k).read_bytes()).hexdigest() for k in ('weights.npz','model.py','host.cpp','state.dat','configs.npz')}),indent=2)+'\n')
