"""Run inside a candidate directory after compiling host.cpp. No training traces needed."""
import ctypes
import hashlib
from pathlib import Path
import json
import jax
jax.config.update('jax_enable_x64',True)
import numpy as np
import sys
sys.path.insert(0,str(Path.cwd()))
import model
for name,sha in json.loads(Path('parity.json').read_text())['sha256'].items():
    assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==sha,name
cfg=np.load('configs.npz')
x=np.ascontiguousarray(cfg['x'],np.int8)
assert np.all(x.sum(1)==0) and (abs(x)==1).all()
n=x.shape[1]
host=ctypes.CDLL('./host.so')
assert host.qmbl_init(b'state.dat')==0
host.logpsi.argtypes=[ctypes.c_void_p,ctypes.c_int,ctypes.c_int,ctypes.c_void_p,ctypes.c_void_p]
host.logpsi.restype=None
re=np.empty(len(x))
im=np.empty(len(x))
host.logpsi(x.ctypes.data,len(x),n,re.ctypes.data,im.ctypes.data)
p=dict(np.load('weights.npz'))
apply=jax.jit(model.build({'n_sites':n,'model':'Heisenberg'}))
y=np.asarray(apply(p,x))
for name,logamp in [('JAX',y),('C',re+1j*im)]:
    error=float(np.max(np.abs(np.expm1(logamp-cfg['logpsi']))))
    print(name,len(x),error)
    assert error<1.e-6
# Each reference configuration is followed by every unlike-spin connected row.
i,j=np.nonzero(np.triu(p['K']))
start=0
diff=[]
while start<len(x):
    row=x[start]
    m=row[i]!=row[j]
    stop=start+1+int(m.sum())
    adj=np.tile(row,(m.sum(),1))
    adj[np.arange(m.sum()),i[m]]*=-1
    adj[np.arange(m.sum()),j[m]]*=-1
    np.testing.assert_array_equal(adj,x[start+1:stop])
    def e(logpsi):
        return (.125*row@p['K']@row+.5*p['K'][i[m],j[m]]@np.exp(logpsi[start+1:stop]-logpsi[start]))/n
    diff.append(abs(e(y)-e(re+1j*im)))
    start=stop
print('fresh local energies',len(diff),float(max(diff)))
assert start==len(x) and len(diff)==48 and max(diff)<1.e-7
