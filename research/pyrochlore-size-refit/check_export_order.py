"""Check the two exports on the same configurations, in different batch orders."""
import ctypes as ct
import hashlib
import json
from pathlib import Path

import numpy as np

def verify():
    lib=ct.CDLL('./host.so')
    lib.qmbl_init.argtypes=[ct.c_char_p]
    lib.logpsi.argtypes=[ct.c_void_p,ct.c_int,ct.c_int,ct.c_void_p,ct.c_void_p]
    lib.logpsi.restype=None
    old=Path('state96.dat').read_bytes()
    new=Path('variance96.dat').read_bytes()
    fit=json.load(open('fit96.json'))['coefficients']
    assert old[:-200]==new[:-200] and old!=new
    for b,k in [(old,'extended'),(new,'extvar')]:
        assert b[-200:]==np.array(fit[k],'<f8').tobytes()
    z=np.load('ref96.npz')
    w=np.load('variance-evidence/variance-ref96.npz')
    x=np.ascontiguousarray(z['x'],dtype=np.int8)
    np.testing.assert_array_equal(w['x'],x)
    rng=np.random.default_rng(73512)
    checks={}
    for path,ref in [('state96.dat',z),('variance96.dat',w)]:
        assert lib.qmbl_init(path.encode())==0
        def run(rows):
            rows=np.ascontiguousarray(rows,dtype=np.int8)
            a=np.empty(len(rows))
            b=np.empty(len(rows))
            lib.logpsi(rows.ctypes.data,*rows.shape,a.ctypes.data,b.ctypes.data)
            return a+1j*b
        base=run(x)
        assert np.isfinite(base).all()
        phase=np.max(np.abs(np.angle(np.exp(1j*(base.imag-ref['logpsi'].imag)))))
        err=np.max(np.abs(base.real-ref['logpsi'].real))
        assert phase<1e-8 and err<1e-8
        for n in [1,31,32,97]:
            p=rng.permutation(len(x))
            out=np.concatenate([run(x[p[j:j+n]]) for j in range(0,len(p),n)])
            np.testing.assert_array_equal(out,base[p])
        checks[path]=dict(sha256=hashlib.sha256(Path(path).read_bytes()).hexdigest(),
                          sites=x.shape[1],rows=len(x),max_phase_error=float(phase),
                          max_logabs_error=float(err),identical_after_permuting=[1,31,32,97])
    print(json.dumps(checks,indent=2))

if __name__=='__main__':
    verify()
