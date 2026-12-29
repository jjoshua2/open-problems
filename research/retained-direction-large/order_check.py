"""Check the C adapter's order and batch independence before trying duplicate elimination."""
import numpy as np
import ctypes, json, hashlib
from pathlib import Path
def check(n):
    root=Path(f'candidate{n}')
    cfg=np.load(root/'configs.npz')
    x=cfg['x']
    lib=ctypes.CDLL(str((root/'host.so').resolve()))
    assert lib.qmbl_init(str(root/'state.dat').encode())==0
    lib.logpsi.argtypes=[ctypes.c_void_p,ctypes.c_int,ctypes.c_int,ctypes.c_void_p,ctypes.c_void_p]
    lib.logpsi.restype=None
    def evaluate(idx):
        a=np.ascontiguousarray(x[idx],np.int8)
        re=np.empty(len(a))
        im=np.empty_like(re)
        lib.logpsi(a.ctypes.data,len(a),n,re.ctypes.data,im.ctypes.data)
        assert np.isfinite(re+im).all()
        return re+1j*im
    y=evaluate(np.arange(len(x)))
    rng=np.random.default_rng(190076+n)
    idx=np.repeat(rng.permutation(len(x)),rng.integers(1,5,len(x)))
    # Include single-row and sub-thread-threshold lengths plus larger chunks.
    sizes=[1,2,23,31,32,33,97,512,8192]
    out=[]
    pos=0
    while pos<len(idx):
        block=idx[pos:pos+sizes[len(out)%len(sizes)]]
        out.append(evaluate(block))
        pos+=len(block)
    z=np.concatenate(out)
    np.testing.assert_array_equal(z,y[idx])
    keep=np.r_[True,(x[idx[1:]]!=x[idx[:-1]]).any(1)]
    restored=evaluate(idx[keep])[keep.cumsum()-1]
    np.testing.assert_array_equal(z,restored)
    return dict(n=n,configs=len(x),permuted_repeats=len(idx),unique_consecutive=int(keep.sum()),max_abs_change=float(max(abs(z-restored))),
                max_relative_to_jax=float(max(abs(np.expm1(y-cfg['logpsi'])))),state_sha256=hashlib.sha256((root/'state.dat').read_bytes()).hexdigest())
if __name__=='__main__':
    result=[check(n) for n in (64,96)]
    print(result)
    Path('order_check.json').write_text(json.dumps(result,indent=2)+'\n')
