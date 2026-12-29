import time, numpy as np
from qrec_verify.external import _c_host
for n,name in [(64,'pyrochlore-2x2x4_64'),(96,'shuriken_96')]:
    f,*_=_c_host('host.so',f'{n}/state.dat')
    for s in ['70219','80341']:
        z=np.load(f'../checks/c-{name}-{s}.npz')
        x=np.ascontiguousarray(z['x'],np.int8)
        log=f(x)
        print(n,s,'max error',abs(log-z['logpsi']).max(),flush=True)
        assert np.isfinite(log).all() and abs(log-z['logpsi']).max()<1e-6
        np.testing.assert_array_equal(log,f(x[::-1].copy())[::-1])
    rng=np.random.default_rng(44221)
    x=np.where(rng.normal(size=(4096,n)).argsort(axis=1)<n//2,1,-1).astype(np.int8)
    ts=time.perf_counter()
    for _ in range(16):
        y=f(x)
    print(n,65536/(time.perf_counter()-ts),'configs/s, random log range',y.real.min(),y.real.max(),flush=True)
    assert np.isfinite(y).all()
