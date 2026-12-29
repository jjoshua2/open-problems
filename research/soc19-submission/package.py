"""Convert the frozen SOC 19 export to a compact research control."""
import h5py
import hashlib
from pathlib import Path
import numpy as np
import sys

source, dest = map(Path, sys.argv[1:])
assert hashlib.sha256(source.read_bytes()).hexdigest() == '1fa6cd79f870eda19f66af4c3535f619f52b7b397dfb20dd7f7c2602ab8481f5'
with h5py.File(source) as f, h5py.File(dest, 'x') as g:
    for k, v in f.attrs.items():
        if k not in ('energy', 'producer'):
            g.attrs[k] = v
    g.attrs['producer'] = 'Grouped TeNPy warm start chi960, rounded to complex64'
    g.create_dataset('site_order', data=f['site_order'][:])
    t = g.create_group('tensors')
    for i in range(60):
        a = f['tensors'][str(i)][:].astype(np.complex64)
        a.real[a.real == 0] = 0.0
        a.imag[a.imag == 0] = 0.0
        d = t.create_dataset(str(i), data=a, chunks=(min(a.shape[0], 128),1,a.shape[2]),
                             compression='gzip', compression_opts=6, shuffle=True)
        assert np.array_equal(d[:], a)
        if i%10 == 9:
            print(i, dest.stat().st_size, flush=True)
print(dest.stat().st_size, hashlib.sha256(dest.read_bytes()).hexdigest())
# Independent direct contraction of the compact tensors at 4ec3ca2, before attaching this attribute.
with h5py.File(dest, 'r+') as f:
    f.attrs['energy'] = -219.7669110431881
print('final', dest.stat().st_size, hashlib.sha256(dest.read_bytes()).hexdigest())
