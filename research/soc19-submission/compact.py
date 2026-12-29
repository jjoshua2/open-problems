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
    g.attrs['producer'] = 'Grouped TeNPy warm start chi960, 15 fraction bits in complex64'
    g.create_dataset('site_order', data=f['site_order'][:])
    t = g.create_group('tensors')
    for i in range(60):
        a = np.ascontiguousarray(f['tensors'][str(i)][:], dtype=np.complex64)
        # Round both components to nearest with 15 explicit fraction bits.
        u = a.view(np.uint32)
        u[:] = (u + 127 + ((u >> 8) & 1)) & np.uint32(0xffffff00)
        a.real[a.real == 0] = 0.0
        a.imag[a.imag == 0] = 0.0
        d = t.create_dataset(str(i), data=a, chunks=(min(a.shape[0], 128),1,a.shape[2]),
                             compression='gzip', compression_opts=4, shuffle=True)
        assert np.array_equal(d[:], a)
        if i%10 == 9:
            print(i, dest.stat().st_size, flush=True)
print(dest.stat().st_size, hashlib.sha256(dest.read_bytes()).hexdigest())
# Attach the independently contracted total after the conversion.
with h5py.File(dest,'r+') as f:
    f.attrs['energy'] = -219.7669110430254
print('final', dest.stat().st_size, hashlib.sha256(dest.read_bytes()).hexdigest())
