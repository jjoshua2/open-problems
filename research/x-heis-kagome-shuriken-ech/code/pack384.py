import ctypes, os, sys, resource, numpy as np
sys.path.insert(0, '/workspace/x_heis_kse/work/research/x-heis-kagome-shuriken-ech/prior/second')
import pair, hosts
import jax; jax.config.update('jax_enable_x64', True)
import jax.numpy as jnp
out = 'shuriken_384_P'
sys.path.insert(0, out)
import state
c, x0, _ = hosts.load('/workspace/x_heis_kse/work/research/x-heis-kagome-shuriken-ech/prior/data/shuriken_8x8_from216.npz')
t = 0.2; m = -167.6493149244315; q = 1e-8
b = np.stack([c.bi, c.bj], 1).astype(np.int64)
p = dict(f=c.f, bonds=b, t=np.array(t), m=np.array(m), q=np.array(q))
np.savez(out + '/state.npz', **p)
np.concatenate([[c.N, len(b), t, m, q], c.f.ravel(), b.ravel()]).astype(np.float64).tofile(out + '/state.bin')
z = np.load('/workspace/x_heis_kse/runs/s384_lan_t0.2_seed11_n1920.npz')
xs = z['xs'].reshape(-1, c.N)
x = xs[np.linspace(0, len(xs) - 1, 16).astype(int)].astype(np.int8)
pp = {k: jnp.asarray(v) for k, v in p.items()}
fn = state.build({'n_sites': c.N})
l = np.concatenate([np.asarray(fn(pp, jnp.asarray(x[i:i+1]))) for i in range(len(x))])
np.savez(out + '/configs.npz', x=x, logpsi=l)
P = lambda a: a.ctypes.data_as(ctypes.c_void_p)
D = ctypes.CDLL('./shuriken_384_P/libfast.so'); print('init', D.qmbl_init((out + '/state.bin').encode()))
re, im = np.empty(len(x)), np.empty(len(x))
D.logpsi(P(np.ascontiguousarray(x)), len(x), c.N, P(re), P(im))
print('batch max dlog', abs(re - l.real).max(), 'phase', abs(np.exp(1j*im) - np.exp(1j*l.imag)).max())
S = ctypes.CDLL('./libstate.so'); S.qmbl_init((out + '/state.bin').encode())
re3, im3 = np.empty(len(x)), np.empty(len(x))
S.logpsi(P(np.ascontiguousarray(x)), len(x), c.N, P(re3), P(im3))
print('fresh max dlog', abs(re3 - l.real).max())
X = [np.array(xs[-1], np.int8)]; rr = np.random.default_rng(1)
for _ in range(80):
    y = X[-1].copy(); u = rr.choice(np.nonzero(y > 0)[0]); d = rr.choice(np.nonzero(y < 0)[0]); y[u], y[d] = y[d], y[u]; X.append(y)
A = np.array(X); re2, im2 = np.empty(1), np.empty(1); a = []; sg = []
for y in A:
    D.logpsi(P(y), 1, c.N, P(re2), P(im2)); a.append(re2[0]); sg.append(im2[0])
lj = np.concatenate([np.asarray(fn(pp, jnp.asarray(A[i:i+1]))) for i in range(len(A))])
e = abs(np.array(a) - lj.real)
print('walk', len(A), 'median', np.median(e), 'max', e.max(), 'phase diffs', int((abs(np.exp(1j*np.array(sg)) - np.exp(1j*lj.imag)) > 1e-6).sum()))
print('peak MB', resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024)
