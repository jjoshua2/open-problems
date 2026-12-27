import ctypes, json, os, shutil, numpy as np, pair
import jax; jax.config.update('jax_enable_x64', True)
import jax.numpy as jnp, state
out='kagome-18x18_972_P'
os.makedirs(out, exist_ok=True)
c=pair.dirac(18,18)
sc=json.load(open('../bounded/scan18_s11.json'))
t=0.2; m=sc['m']; q=1e-8
b=np.stack([c.bi, c.bj], 1).astype(np.int64)
p=dict(f=c.f, bonds=b, t=np.array(t), m=np.array(m), q=np.array(q))
np.savez(out+'/state.npz', **p)
np.concatenate([[c.N, len(b), t, m, q], c.f.ravel(), b.ravel()]).astype(np.float64).tofile(out+'/state.bin')
shutil.copy('kagome-24x24_1728_P/state.py', out+'/state.py')
shutil.copy('libfast.so', out+'/libfast.so')
z=np.load('../bounded/long_L18_lan_t0.2_seed11.npz')
xs=z['xs'].reshape(-1, c.N)
x=xs[::max(1,len(xs)//16)][:16].astype(np.int8)
pp={k: jnp.asarray(v) for k,v in p.items()}
l=np.asarray(state.build({'n_sites': c.N})(pp, jnp.asarray(x)))
np.savez(out+'/configs.npz', x=x, logpsi=l)
P=lambda a: a.ctypes.data_as(ctypes.c_void_p)
D=ctypes.CDLL('./libfast.so'); print('init', D.qmbl_init((out+'/state.bin').encode()))
re, im=np.empty(len(x)), np.empty(len(x))
D.logpsi(P(np.ascontiguousarray(x)), len(x), c.N, P(re), P(im))
print('batch max dlog', abs(re-l.real).max(), 'sign', abs(np.exp(1j*im)-np.exp(1j*l.imag)).max())
S=ctypes.CDLL('./libstate.so'); S.qmbl_init((out+'/state.bin').encode())
re3, im3=np.empty(len(x)), np.empty(len(x))
S.logpsi(P(np.ascontiguousarray(x)), len(x), c.N, P(re3), P(im3))
print('fresh max dlog', abs(re3-l.real).max())
X=[np.array(xs[0], np.int8)]; rr=np.random.default_rng(1)
for _ in range(80):
    y=X[-1].copy(); u=rr.choice(np.nonzero(y>0)[0]); d=rr.choice(np.nonzero(y<0)[0]); y[u],y[d]=y[d],y[u]; X.append(y)
A=np.array(X); re2, im2=np.empty(1), np.empty(1); a=[]
for y in A:
    D.logpsi(P(y), 1, c.N, P(re2), P(im2)); a.append(re2[0])
lj=np.asarray(state.build({'n_sites': c.N})(pp, jnp.asarray(A))).real
e=abs(np.array(a)-lj)
print('walk', len(A), 'median', np.median(e), 'max', e.max())
print('t', t, 'm', m, 'q', q, 'N', c.N, 'nb', len(b))
