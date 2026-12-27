import ctypes, json, os, shutil, resource, numpy as np, pair
import jax; jax.config.update('jax_enable_x64', True)
import jax.numpy as jnp, state
out='kagome-28x28_2352_P'
os.makedirs(out, exist_ok=True)
c=pair.dirac(28,28)
sc=json.load(open('../bounded/scan28_s11.json'))
t=0.2; m=sc['m']; q=1e-8
b=np.stack([c.bi, c.bj], 1).astype(np.int64)
p=dict(f=c.f, bonds=b, t=np.array(t), m=np.array(m), q=np.array(q))
np.savez(out+'/state.npz', **p)
np.concatenate([[c.N, len(b), t, m, q], c.f.ravel(), b.ravel()]).astype(np.float64).tofile(out+'/state.bin')
shutil.copy('kagome-24x24_1728_P/state.py', out+'/state.py')
shutil.copy('libfast.so', out+'/libfast.so')
z=np.load('../bounded/long_L28_lan_t0.2_seed11.npz')
xs=z['xs'].reshape(-1, c.N)
x=xs[::max(1,len(xs)//8)][:8].astype(np.int8)
fn=state.build({'n_sites': c.N})
pp={k: jnp.asarray(v) for k,v in p.items()}
l=[]
for i in range(len(x)):
    l.append(np.asarray(fn(pp, jnp.asarray(x[i:i+1])))[0])
l=np.array(l)
np.savez(out+'/configs.npz', x=x, logpsi=l)
P=lambda a: a.ctypes.data_as(ctypes.c_void_p)
D=ctypes.CDLL('./libfast.so'); print('init', D.qmbl_init((out+'/state.bin').encode()), flush=True)
maxd=0; maxs=0
for i in range(len(x)):
    re, im=np.empty(1), np.empty(1)
    D.logpsi(P(np.ascontiguousarray(x[i:i+1])), 1, c.N, P(re), P(im))
    maxd=max(maxd, abs(re[0]-l[i].real))
    maxs=max(maxs, abs(np.exp(1j*im[0])-np.exp(1j*l[i].imag)))
print('single max dlog', maxd, 'sign', maxs, flush=True)
print('rss_kb', resource.getrusage(resource.RUSAGE_SELF).ru_maxrss, flush=True)
print('t', t, 'm', m, 'q', q, 'N', c.N, 'nb', len(b), flush=True)
