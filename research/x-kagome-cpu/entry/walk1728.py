import ctypes, numpy as np, jax
jax.config.update('jax_enable_x64', True)
import jax.numpy as jnp, state
out='kagome-24x24_1728_P'
z=np.load('../bounded/long_L24_lan_t0.2_seed11.npz')
xs=z['xs'].reshape(-1,1728)
D=ctypes.CDLL('./libfast.so'); D.qmbl_init((out+'/state.bin').encode())
S=ctypes.CDLL('./libstate.so'); S.qmbl_init((out+'/state.bin').encode())
P=lambda a: a.ctypes.data_as(ctypes.c_void_p)
def ev(L, y):
    re, im=np.empty(1), np.empty(1)
    L.logpsi(P(np.ascontiguousarray(y, np.int8)), 1, 1728, P(re), P(im))
    return re[0]
X=[np.array(xs[0], np.int8)]; rr=np.random.default_rng(1)
for _ in range(80):
    y=X[-1].copy(); u=rr.choice(np.nonzero(y>0)[0]); d=rr.choice(np.nonzero(y<0)[0]); y[u],y[d]=y[d],y[u]; X.append(y)
A=np.array(X)
fast=[ev(D,y) for y in A]
fresh=[ev(S,y) for y in A]
p=dict(np.load(out+'/state.npz'))
pp={k: jnp.asarray(v) for k,v in p.items()}
lj=np.asarray(state.build({'n_sites':1728})(pp, jnp.asarray(A))).real
ef=np.abs(np.array(fast)-lj); es=np.abs(np.array(fresh)-lj)
print('fast vs jax max', ef.max(), 'median', np.median(ef))
print('state vs jax max', es.max(), 'median', np.median(es))
idx=np.argsort(-ef)[:5]
print('worst steps', idx, ef[idx])
