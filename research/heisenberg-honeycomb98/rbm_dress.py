import sys, json, numpy as np, time, os
sys.path.insert(0, '/workspace/hubbard/honeycomb')
sys.path.insert(0, '/workspace/x_dense_3d_14_38/verifier1143')
import jax, jax.numpy as jnp, flax, netket as nk
from hc_model import build_model
from qrec_verify import hamiltonians as HH
inst=json.load(open('/workspace/x_dense_3d_14_38/verifier1143/instances/Heisenberg/honeycomb-7x7_98_P.json'))
sysm=HH.build(inst)
model=build_model()
vs=nk.vqs.MCState(nk.sampler.MetropolisExchange(sysm.hilbert, graph=sysm.graph, n_chains=32, d_max=1), model, n_samples=256, n_discard_per_chain=8, seed=int(os.environ.get('SEED','1')))
vs.variables=flax.serialization.from_bytes(vs.variables, open('/workspace/hubbard/honeycomb/hc_heis.msgpack','rb').read())
H=sysm.hamiltonian
seed=int(os.environ.get('SEED','1'))
# sample host
samps=np.asarray(vs.samples).reshape(-1, 98)
print('samples', samps.shape, flush=True)

def logpsi_batch(X):
    X=np.asarray(X)
    out=[]
    for i in range(0, len(X), 64):
        out.append(np.asarray(model.apply(vs.variables, jnp.asarray(X[i:i+64]))))
    return np.concatenate(out)

def host_el_R(X):
    X=np.asarray(X, np.int8)
    xp, mels = H.get_conn_padded(X)
    xp=np.asarray(xp); mels=np.asarray(mels)
    lp0=logpsi_batch(X)
    n, nc, N = xp.shape
    lp=logpsi_batch(xp.reshape(-1, N)).reshape(n, nc)
    ratio=np.exp(lp-lp0[:,None])
    # local energy Pauli
    el=np.sum(mels*ratio, axis=1)
    # R = sum over off-diagonal connected of |H_xx' psi'/psi|^2
    off=(np.abs(mels)>0) & (np.arange(nc)[None,:]>0)
    # diagonal is index 0 typically; exclude same configuration
    same=np.all(xp==X[:,None,:], axis=2)
    R=np.sum(np.where(same, 0.0, np.abs(mels*ratio)**2), axis=1)
    return el, R, xp, mels, lp0

t0=time.time()
el, R, xp, mels, lp0 = host_el_R(samps)
# convert? keep Pauli
m=el.real.mean(); se=el.real.std(ddof=1)/np.sqrt(len(el))
print(f'host Pauli {m:.6f} +- {se:.6f} per site SS {m/392:.8f}  R median {np.median(R):.4f}  {time.time()-t0:.1f}s', flush=True)

# reweighted forecast of dressed energy is biased; compute dressed local energy on host configs
m0=m; q=1.5*float(np.median(R))

def F_from(el, R, t):
    u=el-m0
    a=1.0/(1.0+(R/q)**2)
    return np.exp(-t*a*u)*(1.0 - t*(1.0-a)*u)

def dressed_on(X, t):
    el, R, xp, mels, lp0 = host_el_R(X)
    F0=F_from(el, R, t)
    n, nc, N = xp.shape
    # local energy of neighbors
    flat=xp.reshape(-1, N)
    el2, R2, *_ = host_el_R(flat)
    el2=el2.reshape(n, nc); R2=R2.reshape(n, nc)
    F2=F_from(el2, R2, t)
    lp=logpsi_batch(flat).reshape(n, nc)
    ratio=np.exp(lp-lp0[:,None])
    same=np.all(xp==X[:,None,:], axis=2)
    contrib=mels*ratio*(F2/F0[:,None])
    Ed=np.sum(np.where(same, mels, 0.0), axis=1)
    Eoff=np.sum(np.where(same, 0.0, contrib), axis=1)
    return (Ed+Eoff).real

sub=samps[:8]
for t in (0.08, 0.12, 0.16, 0.22, 0.30):
    d=dressed_on(sub, t)
    print(f'host-sample dressed t={t:.2f}: Pauli {d.mean():.5f} +- {d.std(ddof=1)/np.sqrt(len(d)):.5f} per site {d.mean()/392:.7f}', flush=True)
print('time', time.time()-t0, flush=True)
np.savez('runs/rbm_host.npz', el=el.real, R=R.real, m0=m0, q=q, samps=samps)
