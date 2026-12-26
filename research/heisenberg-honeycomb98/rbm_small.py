import sys, json, numpy as np, time, resource
sys.path.insert(0, '/workspace/hubbard/honeycomb')
sys.path.insert(0, '/workspace/x_dense_3d_14_38/verifier1143')
import jax, jax.numpy as jnp, flax, netket as nk
from hc_model import build_model
from qrec_verify import hamiltonians as HH
inst=json.load(open('/workspace/x_dense_3d_14_38/verifier1143/instances/Heisenberg/honeycomb-7x7_98_P.json'))
sysm=HH.build(inst)
model=build_model()
vs=nk.vqs.MCState(nk.sampler.MetropolisExchange(sysm.hilbert, graph=sysm.graph, n_chains=16, d_max=1), model, n_samples=512, n_discard_per_chain=16, seed=2)
vs.variables=flax.serialization.from_bytes(vs.variables, open('/workspace/hubbard/honeycomb/hc_heis.msgpack','rb').read())
H=sysm.hamiltonian
X=np.asarray(vs.samples).reshape(-1,98).astype(np.int8)

def lp(Z):
    out=[]
    for i in range(0,len(Z),32):
        out.append(np.asarray(model.apply(vs.variables, jnp.asarray(Z[i:i+32]))))
    return np.concatenate(out)

def elR(X):
    xp, mels=H.get_conn_padded(X)
    xp=np.asarray(xp); mels=np.asarray(mels)
    n,nc,N=xp.shape
    lp0=lp(X)
    lpc=lp(xp.reshape(-1,N)).reshape(n,nc)
    ratio=np.exp(lpc-lp0[:,None])
    el=np.sum(mels*ratio,axis=1)
    same=np.all(xp==X[:,None,:],axis=2)
    R=np.sum(np.where(same,0.0,np.abs(mels*ratio)**2),axis=1)
    return el.real, R.real, xp, mels, lp0, ratio, same

t0=time.time()
els=[]; Rs=[]
for i in range(0,len(X),16):
    el,R,*_=elR(X[i:i+16]); els.append(el); Rs.append(R)
el=np.concatenate(els); R=np.concatenate(Rs)
print(f'host n={len(el)} Pauli {el.mean():.5f} +- {el.std(ddof=1)/np.sqrt(len(el)):.5f} per site SS {el.mean()/392:.7f} Rmed {np.median(R):.3f} {time.time()-t0:.1f}s rssMB {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024:.0f}', flush=True)
m0=el.mean(); q=1.5*float(np.median(R))

def F(e,r,t):
    u=e-m0; a=1/(1+(r/q)**2)
    return np.exp(-t*a*u)*(1-t*(1-a)*u)

sub=X[:4]
for t in (0.06,0.10,0.15,0.22):
    vals=[]
    for x in sub:
        e,r,xp,mels,lp0,ratio,same=elR(x[None])
        n,nc,N=xp.shape
        flat=xp.reshape(-1,N)
        e2=[]; r2=[]
        for i in range(0,len(flat),8):
            ee,rr,*_=elR(flat[i:i+8]); e2.append(ee); r2.append(rr)
        e2=np.concatenate(e2).reshape(n,nc); r2=np.concatenate(r2).reshape(n,nc)
        F0=F(e,r,t); F2=F(e2,r2,t)
        contrib=mels*ratio*(F2/F0[:,None])
        Ed=np.sum(np.where(same,mels,0),axis=1)
        Eoff=np.sum(np.where(same,0,contrib),axis=1)
        vals.append(float((Ed+Eoff).real[0]))
    vals=np.array(vals)
    print(f'host-sample dressed t={t:.2f} n={len(vals)} Pauli {vals.mean():.4f} +- {vals.std(ddof=1)/np.sqrt(len(vals)):.4f}', flush=True)
print('rssMB', resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024, 'time', time.time()-t0, flush=True)
