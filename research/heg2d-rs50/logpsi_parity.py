# SPDX-License-Identifier: Apache-2.0
"""Generate CPU reference configs and check JAX parity using QMBL's logpsi-check criterion.
The full official CLI can use the exported configs.npz; this local test does not import the verifier.
"""
import argparse,json
import evaluate as e
import state_extended as state
import jax
jax.config.update('jax_enable_x64',True)
import jax.numpy as jnp
import numpy as np
ap=argparse.ArgumentParser();ap.add_argument('--state',default='final_state.npz');ap.add_argument('--sample-file',default='finalscore.npz');ap.add_argument('--out',default='configs.npz');args=ap.parse_args()
with np.load(args.state,allow_pickle=False) as z: params={k:z[k] for k in z.files}
with np.load(args.sample_file,allow_pickle=False) as z: x=z['ends'][:24].copy()
ref=[]
for a in x:
 s,l=e.logpsi(a,params['uc'],params['ec'],params['p']);ref.append(l+1j*np.pi*(s<0))
ref=np.asarray(ref);xx=x.reshape(len(x),-1)*e.L
np.savez(args.out,x=xx,logpsi=ref)
fn=state.build({'model':'HEG2D','lattice':'square','params':{'N_up':13,'N_dn':13,'rs':50,'twist':'Gamma'}})
s,l=fn({k:jnp.asarray(v) for k,v in params.items()},jnp.asarray(xx))
lp=np.asarray(l.astype(jnp.complex128)+jnp.log(s.astype(jnp.complex128)))
dre=float(np.max(np.abs(np.real(lp)-np.real(ref))))
dph=float(np.max(np.abs(np.angle(np.exp(1j*(np.imag(lp)-np.imag(ref)))))))
print(json.dumps({'n':len(ref),'max_abs_dlog_abs':dre,'max_abs_dphase':dph,'pass':dre<1e-6 and dph<1e-6,'framework':'jax','execution':'local equivalent of QMBL logpsi-check, not the official CLI'},indent=2))
