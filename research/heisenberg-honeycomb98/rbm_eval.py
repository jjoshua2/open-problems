import sys, json, numpy as np, time
sys.path.insert(0, '/workspace/hubbard/honeycomb')
sys.path.insert(0, '/workspace/x_dense_3d_14_38/verifier1143')
import jax, flax, netket as nk
from hc_model import build_model
from qrec_verify import hamiltonians as HH
inst=json.load(open('/workspace/x_dense_3d_14_38/verifier1143/instances/Heisenberg/honeycomb-7x7_98_P.json'))
sys_m=HH.build(inst)
model=build_model()
vs=nk.vqs.MCState(nk.sampler.MetropolisExchange(sys_m.hilbert, graph=sys_m.graph, n_chains=64, d_max=1), model, n_samples=64, seed=1)
vs.variables=flax.serialization.from_bytes(vs.variables, open('/workspace/hubbard/honeycomb/hc_heis.msgpack','rb').read())
print('params', vs.n_parameters)
t0=time.time()
vs.sample()
E=vs.expect(sys_m.hamiltonian)
print('expect', E, 'per site SS', float(E.mean.real)/(4*98), 'sec', time.time()-t0)
