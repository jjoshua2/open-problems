import sys, json, numpy as np, time, jax; jax.config.update('jax_enable_x64', True)
import flax; from eng import Eng; import hdz_mps as H
inst, st, par, src = sys.argv[1:5]
I=json.load(open(inst)); E=Eng(st); v=flax.serialization.msgpack_restore(open(par,'rb').read()); n=E.n; r=np.random.default_rng(1); ne=E.N//2
x=np.load('x.npy')[:16]

la,sg,e=E.run(x)
m=H.build_model(I); y=np.asarray(m.apply(v,x)); print('log psi', abs(y.real-la).max(), abs(np.cos(y.imag)-sg).max())
f=jax.jit(lambda v,x: H.make_kernel(m,I)(v,x)); f(v,x); t=time.time(); g=np.asarray(f(v,x)); print('E', g[:4], e[:4], 'largest difference', abs(g-e).max(), 'relative', (abs(g-e)/abs(e)).max(), f'{(time.time()-t)/len(x):.3f} s/sample')
