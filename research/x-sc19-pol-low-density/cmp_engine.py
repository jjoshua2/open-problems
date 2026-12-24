import sys, subprocess, numpy as np, jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
rs, d = sys.argv[1], sys.argv[2]; sys.path.insert(0, d); import state
z = np.load(d + '/configs.npz'); q = dict(np.load(d + '/params.npz'))
f = state.build(dict(model="HEG3D", lattice="sc", params=dict(N=19, N_up=19, N_dn=0, rs=float(rs))))
s, l = map(np.array, f(q, z['x']))
o = subprocess.run(['engine/value', 'sc', '19', '0', rs, '47', '47', '10', '10', '6', '0', sys.argv[3]], input="\n".join(" ".join("%.17g" % a for a in r / float(rs)) for r in z['x']), capture_output=True, text=True).stdout.split()
o = np.array(o, float).reshape(-1, 4)
dd = l - o[:, 0]; print('jax-engine diff: median %.2e max %.2e' % (np.median(np.abs(dd - np.median(dd))), np.abs(dd - np.median(dd)).max()))
for i in np.argsort(-np.abs(dd - np.median(dd)))[:5]: print(i, l[i], o[i, 0], s[i], o[i, 1], 'P', o[i, 3])
print('ref stored vs engine max', np.abs(np.real(z['logpsi']) - o[:, 0]).max())
