import sys, subprocess, numpy as np, jax
jax.config.update("jax_enable_x64", True)
rs, d, txt = sys.argv[1], sys.argv[2], sys.argv[3]; sys.path.insert(0, d); import state
z = np.load(d + '/configs.npz'); q = dict(np.load(d + '/params.npz'))
s, l = map(np.array, state.build(dict(model="HEG3D", lattice="sc", params=dict(N=27, N_up=27, N_dn=0, rs=float(rs))))(q, z['x']))
o = subprocess.run(['engine/value', 'sc', '27', '0', rs, '59', '59', '12', '12', '7', '0', txt], input="\n".join(" ".join("%.17g" % a for a in r / float(rs)) for r in z['x']), capture_output=True, text=True).stdout.split()
o = np.array(o, float).reshape(-1, 4)
dd = l - o[:, 0]; dd = dd - np.median(dd)
for i in np.argsort(-np.abs(dd)): print(i, 'jax %.6f eng %.6f diff %.2e sign jax %d eng %d P %.3e' % (l[i], o[i, 0], dd[i], s[i], o[i, 1], o[i, 3]))
