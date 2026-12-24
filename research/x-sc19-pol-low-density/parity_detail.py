import sys, subprocess, numpy as np, jax
jax.config.update("jax_enable_x64", True)
rs, d, txt = sys.argv[1], sys.argv[2], sys.argv[3]; sys.path.insert(0, d); import state
z = np.load(d + '/configs.npz'); q = dict(np.load(d + '/params.npz'))
s, l = map(np.array, state.build(dict(model="HEG3D", lattice="sc", params=dict(N=19, N_up=19, N_dn=0, rs=float(rs))))(q, z['x']))
o = subprocess.run(['engine/value', 'sc', '19', '0', rs, '47', '47', '10', '10', '6', '0', txt], input="\n".join(" ".join("%.17g" % a for a in r / float(rs)) for r in z['x']), capture_output=True, text=True).stdout.split()
o = np.array(o, float).reshape(-1, 4)
dd = np.abs(l - o[:, 0]); order = np.argsort(dd)
print('rs', rs, 'n', len(dd), 'median |diff| %.2e' % np.median(dd), 'n within 1e-9: %d' % (dd < 1e-9).sum(), 'n > 1e-3: %d' % (dd > 1e-3).sum())
print('  largest diffs', np.round(dd[order][-4:], 3), ' sign flips among them', [int(s[i] * o[i, 1]) for i in order[-4:]])
