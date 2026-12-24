import sys, subprocess, numpy as np, jax
jax.config.update("jax_enable_x64", True)
rs, d, txt = sys.argv[1], sys.argv[2], sys.argv[3]; sys.path.insert(0, d); import state
z = np.load(d + '/configs.npz'); q = dict(np.load(d + '/params.npz'))
f = state.build(dict(model="HEG3D", lattice="sc", params=dict(N=19, N_up=19, N_dn=0, rs=float(rs))))
s, l = map(np.array, f(q, z['x']))
def eng(x_units_rs):
    o = subprocess.run(['engine/value', 'sc', '19', '0', rs, '47', '47', '10', '10', '6', '0', txt], input="\n".join(" ".join("%.17g" % a for a in r) for r in x_units_rs), capture_output=True, text=True).stdout.split()
    return np.array(o, float).reshape(-1, 4)
o = eng(z['x'] / float(rs)); dd = l - o[:, 0]
print('rs', rs, 'jax range', l.min().round(3), l.max().round(3), 'engine range', o[:, 0].min().round(3), o[:, 0].max().round(3))
print('  diff - median(diff): median abs %.2e max %.2e' % (np.median(np.abs(dd - np.median(dd))), np.abs(dd - np.median(dd)).max()), 'median diff %.4f' % np.median(dd), 'std diff %.4f' % dd.std())
# check.py style: positions drawn in rs units (times 1.7), jax gets x*rs
L = (4 * np.pi * 19 / 3) ** (1 / 3); xr = np.random.default_rng(1).random((32, 57)) * L * 1.7
s2, l2 = map(np.array, f(q, xr * float(rs))); o2 = eng(xr); d2 = l2 - o2[:, 0]
print('  check-style: median abs dev %.2e, max %.2e, median diff %.4f' % (np.median(np.abs(d2 - np.median(d2))), np.abs(d2 - np.median(d2)).max(), np.median(d2)))
