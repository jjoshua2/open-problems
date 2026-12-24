import sys, subprocess, numpy as np, jax
jax.config.update("jax_enable_x64", True)
rs, d, txt = sys.argv[1], sys.argv[2], sys.argv[3]; sys.path.insert(0, d); import state
q = dict(np.load(d + '/params.npz'))
f = state.build(dict(model="HEG3D", lattice="sc", params=dict(N=19, N_up=19, N_dn=0, rs=float(rs))))
def eng(xu):
    o = subprocess.run(['engine/value', 'sc', '19', '0', rs, '47', '47', '10', '10', '6', '0', txt], input="\n".join(" ".join("%.17g" % a for a in r) for r in xu), capture_output=True, text=True).stdout.split()
    return np.array(o, float).reshape(-1, 4)
L = (4 * np.pi * 19 / 3) ** (1 / 3)
for name, xu in (("uniform box, rs units", np.random.default_rng(5).random((64, 57)) * L / float(rs)), ("uniform box, bohr units", np.random.default_rng(5).random((64, 57)) * L)):
    o = eng(xu)
    for fac, lab in ((float(rs), 'jax input = x*rs'), (1.0, 'jax input = x')):
        s, l = map(np.array, f(q, xu * fac)); dd = l - o[:, 0]; dd = dd - np.median(dd)
        print('rs', rs, name, lab, 'median abs dev %.2e max %.2e' % (np.median(np.abs(dd)), np.abs(dd).max()))
