import sys, subprocess, numpy as np, jax
jax.config.update("jax_enable_x64", True)
rs, d, txt = sys.argv[1], sys.argv[2], sys.argv[3]; sys.path.insert(0, d); import state
z = np.load(d + '/configs.npz'); q = dict(np.load(d + '/params.npz'))
f = state.build(dict(model="HEG3D", lattice="sc", params=dict(N=19, N_up=19, N_dn=0, rs=float(rs))))
s, l = map(np.array, f(q, z['x']))
for div, lab in ((float(rs), 'engine input x/rs (as package_configs.py)'), (1.0, 'engine input x (bohr)')):
    o = subprocess.run(['engine/value', 'sc', '19', '0', rs, '47', '47', '10', '10', '6', '0', txt], input="\n".join(" ".join("%.17g" % a for a in r / div) for r in z['x']), capture_output=True, text=True).stdout.split()
    o = np.array(o, float).reshape(-1, 4); dd = l - o[:, 0]; dd = dd - np.median(dd)
    print('rs', rs, lab, 'median abs dev %.2e max %.2e' % (np.median(np.abs(dd)), np.abs(dd).max()))
