import sys
d = sys.argv[1]; p = d + '/state_ext_nbf.py'; s = open(p).read()
old = '        J = J + 0.5 * params["w"][0] * jnp.sum(F * F)\n'
new = '''        # Codex smooth cap (HEG2D-hierarchy/state_capped.py, af21281): W_i = 0.5 w |F_i|^2 capped above 4, bound 8
        Wi = 0.5 * params["w"][0] * jnp.sum(F * F, axis=1)
        tail = jnp.maximum(Wi - 4., 0.)
        J = J + jnp.sum(Wi - tail + tail / jnp.sqrt(1. + (tail / 4.) ** 2))
'''
assert s.count(old) == 1, s.count(old)
open(p, 'w').write(s.replace(old, new)); print('patched', p)
