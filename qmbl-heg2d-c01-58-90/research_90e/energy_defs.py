import numpy as np, jax.numpy as jnp
import outer

def setup(n):
    src = 74 if n == 58 else 114
    ck = outer._ckpt(); z = ck['square'][f'alt{src}_30']; rec = outer.crowd_record(src); res = ck['residual_S74']
    p_res = np.array(res['coeff'][:30] + [n * res['offsetPerParticle']]); c_g = res['coeff'][30]
    p_o = np.asarray(rec['coeff'] + [rec['offset']]); W = np.asarray(rec['W']); crowd = np.asarray(rec['crowd']); wlow = np.asarray(rec['charge'])
    feats = outer.outer_features(n, rec)
    pf = jnp.asarray(outer.frozen(n))
    
    def lay_res(x): return outer.asinh_(outer.log_patch31(x, jnp.asarray(p_res)) + c_g * outer.gaussian_feature(x))
    def lay_patch(x): return outer.log_patch23(x, jnp.asarray(z['patch']))
    def lay_resid(x): return outer.gate(outer.log_patch31(x, jnp.asarray(z['residual'])), 2.0, 2)
    def lay_outer(x, cw=None):
        cw = crowd if cw is None else cw
        f = feats(x)
        raw = outer.log_patch31(x, jnp.asarray(p_o)) + (W * f['Z']).sum() + wlow @ f['charge'] + cw[0]*f['crowd'][0] + cw[1]*f['crowd'][1] + cw[2]*f['crowd'][2]
        return outer.asinh_(raw)
    def lay_frozen(x): return outer.log_patch23(x, pf)
    
    # candidate definitions: list of (layer fn, scale)
    CANDS = {
      'base': [],
      'frozen': [(lay_frozen, 1.0)],
      'frozen_half': [(lay_frozen, 0.5)],
      'stack': [(lay_res, 1.0), (lay_patch, 1.0), (lay_resid, 1.0), (lay_outer, 1.0)],
      'stack_half': [(lay_res, 0.5), (lay_patch, 0.5), (lay_resid, 0.5), (lay_outer, 0.5)],
      'stack_nocrowd': [(lay_res, 1.0), (lay_patch, 1.0), (lay_resid, 1.0), (lambda x: lay_outer(x, crowd * np.array([1, 1, 0])), 1.0)],
      'outer_only': [(lay_outer, 1.0)],
      'frozen_outer': [(lay_frozen, 1.0), (lay_outer, 1.0)],
    }
    def make_F(tag):
        lst = CANDS[tag]
        if not lst: return None
        return lambda X: sum(s * f(X.reshape(n, 2) / 30.0) for f, s in lst)
    

setup_cache = {}
def make_F(n, tag):
    if n not in setup_cache:
        g = {}; src = 74 if n == 58 else 114
        ck = outer._ckpt(); z = ck['square'][f'alt{src}_30']; rec = outer.crowd_record(src); res = ck['residual_S74']
        p_res = np.array(res['coeff'][:30] + [n * res['offsetPerParticle']]); c_g = res['coeff'][30]
        p_o = np.asarray(rec['coeff'] + [rec['offset']]); W = np.asarray(rec['W']); crowd = np.asarray(rec['crowd']); wlow = np.asarray(rec['charge'])
        feats = outer.outer_features(n, rec); pf = jnp.asarray(outer.frozen(n))
        lay_res = lambda x: outer.asinh_(outer.log_patch31(x, jnp.asarray(p_res)) + c_g * outer.gaussian_feature(x))
        lay_patch = lambda x: outer.log_patch23(x, jnp.asarray(z['patch']))
        lay_resid = lambda x: outer.gate(outer.log_patch31(x, jnp.asarray(z['residual'])), 2.0, 2)
        def lay_outer(x, cw=None):
            cw = crowd if cw is None else cw
            f = feats(x)
            raw = outer.log_patch31(x, jnp.asarray(p_o)) + (W * f['Z']).sum() + wlow @ f['charge'] + cw[0]*f['crowd'][0] + cw[1]*f['crowd'][1] + cw[2]*f['crowd'][2]
            return outer.asinh_(raw)
        lay_frozen = lambda x: outer.log_patch23(x, pf)
        C = {
          'frozen': [(lay_frozen, 1.0)], 'frozen_half': [(lay_frozen, 0.5)],
          'stack': [(lay_res, 1.0), (lay_patch, 1.0), (lay_resid, 1.0), (lay_outer, 1.0)],
          'stack_half': [(lay_res, 0.5), (lay_patch, 0.5), (lay_resid, 0.5), (lay_outer, 0.5)],
          'stack_nocrowd': [(lay_res, 1.0), (lay_patch, 1.0), (lay_resid, 1.0), (lambda x: lay_outer(x, crowd * np.array([1, 1, 0])), 1.0)],
        }
        # scaled variants 'stack_sXX' -> scale XX/100
        setup_cache[n] = C
    C = setup_cache[n]
    if tag in C: lst = C[tag]
    else:
        base_, s_ = tag.rsplit('_s', 1); sc = int(s_) / 100
        lst = [(f, sc) for f, s in C[base_]]
    return lambda X: sum(s * f(X.reshape(n, 2) / 30.0) for f, s in lst)
