"""Check MALA Hastings ratio used in sampler.py against exact log q(y|x) and log q(x|y).
Target: 2D standard normal (log target = -|x|^2/2), proposals computed exactly (no wrap issues if small)."""
import numpy as np
rng = np.random.default_rng(0)
def lt(x): return -0.5 * (x ** 2).sum(-1)
def g_lt(x): return -x
def logq(a, b, h):  # log density of proposing a from b
    mu = b + 0.5 * h * h * g_lt(b)
    return -0.5 * ((a - mu) ** 2).sum(-1) / h ** 2
h = 0.8
bad_code = 0; bad_fix = 0; n = 20000
acc_code = 0; acc_fix = 0
xs = rng.normal(size=(n, 2))
for x in xs:
    y = x + 0.5 * h * h * g_lt(x) + h * rng.normal(size=2)
    # exact
    lr_exact = lt(y) - lt(x) + logq(x, y, h) - logq(y, x, h)
    # sampler.py formula
    g = g_lt(x); gy = g_lt(y)
    dx = x - y
    fwd = dx - 0.5 * h * h * g
    bwd = -dx - 0.5 * h * h * gy
    lq_code = -(bwd ** 2).sum() / (2 * h * h) + (fwd ** 2).sum() / (2 * h * h)
    lr_code = lt(y) - lt(x) + lq_code
    # fixed: fwd should be dx + 0.5 h^2 g ; bwd = -dx + 0.5 h^2 gy
    fwd2 = dx + 0.5 * h * h * g
    bwd2 = -dx + 0.5 * h * h * gy
    lq_fix = -(bwd2 ** 2).sum() / (2 * h * h) + (fwd2 ** 2).sum() / (2 * h * h)
    lr_fix = lt(y) - lt(x) + lq_fix
    if abs(lr_code - lr_exact) > 1e-9: bad_code += 1
    if abs(lr_fix - lr_exact) > 1e-9: bad_fix += 1
print('proposals', n, 'code ratio mismatches', bad_code, 'fixed ratio mismatches', bad_fix)

# stationary check: MALA chain on 2D gaussian, compare mean |x|^2 (should be 2) and acceptance
def run(mode, steps=200000):
    x = np.zeros(2); s = 0.0; acc = 0
    for t in range(steps):
        y = x + 0.5 * h * h * g_lt(x) + h * rng.normal(size=2)
        g = g_lt(x); gy = g_lt(y); dx = x - y
        if mode == 'code':
            fwd = dx - 0.5 * h * h * g; bwd = -dx - 0.5 * h * h * gy
        else:
            fwd = dx + 0.5 * h * h * g; bwd = -dx + 0.5 * h * h * gy
        lq = -(bwd ** 2).sum() / (2 * h * h) + (fwd ** 2).sum() / (2 * h * h)
        if np.log(rng.uniform()) < lt(y) - lt(x) + lq:
            x = y; acc += 1
        if t > steps // 10: s += (x ** 2).sum()
    return s / (steps - steps // 10), acc / steps
print('code  : mean r^2, acc =', run('code'))
print('fixed : mean r^2, acc =', run('fix'))
