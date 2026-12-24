# SPDX-License-Identifier: Apache-2.0
"""O-23: compute shell-response jets and finite +B/-B contrasts for the fresh holdout cells named in frozen.json.
Run only after frozen.json was committed."""
import sys, json, time
import spin_rank as rk, spin_null as sn, spin_modes as sm
from spin_split import dp, Path, np
import projected as pj
from audit import diag
rk.rd.register()
frozen = json.loads(Path('/workspace/o23_shell_response/frozen.json').read_text())
fresh = {n: p['k'] for n, p in frozen['predictions'].items() if n.startswith('f')}
out = Path('/workspace/o23_shell_response/fresh'); out.mkdir(exist_ok=True)

def jets(name):
    folder, k = fresh[name].split('/')
    f = out / (name + '_jets.npz')
    if f.exists(): return
    x = np.load(Path(folder, k + '.npz'))['rows']
    t = x.reshape(-1, x.shape[-1])
    z = np.vstack([sm.tangent(k, t[i:i+40]) for i in range(0, len(t), 40)]).reshape(24, 80, 5, 8)
    np.savez_compressed(f, z=z)

def finite(name):
    folder, k = fresh[name].split('/')
    f = out / (name + '_finite.npz')
    if f.exists(): return
    raw = np.load(Path(folder, k + '.npz'))['rows']
    p = dict(np.load(Path(folder, k + '_model.npz')))
    B, _ = sn.choose(k)
    flat = raw.reshape(-1, raw.shape[-1])
    g = np.vstack([sn.quadratic(k, flat[i:i+48], B) for i in range(0, len(flat), 48)])
    z = sn.pressure(k, raw, p, B)
    np.savez_compressed(f, quadratic=g.reshape(24, 80, 2, 2), stress=z)

def linear(name):
    folder, k = fresh[name].split('/')
    y = np.load(Path(folder, k + '_arms.npz'))['z'][1:5]
    v = np.load(out / (name + '_jets.npz'))['z']
    B, pred = sn.choose(k)
    def g(ix):
        Y = rk.gradient(y[:, ix], v[ix])
        return np.concatenate([2*Y @ B[0], 2*Y @ B[1], [2*(Y @ B[0]).sum(), 2*(Y @ B[1]).sum()]])
    full = g(slice(None))
    jk = np.stack([g(np.arange(24) != i) for i in range(24)])
    se = jk.std(0, ddof=1) * 23 / np.sqrt(24)
    return full, se, jk

def assess(name):
    folder, k = fresh[name].split('/')
    z = np.load(Path(folder, k + '_arms.npz'))['z'][1:5]
    a = np.load(out / (name + '_jets.npz'))['z']
    B, pred = sn.choose(k)
    data = np.load(out / (name + '_finite.npz'))
    q = data['quadratic']
    result = dict(k=fresh[name], stress_max=float(data['stress'].max()))
    for i, tag in enumerate(['along', 'null']):
        t = a @ B[i]
        def arm(sign):
            y = z.copy()
            y[:, :, :, 0] += sign * t[:, :, 0]
            for j in range(4): y[j, :, :, 1] += sign * t[:, :, 1+j] + q[:, :, j % 2, i]
            return y
        x = np.vstack([arm(1), arm(-1)])
        v = [pj.describe(w) for w in x]
        d = {j: diag(x, {a_: int(b) for a_, b in enumerate(row) if b}) for j, row in zip(dp.labels, np.hstack([dp.mat, -dp.mat]))}
        ok = all(r['ok'] for r in v) and all(pj.valid(r) for r in d.values())
        # delete-chain jackknife replicates of the paired contrast, for paired comparisons
        def contrast(ix):
            xx = x[:, ix]
            return [diag(xx, {a_: int(b) for a_, b in enumerate(row) if b})[j]['value'][0] for j in dp.labels]
        result[tag] = dict(paired={j: [float(u) for u in dd['value']] for j, dd in d.items()},
                           rhat={j: float(dd['rhat']) for j, dd in d.items()},
                           min_ess=float(min(r['ess'] for r in v)), ok=bool(ok), motion=float(2*pred[i]))
        print(name, k, tag, {j: np.round(dd['value'], 2).tolist() for j, dd in d.items()}, ok,
              'ess', round(min(r['ess'] for r in v), 3), 'stress', round(float(data['stress'].max()), 2), flush=True)
    lf, lse, _ = linear(name)
    result['linear'] = dict(values=lf.tolist(), se=lse.tolist())
    return result

if __name__ == '__main__':
    names = sys.argv[1:] or list(fresh)
    rf = out / 'fresh_results.json'
    res = json.loads(rf.read_text()) if rf.exists() else {}
    for n in names:
        t0 = time.time()
        jets(n); finite(n)
        res[n] = assess(n)
        rf.write_text(json.dumps(res, indent=1))
        print(n, 'done', round(time.time()-t0, 1), 's', flush=True)
