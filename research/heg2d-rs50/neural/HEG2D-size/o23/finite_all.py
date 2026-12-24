# SPDX-License-Identifier: Apache-2.0
"""Finite +B/-B contrasts along the SHELL.md 'along' and 'null' directions for every archived cell.
Generalizes spin_null.py (which covered equal, high, outer, dense) to the other archived ensembles."""
import sys, json, time
import spin_rank as rk, spin_null as sn, spin_modes as sm
from spin_split import dp, read, Path, np
import projected as pj
from audit import diag
rk.rd.register()
cells = {'equal': ('spin26','26_P_13_13_22'), 'middle': ('spin26','26_P_21_5_22'), 'high': ('spin26','26_P_25_1_22'),
         'control': ('wave_data','50_P_25_25_22'), 'polar': ('wave_data','45_P_45_0_22'), 'outer': ('spin26','50_P_45_5_22'),
         'r08': ('wave_data','29_P_29_0_08'), 'r10': ('wave_data','37_P_37_0_10'), 'r12': ('challenge','29_P_29_0_12'),
         'r25a': ('forecast25','29_P_29_0_25'), 'r25b': ('forecast25','37_P_37_0_25'), 'dense': ('radius14','26_P_25_1_14')}
out_dir = Path('/workspace/o23_shell_response/finite'); out_dir.mkdir(exist_ok=True)

def make(name):
    folder, k = cells[name]
    f = out_dir / (name + '_finite.npz')
    if f.exists(): return
    raw = np.load(Path(folder, k + '.npz'))['rows']
    p = dict(np.load(Path(folder, k + '_model.npz')))
    B, _ = sn.choose(k)
    flat = raw.reshape(-1, raw.shape[-1])
    t0 = time.time()
    g = np.vstack([sn.quadratic(k, flat[i:i+48], B) for i in range(0, len(flat), 48)])
    z = sn.pressure(k, raw, p, B)
    np.savez_compressed(f, quadratic=g.reshape(24, 80, 2, 2), stress=z)
    print(name, 'made', round(time.time()-t0, 1), 's', flush=True)

def assess(name):
    folder, k = cells[name]
    z = np.load(Path(folder, k + '_arms.npz'))['z'][1:5]
    a = np.load(Path('spin26', name + '_jets.npz'))['z']
    B, pred = sn.choose(k)
    data = np.load(out_dir / (name + '_finite.npz'))
    q = data['quadratic']
    result = dict(stress_max=float(data['stress'].max()))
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
        result[tag] = dict(paired={j: [float(u) for u in dd['value']] for j, dd in d.items()},
                           rhat={j: float(dd['rhat']) for j, dd in d.items()},
                           arms_ok=[bool(r['ok']) for r in v], min_ess=float(min(r['ess'] for r in v)),
                           ok=bool(ok), vector=B[i].tolist(), motion=float(2*pred[i]), stress_ok=bool(data['stress'].max() < 0))
        print(name, tag, round(2*pred[i], 2), {j: np.round(dd['value'], 2).tolist() for j, dd in d.items()}, ok,
              round(min(r['ess'] for r in v), 3), 'stress', round(float(data['stress'].max()), 2), flush=True)
    return result

if __name__ == '__main__':
    names = sys.argv[1:] or list(cells)
    res_file = out_dir / 'finite_all.json'
    res = json.loads(res_file.read_text()) if res_file.exists() else {}
    for n in names:
        make(n)
        res[n] = assess(n)
        res_file.write_text(json.dumps(res, indent=1))
