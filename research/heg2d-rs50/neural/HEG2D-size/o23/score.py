# SPDX-License-Identifier: Apache-2.0
"""O-23 scoring: one-scalar vs frozen two-direction rule, paired residuals, delete-chain jackknife."""
import sys, json
import spin_rank as rk, spin_null as sn
from spin_split import dp, Path, np
import projected as pj
from audit import diag
rk.rd.register()
W = Path('/workspace/o23_shell_response')
frozen = json.loads((W/'frozen.json').read_text())
P = frozen['predictions']
L = ['map', 'amplitude', 'interaction', 'both']
groups = {
 'train': {n: rk.sm.inputs(n) for n in frozen['training_cells']},
 'retro': {n: rk.sm.inputs(n) for n in ['r08','r10','r12','r25a','r25b','dense']},
 'fresh': {n: tuple(P[n]['k'].split('/')) for n in P if n.startswith('f')},
}
def reps_finite(name, folder, k, g):
    z = np.load(Path(folder, k + '_arms.npz'))['z'][1:5]
    a = np.load(Path('spin26', name + '_jets.npz'))['z'] if (g != 'fresh') else np.load(W/'fresh'/(name + '_jets.npz'))['z']
    B, _ = sn.choose(k)
    fq = W/'finite'/(name + '_finite.npz') if g != 'fresh' else W/'fresh'/(name + '_finite.npz')
    q = np.load(fq)['quadratic']
    out = {}
    for i, tag in enumerate(['along', 'null']):
        t = a @ B[i]
        def arm(sign):
            y = z.copy()
            y[:, :, :, 0] += sign * t[:, :, 0]
            for j in range(4): y[j, :, :, 1] += sign * t[:, :, 1+j] + q[:, :, j % 2, i]
            return y
        x = np.vstack([arm(1), arm(-1)])
        def con(ix):
            xx = x[:, ix]
            return np.array([diag(xx, {a_: int(b) for a_, b in enumerate(rw) if b})['value'][0] for j, rw in zip(dp.labels, np.hstack([dp.mat, -dp.mat]))])
        full = con(slice(None))
        jk = np.stack([con(np.arange(24) != c) for c in range(24)])
        out[tag] = (full, jk)
    return out

def jkse(full, jk):
    return np.sqrt(23/24 * ((jk - jk.mean(0))**2).sum(0))

results = {}
store = {}
for g, cells in groups.items():
    for n, (folder, k) in cells.items():
        store[n] = reps_finite(n, folder, k, g)

def resid(n, tag, rule):
    full, jk = store[n][tag]
    p = np.array(P[n][tag]['one_scalar' if rule == 'one' else 'two_direction'])
    return full - p, jk - p

summary = {}
lines = []
for g in groups:
    for n in groups[g]:
        row = dict(group=g, k='/'.join(groups[g][n]))
        for tag in ['along', 'null']:
            for j, lab in enumerate(L):
                r1, j1 = resid(n, tag, 'one'); r2, j2 = resid(n, tag, 'two')
                se1 = jkse(r1, j1)[j]; se2 = jkse(r2, j2)[j]
                row[f'{tag}.{lab}'] = dict(obs=float(store[n][tag][0][j]), obs_se=float(jkse(*store[n][tag])[j]),
                    one=float(r1[j]), one_se=float(se1), two=float(r2[j]), two_se=float(se2),
                    abs_reduction=float(abs(r1[j]) - abs(r2[j])))
        results[n] = row

def pooled(names, tag, lab, key):
    vals = []; 
    # inverse-variance pool using obs_se
    w = np.array([1/results[n][f'{tag}.{lab}']['obs_se']**2 for n in names])
    v = np.array([results[n][f'{tag}.{lab}'][key] for n in names])
    return float((w*v).sum()/w.sum()), float(np.sqrt(1/w.sum()))

def paired_metric(names, tag, lab):
    """mean squared residual reduction with delete-chain jackknife over... use per-cell: compare sum of squared residuals normalized.
    Reports RMS residual of each rule and the paired difference of squared residuals with jackknife over chains (cells independent)."""
    out = {}
    for rule in ['one', 'two']:
        rr = [resid(n, tag, rule) for n in names]
        out[rule] = rr
    # statistic: sum over cells of r^2, jackknife: leave chain c out in every cell simultaneously
    def stat(which, c=None):
        s1 = s2 = 0.0; a1 = a2 = 0.0
        for n in names:
            r1, j1 = resid(n, tag, 'one'); r2, j2 = resid(n, tag, 'two')
            j = L.index(lab)
            x1 = r1[j] if c is None else j1[c][j]
            x2 = r2[j] if c is None else j2[c][j]
            s1 += x1**2; s2 += x2**2; a1 += abs(x1); a2 += abs(x2)
        return np.array([s1, s2, a1, a2])
    full = stat(None)
    jk = np.stack([stat(None, c) for c in range(24)])
    se = np.sqrt(23/24 * ((jk - jk.mean(0))**2).sum(0))
    m = len(names)
    d = full[0] - full[1]
    djk = jk[:, 0] - jk[:, 1]
    dse = np.sqrt(23/24 * ((djk - djk.mean())**2).sum())
    da = full[2] - full[3]
    dajk = jk[:, 2] - jk[:, 3]
    dase = np.sqrt(23/24 * ((dajk - dajk.mean())**2).sum())
    return dict(rms_one=float(np.sqrt(full[0]/m)), rms_two=float(np.sqrt(full[1]/m)),
                sumsq_reduction=float(d), sumsq_reduction_se=float(dse),
                meanabs_one=float(full[2]/m), meanabs_two=float(full[3]/m),
                sumabs_reduction=float(da), sumabs_reduction_se=float(dase), n=m)

agg = {}
sets = {'train': list(groups['train']), 'retro': list(groups['retro']), 'fresh': list(groups['fresh']),
        'fresh_screened': [n for n in groups['fresh']], 'retro+dense_diag': ['dense']}
fresh_json = json.loads((W/'fresh/fresh_results.json').read_text())
flagged = [n for n in groups['fresh'] if not (fresh_json[n]['along']['ok'] and fresh_json[n]['null']['ok'])]
sets['fresh_screened'] = [n for n in groups['fresh'] if n not in flagged]
for s, names in sets.items():
    for tag in ['along', 'null']:
        for lab in L:
            agg[f'{s}.{tag}.{lab}'] = paired_metric(names, tag, lab)
agg['flagged_fresh'] = flagged

# sign test on null M residual
sign = {}
for s in ['retro', 'fresh', 'fresh_screened']:
    rows = []
    for n in sets[s]:
        o = results[n]['null.map']; pred = P[n]['null']['second'][0]
        rows.append(dict(cell=n, pred_second_M=pred, obs=o['obs'], se=o['obs_se'],
                         resolved=bool(abs(o['obs']) > o['obs_se']),
                         agree=bool(np.sign(pred) == np.sign(o['obs'])) if pred != 0 else None))
    sign[s] = rows
json.dump(dict(cells=results, aggregate=agg, sign=sign), open(W/'score.json', 'w'), indent=1)

np.set_printoptions(precision=2, suppress=True)
for n, row in results.items():
    print('%-7s %-6s %s' % (n, row['group'], row['k']))
    for tag in ['along', 'null']:
        print('   %-5s ' % tag + ' | '.join('%s obs %6.2f+-%.2f one-res %6.2f two-res %6.2f' % (lab, row[f'{tag}.{lab}']['obs'], row[f'{tag}.{lab}']['obs_se'], row[f'{tag}.{lab}']['one'], row[f'{tag}.{lab}']['two']) for lab in L))
print('flagged fresh:', flagged)
for kk, v in agg.items():
    if kk == 'flagged_fresh': continue
    print('%-28s n=%d RMS one %.2f two %.2f | sumsq red %.1f +- %.1f | mean|.| one %.2f two %.2f | sumabs red %.2f +- %.2f' % (kk, v['n'], v['rms_one'], v['rms_two'], v['sumsq_reduction'], v['sumsq_reduction_se'], v['meanabs_one'], v['meanabs_two'], v['sumabs_reduction'], v['sumabs_reduction_se']))
for s, rows in sign.items():
    print('sign', s)
    for r in rows: print('   ', r)
