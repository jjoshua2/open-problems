import json, numpy as np, glob, sys
tags = ['frozen','frozen_half','stack','stack_half','stack_nocrowd']
d = {}
for p in glob.glob('/workspace/c01_58_90/res/e90/e90.w*.jsonl'):
    for l in open(p):
        try: r = json.loads(l)
        except Exception: continue
        d[(r['b'], r['c'])] = r
R = list(d.values())
bmin = int(sys.argv[1]) if len(sys.argv) > 1 else 0
R = [r for r in R if r['b'] >= bmin]
blk = np.array([r['b'] for r in R]); E0 = np.array([r['E0'] for r in R]); lp0 = np.array([r['lp0'] for r in R])
def bs(v):
    ub = np.unique(blk); ms = np.array([v[blk == b].mean() for b in ub])
    return v.mean(), (ms.std(ddof=1) / np.sqrt(len(ms)) if len(ms) > 1 else np.nan)
print('n', len(R), 'blocks', len(np.unique(blk)), 'chains', len(set(r['c'] for r in R)), 'bmin', bmin)
print('base E0 %.2f +- %.2f' % bs(E0), ' Eg0 %.2f' % np.mean([r['Eg0'] for r in R]))
# drift: correlation of E0 with block
if len(R) > 3: print('corr(E0, block) %.2f  corr(E0, lp0) %.2f' % (np.corrcoef(E0, blk)[0,1], np.corrcoef(E0, lp0)[0,1]))
for lo, hi in [(0, 9), (9, 18), (18, 27)]:
    k = (blk >= lo) & (blk < hi)
    if k.sum(): print('  blocks %d-%d n %d E0 %.1f  lp0 %.1f' % (lo+1, hi, k.sum(), E0[k].mean(), lp0[k].mean()))
kin = np.array([r['T0'] - r['Tg0'] for r in R]); print('base Tlap-Tgrad %.1f +- %.1f' % bs(kin))
for t in tags:
    E1 = np.array([r['E_' + t] for r in R]); F = np.array([r['F_' + t] for r in R])
    lw = 2 * (F - F.mean()); w = np.exp(lw - lw.max()); w /= w.sum(); mm = w @ E1
    ub = np.unique(blk); est = []
    for b in ub:
        k = blk != b; ww = w[k] / w[k].sum(); est.append(ww @ E1[k] - E0[k].mean())
    est = np.array(est); err = np.sqrt((len(ub)-1)/len(ub) * np.sum((est - est.mean())**2)) if len(ub) > 1 else np.nan
    # paired difference of local energies on same configs (not reweighted): shows local change
    dl = E1 - E0
    print('  %-13s reweighted %.2f  gain %7.2f +- %5.2f  ess %.2f   mean(E1-E0) %.1f +- %.1f   Eg %.1f' % (t, mm, mm - E0.mean(), err, 1/np.sum(w**2)/len(w), *bs(dl), np.mean([r['Eg_' + t] for r in R])))
